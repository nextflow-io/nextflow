/*
 * Copyright 2013-2026, Seqera Labs
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */
package nextflow.lang.resolve;

import java.net.URI;
import java.nio.file.FileSystemNotFoundException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.BitSet;
import java.util.HashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

import nextflow.config.dsl.ConfigDsl;
import nextflow.config.spec.SpecNode;
import nextflow.lang.ast.Arg;
import nextflow.lang.ast.Block;
import nextflow.lang.ast.ConfigFile;
import nextflow.lang.ast.ConfigStmt;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Name;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.NodeMap;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.Stmt;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.diag.Label;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;
import nextflow.lang.types.MethodDecl;
import nextflow.lang.types.ClassResolver;
import nextflow.lang.types.Stdlib;
import nextflow.lang.types.Type;
import nextflow.lang.types.TypeDecl;
import nextflow.script.dsl.ProcessDsl;
import nextflow.script.dsl.ScriptDsl;

/**
 * Resolve the names of a config file: include sources, variable scopes in
 * closures, and type names.
 *
 * <p>The checks are those of Nextflow's config {@code ResolveIncludeVisitor},
 * {@code VariableScopeVisitor} and {@code ConfigResolveVisitor}, with the
 * same messages, on the same parts of a config file, and in the same order.
 * Included config files are not loaded: an include source is only checked
 * to exist.
 *
 * <p>Names are resolved in the values of settings and in include sources.
 * Each setting can use the constants and functions of {@code ConfigDsl}. A
 * closure value can also use those of {@code ScriptDsl}, and a closure of
 * a process setting (a dynamic directive) those of {@code ProcessDsl}, and any
 * other name, since a dynamic directive can use the process inputs.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class ConfigResolver {

    private static final List<String> KEYWORDS = List.of("case", "for", "switch", "while");

    private static final Pattern ENV_VAR_NAME = Pattern.compile("[A-Z_]+[A-Z0-9_]*");

    private record Found(Symbol symbol, Scope scope) {}

    private final Stdlib stdlib;
    private final SourceLoader loader;
    private final ConfigModule module;
    private final ConfigFile root;
    private final SourceFile source;
    private final LegacySpans spans;
    private final TypeDecl scriptDsl;
    private final TypeDecl processDsl;

    private final List<Diagnostic> diagnostics = new ArrayList<>();
    private final NodeMap<Symbol> refs;
    private final NodeMap<Symbol> decls;
    private final NodeMap<Type> typeRefs;
    private final NodeMap<TypeDecl> typeDecls;
    private final NodeMap<Scope> scopes;
    private final BitSet dynamic = new BitSet();
    private final TypeNames types;

    // variable scopes
    private Scope scope;
    private final List<String> configScopes = new ArrayList<>();
    private boolean inProcessScope;
    private boolean inClosure;
    private final Set<Symbol.Local> unused = new LinkedHashSet<>();
    private final Map<Symbol.Local,Span> localSpans = new HashMap<>();
    private final List<Expr.Ident> undefined = new ArrayList<>();

    private Resolution resolution;

    public ConfigResolver(Stdlib stdlib, SourceLoader loader, ConfigModule module) {
        this(stdlib, loader, module, null);
    }

    /**
     * @param stdlib
     * @param loader
     * @param module
     * @param runtimeClasses the classes of the runtime, which decide whether a
     *     qualified name that is not in the JDK is a class (e.g.
     *     {@code nextflow.util.Duration}), or null if they are not known
     */
    public ConfigResolver(Stdlib stdlib, SourceLoader loader, ConfigModule module, ClassResolver runtimeClasses) {
        this.stdlib = stdlib;
        this.loader = loader;
        this.module = module;
        this.root = module.root();
        this.source = module.source();
        this.spans = new LegacySpans(root);
        this.scriptDsl = stdlib.decl(ScriptDsl.class);
        this.processDsl = stdlib.decl(ProcessDsl.class);
        var n = root.nodeCount();
        this.refs = new NodeMap<>(n);
        this.decls = new NodeMap<>(n);
        this.typeRefs = new NodeMap<>(n);
        this.typeDecls = new NodeMap<>(n);
        this.scopes = new NodeMap<>(n);
        this.types = new TypeNames(stdlib, source, spans, refs, typeRefs, typeDecls, dynamic, new BitSet(), this::lookupTypeName, diagnostics::add, false, runtimeClasses != null ? name -> runtimeClasses.resolveQualified(name) != null : null);
        this.scope = new Scope(null, stdlib.decl(ConfigDsl.class));
        scopes.put(root, scope);
    }

    /**
     * Resolve the names of the config file.
     */
    public Resolution resolve() {
        if( resolution != null )
            return resolution;
        checkIncludes(root.stmts());
        visitConfig(root.stmts());
        reportUnused();
        resolveTypes(root.stmts());
        for( var id : undefined ) {
            if( !dynamic.get(id.id()) )
                continue;
            var message = "`" + id.name() + "` is not defined";
            if( ENV_VAR_NAME.matcher(id.name()).matches() )
                message += " (hint: use `env('...')` to access environment variable)";
            error(ErrorCode.E0220, message, spans.of(id));
        }
        resolution = new Resolution(refs, decls, typeRefs, typeDecls, Map.of(), scopes, diagnostics);
        return resolution;
    }

    // -- includes

    private void checkIncludes(List<ConfigStmt> stmts) {
        for( var stmt : stmts ) {
            if( stmt instanceof ConfigStmt.Include s )
                checkInclude(s);
            else if( stmt instanceof ConfigStmt.Scope s )
                checkIncludes(s.body());
            else if( stmt instanceof ConfigStmt.Selector s )
                checkIncludes(s.body());
        }
    }

    /**
     * Check that the source of an include exists, if it is a local file
     * given as a literal.
     */
    private void checkInclude(ConfigStmt.Include node) {
        var source = literalText(unparen(node.path()));
        if( source == null || module.uri() == null )
            return;
        try {
            var includeUri = includeUri(module.uri(), source);
            if( isLocal(includeUri) && !loader.exists(Path.of(includeUri)) )
                error(ErrorCode.E0500, "Invalid include source: '" + includeUri.getPath() + "'", node.span());
        }
        catch( IllegalArgumentException | FileSystemNotFoundException e ) {
            // e.g. a file URI with a host, which the former visitor failed on
            error(ErrorCode.E0500, "Invalid include source: '" + source + "'", node.span());
        }
    }

    /**
     * The text of a literal (a constant in the Groovy AST), or null. A float
     * literal is not a valid include source, and is not checked.
     */
    private static String literalText(Expr expr) {
        // TODO(java21): pattern switch
        if( expr instanceof Expr.StrLit s )
            return s.value();
        if( expr instanceof Expr.IntLit i )
            return String.valueOf(i.value());
        if( expr instanceof Expr.BoolLit b )
            return String.valueOf(b.value());
        if( expr instanceof Expr.NullLit )
            return "null";
        return null;
    }

    /**
     * The URI of an included config file: the source itself if it is an
     * absolute URI (e.g. an http URL), otherwise the source path resolved
     * against the including file.
     *
     * @param uri the URI of the including file
     * @param source
     */
    public static URI includeUri(URI uri, String source) {
        try {
            var sourceUri = new URI(source);
            if( sourceUri.getScheme() != null )
                return sourceUri;
        }
        catch( Exception e ) {
            // not a URI
        }
        return Path.of(uri).getParent().resolve(source).normalize().toUri();
    }

    public static boolean isLocal(URI uri) {
        return "file".equals(uri.getScheme());
    }

    // -- config statements

    private void visitConfig(List<ConfigStmt> stmts) {
        for( var stmt : stmts ) {
            // TODO(java21): pattern switch
            if( stmt instanceof ConfigStmt.Include s ) {
                checkIncludeLocation(s);
                visitExpr(s.path());
            }
            else if( stmt instanceof ConfigStmt.Assign s ) {
                visitAssign(s);
            }
            else if( stmt instanceof ConfigStmt.Scope s ) {
                configScopes.add(s.name().text());
                visitConfig(s.body());
                configScopes.remove(configScopes.size() - 1);
            }
            else if( stmt instanceof ConfigStmt.Selector s ) {
                visitConfig(s.body());
            }
            else if( stmt instanceof ConfigStmt.Plugins s ) {
                visitPlugins(s);
            }
        }
    }

    private void checkIncludeLocation(ConfigStmt.Include node) {
        if( configScopes.isEmpty() )
            return;
        if( configScopes.size() == 2 && "profiles".equals(configScopes.get(0)) )
            return;
        error(ErrorCode.E0501, "Config includes are only allowed at the top-level or in a profile", node.span());
    }

    /**
     * A block of commands, such as {@code plugins}, which has a DSL of its own.
     * The arguments are not checked.
     */
    private void visitPlugins(ConfigStmt.Plugins node) {
        configScopes.add(node.name().text());
        var option = SpecNode.ROOT.getDslOption(currentConfigScopes());
        if( option != null ) {
            pushScope(node, stdlib.decl(option.dsl()));
            for( var command : node.body() )
                checkMethodCall(command, command.name().text(), command.name().span());
            popScope();
        }
        configScopes.remove(configScopes.size() - 1);
    }

    private void visitAssign(ConfigStmt.Assign node) {
        var names = node.path().stream().map(Name::text).toList();
        for( int i = 0; i < names.size() - 1; i++ )
            configScopes.add(names.get(i));

        var scopes = currentConfigScopes();
        var option = names.get(names.size() - 1);
        inProcessScope = isProcessScope(scopes, option);
        inClosure = unparen(node.value()) instanceof Expr.Closure;
        if( isWorkflowHandler(scopes, option) ) {
            var span = tokenSpan(node.span().start(), String.join(".", names));
            warning(ErrorCode.W0500, "The use of workflow handlers in the config is deprecated", span, "use the entry workflow or a plugin instead");
        }
        if( inClosure ) {
            pushScope(inProcessScope ? null : node, scriptDsl);
            if( inProcessScope )
                pushScope(node, processDsl);
        }

        visitExpr(node.value());

        if( inClosure ) {
            if( inProcessScope )
                popScope();
            popScope();
        }
        inClosure = false;
        inProcessScope = false;

        for( int i = 0; i < names.size() - 1; i++ )
            configScopes.remove(configScopes.size() - 1);
    }

    /**
     * Whether a setting can use the process DSL in a closure (a dynamic
     * setting): the settings of the {@code process} and {@code agent}
     * scopes, and {@code executor.jobName}.
     */
    private static boolean isProcessScope(List<String> scopes, String option) {
        if( scopes.isEmpty() )
            return false;
        if( "process".equals(scopes.get(0)) || "agent".equals(scopes.get(0)) )
            return true;
        return scopes.size() == 1
            && "executor".equals(scopes.get(0))
            && "jobName".equals(option);
    }

    private static boolean isWorkflowHandler(List<String> scopes, String option) {
        return scopes.size() == 1
            && "workflow".equals(scopes.get(0))
            && List.of("onComplete", "onError").contains(option);
    }

    /** The enclosing config scopes, without {@code profiles.<name>}. */
    private List<String> currentConfigScopes() {
        var names = new ArrayList<>(configScopes);
        if( !names.isEmpty() && "profiles".equals(names.get(0)) ) {
            names.remove(0);
            if( !names.isEmpty() ) names.remove(0);
        }
        return names;
    }

    // -- statements

    private void visitBlock(Block block, boolean newScope) {
        if( newScope )
            pushScope(block, null);
        for( var stmt : block.stmts() )
            visitStmt(stmt);
        if( newScope )
            popScope();
    }

    /**
     * Visit a branch of an if or try statement: a braced block has its own
     * scope, while a single statement does not.
     */
    private void visitBranch(Block block) {
        visitBlock(block, block.span().length() > 0 && source.text().charAt(block.span().start()) == '{');
    }

    private void visitStmt(Stmt stmt) {
        // TODO(java21): pattern switch
        if( stmt instanceof Stmt.ExprStmt s ) {
            visitExpr(s.expr());
        }
        else if( stmt instanceof Stmt.Assign s ) {
            visitExpr(s.value());
            var target = s.target();
            if( target instanceof Expr.Ident ident ) {
                if( visitAssignedVariable(ident) )
                    visitIdent(ident);
            }
            else if( target instanceof Expr.Paren p && p.expr() instanceof Expr.Ident ident ) {
                visitTupleAssignment(List.of(ident));
            }
            else {
                visitExpr(target);
            }
        }
        else if( stmt instanceof Stmt.MultiAssign s ) {
            visitExpr(s.value());
            visitTupleAssignment(s.targets());
        }
        else if( stmt instanceof Stmt.VarDecl s ) {
            if( s.init() != null )
                visitExpr(s.init());
            for( var name : s.names() ) {
                // variables are untyped in a config file
                var local = new Symbol.Local(name.name().text(), Symbol.LocalKind.VARIABLE, name);
                var span = name.name().span();
                declare(local, span, span.start());
                decls.put(name, local);
            }
        }
        else if( stmt instanceof Stmt.If s ) {
            visitExpr(s.cond());
            visitBranch(s.then());
            if( s.orElse() instanceof Stmt.If elseIf )
                visitStmt(elseIf);
            else if( s.orElse() instanceof Block b )
                visitBranch(b);
        }
        else if( stmt instanceof Stmt.Try s ) {
            visitBranch(s.body());
            for( var clause : s.catches() ) {
                // each type of a multi-catch is a catch clause of its own
                var n = Math.max(1, clause.types().size());
                for( int i = 0; i < n; i++ ) {
                    pushScope(i == 0 ? clause : null, null);
                    var variable = clause.variable();
                    var local = new Symbol.Local(variable.name().text(), Symbol.LocalKind.CATCH_PARAM, variable);
                    declare(local, clause.span(), variable.name().span().start());
                    decls.put(variable, local);
                    visitBranch(clause.body());
                    popScope();
                }
            }
        }
        else if( stmt instanceof Stmt.Return s ) {
            if( s.value() != null )
                visitExpr(s.value());
        }
        else if( stmt instanceof Stmt.Throw s ) {
            visitExpr(s.value());
        }
        else if( stmt instanceof Stmt.Assert s ) {
            visitExpr(s.cond());
            if( s.message() != null )
                visitExpr(s.message());
        }
        else if( stmt instanceof Stmt.Labeled s ) {
            visitStmt(s.stmt());
        }
    }

    /**
     * The targets of a multiple assignment are visited as variables only if
     * every one of them is declared.
     */
    private void visitTupleAssignment(List<Expr.Ident> targets) {
        var declared = true;
        for( var target : targets ) {
            if( !visitAssignedVariable(target) )
                declared = false;
        }
        if( declared ) {
            for( var target : targets )
                visitIdent(target);
        }
    }

    /**
     * Check that an assigned variable is declared.
     *
     * @return true if it is declared
     */
    private boolean visitAssignedVariable(Expr.Ident ident) {
        var found = findVariable(ident.name(), spans.of(ident));
        if( found != null ) {
            refs.put(ident, found.symbol());
            return true;
        }
        error(ErrorCode.E0221, "`" + ident.name() + "` was assigned but not declared", spans.of(ident));
        return false;
    }

    // -- expressions

    private void visitExpr(Expr expr) {
        // TODO(java21): pattern switch
        if( expr instanceof Expr.Ident e ) {
            visitIdent(e);
        }
        else if( expr instanceof Expr.Paren e ) {
            visitExpr(e.expr());
        }
        else if( expr instanceof Expr.Call e ) {
            if( e.receiver() == null )
                checkMethodCall(e, e.name().text(), e.name().span());
            else
                visitExpr(e.receiver());
            for( var arg : ScriptResolver.callArgs(e) )
                visitArg(arg);
        }
        else if( expr instanceof Expr.Invoke e ) {
            // e.g. "m"(), which is a call with an implicit `this`
            if( e.target() instanceof Expr.StrLit s )
                checkMethodCall(e, s.value(), s.span());
            else
                visitExpr(e.target());
            for( var arg : e.args() )
                visitArg(arg);
        }
        else if( expr instanceof Expr.Property e ) {
            visitExpr(e.receiver());
        }
        else if( expr instanceof Expr.Index e ) {
            visitExpr(e.receiver());
            visitExpr(e.index());
        }
        else if( expr instanceof Expr.Unary e ) {
            visitExpr(e.operand());
        }
        else if( expr instanceof Expr.Binary e ) {
            visitExpr(e.left());
            visitExpr(e.right());
        }
        else if( expr instanceof Expr.Ternary e ) {
            visitExpr(e.cond());
            visitExpr(e.then());
            visitExpr(e.orElse());
        }
        else if( expr instanceof Expr.Cast e ) {
            visitExpr(e.expr());
        }
        else if( expr instanceof Expr.InstanceOf e ) {
            visitExpr(e.expr());
        }
        else if( expr instanceof Expr.New e ) {
            for( var arg : e.args() )
                visitArg(arg);
        }
        else if( expr instanceof Expr.ListLit e ) {
            for( var el : e.elements() )
                visitExpr(el);
        }
        else if( expr instanceof Expr.MapLit e ) {
            for( var entry : e.entries() ) {
                visitExpr(entry.key());
                visitMapValue(entry.value());
            }
        }
        else if( expr instanceof Expr.InterpStr e ) {
            for( var part : e.parts() ) {
                if( part instanceof Expr.Interp i )
                    visitExpr(i.expr());
            }
        }
        else if( expr instanceof Expr.Closure e ) {
            visitClosure(e);
        }
    }

    /** Named arguments are map entries. */
    private void visitArg(Arg arg) {
        if( arg instanceof Expr.NamedArg na )
            visitMapValue(na.value());
        else
            visitExpr((Expr) arg);
    }

    /**
     * A closure in a map of a process setting is a dynamic setting, e.g.
     * {@code publishDir = [path: { ... }]}.
     */
    private void visitMapValue(Expr value) {
        var saved = inClosure;
        if( inProcessScope && unparen(value) instanceof Expr.Closure )
            inClosure = true;
        visitExpr(value);
        inClosure = saved;
    }

    private void checkMethodCall(Node node, String name, Span nameSpan) {
        var methods = findFunction(name, nameSpan);
        if( methods != null )
            refs.put(node, Symbol.Builtin.methods(name, methods));
        else if( !KEYWORDS.contains(name) )
            error(ErrorCode.E0220, "`" + name + "` is not defined", nameSpan);
    }

    private void visitClosure(Expr.Closure node) {
        pushScope(node, null);
        if( !node.params().isEmpty() ) {
            for( var param : node.params() ) {
                declareParam(param);
                if( param.value() != null )
                    visitExpr(param.value());
            }
        }
        else {
            // a closure without params has the implicit param `it`, also with `->`
            var it = new Symbol.Local("it", Symbol.LocalKind.IMPLICIT_IT, node);
            scope.variables.put("it", it);
            decls.put(node, it);
        }
        visitBlock(node.body(), true);
        popScope();
    }

    private void visitIdent(Expr.Ident node) {
        var name = node.name();
        var found = findVariable(name, spans.of(node));
        if( found == null ) {
            // a dynamic process setting can use the process inputs, which are not known here
            if( !(inProcessScope && inClosure) ) {
                dynamic.set(node.id());
                undefined.add(node);
            }
            return;
        }
        var symbol = found.symbol();
        if( symbol instanceof Symbol.Local l && l.kind() == Symbol.LocalKind.IMPLICIT_IT )
            warning(ErrorCode.W0202, "Implicit closure parameter is deprecated, declare an explicit parameter instead", tokenSpan(spans.of(node).start(), "it"));
        refs.put(node, symbol);
    }

    // -- scopes

    /**
     * Enter a new scope.
     *
     * @param owner the node that opens the scope, or null
     * @param dsl
     */
    private void pushScope(Node owner, TypeDecl dsl) {
        scope = new Scope(scope, dsl);
        if( owner != null )
            scopes.put(owner, scope);
    }

    private void popScope() {
        scope = scope.parent;
    }

    private void declareParam(Param param) {
        var local = new Symbol.Local(param.name().text(), Symbol.LocalKind.CLOSURE_PARAM, param);
        declare(local, param.span(), param.span().start());
        decls.put(param, local);
    }

    /**
     * Declare a variable in the current scope.
     *
     * @param local
     * @param context the span of a conflicting declaration error
     * @param start the start of an unused variable warning
     */
    private void declare(Symbol.Local local, Span context, int start) {
        var name = local.name();
        for( var s = scope; s != null; s = s.parent ) {
            var other = s.variables.get(name);
            if( other != null ) {
                var d = Diagnostic.of(ErrorCode.E0210, "`" + name + "` is already declared", source, context, null);
                var otherSpan = localSpans.get(other);
                diagnostics.add(otherSpan != null ? d.withSecondary(new Label(otherSpan, "First declared here")) : d);
                break;
            }
        }
        scope.variables.put(name, local);
        unused.add(local);
        localSpans.put(local, tokenSpan(start, name));
    }

    private void reportUnused() {
        for( var local : unused ) {
            if( local.name().startsWith("_") )
                continue;
            var span = localSpans.get(local);
            if( local.kind().isParameter() )
                warning(ErrorCode.W0200, "Parameter was not used", span, "prefix with `_` to suppress warning");
            else
                warning(ErrorCode.W0201, "Variable was declared but not used", span);
        }
    }

    /**
     * Find the declaration of a variable: a local variable, or a built-in
     * constant or operator.
     */
    private Found findVariable(String name, Span span) {
        for( var s = scope; s != null; s = s.parent ) {
            var local = s.variables.get(name);
            if( local != null ) {
                unused.remove(local);
                return new Found(local, s);
            }
            var symbol = findDslVariable(s, name, span);
            if( symbol != null )
                return new Found(symbol, s);
        }
        return null;
    }

    private Symbol findDslVariable(Scope s, String name, Span span) {
        if( s.dsl == null )
            return null;
        for( var decl : s.dsl.hierarchy() ) {
            // operators can be accessed as variables, e.g. with pipes
            for( var method : decl.methods() ) {
                if( method.operator() && name.equals(method.name()) )
                    return Symbol.Builtin.methods(name, List.of(method));
            }
            // built-in constants and namespaces
            for( var property : decl.properties() ) {
                if( !name.equals(property.name()) )
                    continue;
                if( property.deprecated() )
                    hint("`" + name + "` is deprecated and will be removed in a future version", Span.at(span.start()));
                return Symbol.Builtin.property(property);
            }
        }
        return null;
    }

    /**
     * Find the overloads of a built-in function: in each enclosing DSL scope,
     * the first declaration of its hierarchy that declares the name.
     */
    private List<MethodDecl> findFunction(String name, Span span) {
        for( var s = scope; s != null; s = s.parent ) {
            if( s.dsl == null )
                continue;
            for( var decl : s.dsl.hierarchy() ) {
                var methods = new ArrayList<MethodDecl>();
                for( var method : decl.methods() ) {
                    if( name.equals(method.name()) )
                        methods.add(method);
                }
                if( methods.size() == 1 && methods.get(0).deprecated() )
                    hint("`" + name + "` is deprecated and will be removed in a future version", Span.at(span.start()));
                if( !methods.isEmpty() )
                    return methods;
            }
        }
        return null;
    }

    // -- type names

    /**
     * Resolve the type names in the values of settings and in include
     * sources, as the former {@code ConfigResolveVisitor} did.
     */
    private void resolveTypes(List<ConfigStmt> stmts) {
        for( var stmt : stmts ) {
            if( stmt instanceof ConfigStmt.Include s )
                types.transform(s.path());
            else if( stmt instanceof ConfigStmt.Assign s )
                types.transform(s.value());
            else if( stmt instanceof ConfigStmt.Scope s )
                resolveTypes(s.body());
            else if( stmt instanceof ConfigStmt.Selector s )
                resolveTypes(s.body());
        }
    }

    /**
     * Find a type by its simple name: a standard type, a default import of
     * config files, or a class of a package that Groovy imports by default.
     * The class of the config file itself is not a type name, since the
     * runtime gives it a generated name.
     */
    private Symbol lookupTypeName(String name) {
        var decl = stdlib.standardType(name);
        if( decl == null )
            decl = stdlib.configImport(name);
        if( decl == null )
            decl = stdlib.defaultImport(name);
        if( decl != null )
            return Symbol.Builtin.type(decl);
        var groovy = GroovyImports.qualifiedName(name);
        if( groovy != null )
            return Symbol.Builtin.type(TypeDecl.opaque(groovy));
        return null;
    }

    // -- helpers

    private static Expr unparen(Expr expr) {
        while( expr instanceof Expr.Paren p )
            expr = p.expr();
        return expr;
    }

    /** The span of a token at an offset, as a warning of the former visitors had. */
    private Span tokenSpan(int start, String text) {
        return new Span(start, Math.min(start + text.length(), source.text().length()));
    }

    private void error(ErrorCode code, String message, Span span) {
        diagnostics.add(Diagnostic.of(code, message, source, span, null));
    }

    private void warning(ErrorCode code, String message, Span span) {
        diagnostics.add(Diagnostic.of(code, message, source, span, null));
    }

    private void warning(ErrorCode code, String message, Span span, String hint) {
        diagnostics.add(Diagnostic.of(code, message, source, span, null).withHint(hint));
    }

    private void hint(String message, Span span) {
        diagnostics.add(Diagnostic.of(ErrorCode.H0200, message, source, span, null));
    }
}
