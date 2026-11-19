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

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.BitSet;
import java.util.List;
import java.util.function.Consumer;
import java.util.function.Function;
import java.util.stream.Collectors;

import nextflow.lang.ast.Arg;
import nextflow.lang.ast.Block;
import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.NodeMap;
import nextflow.lang.ast.Stmt;
import nextflow.lang.ast.TypeRef;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;
import nextflow.lang.types.ClassResolver;
import nextflow.lang.types.Stdlib;
import nextflow.lang.types.Type;
import nextflow.lang.types.TypeDecl;

/**
 * Resolve the type names in the expressions and statements of a script or
 * config file, as Nextflow's {@code ResolveVisitor} does: type annotations,
 * and the names that refer to a class (a name that is not a variable, or a
 * qualified name).
 *
 * <p>Runs after the variable scopes, which mark the names that are not
 * variables as dynamic. A dynamic name that is a class is no longer dynamic.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
final class TypeNames {

    static final List<String> PRIMITIVE_TYPES = List.of("boolean", "char", "byte", "short", "int", "long", "float", "double");

    private final Stdlib stdlib;
    private final SourceFile source;
    private final LegacySpans spans;
    private final NodeMap<Symbol> refs;
    private final NodeMap<Type> typeRefs;
    private final NodeMap<TypeDecl> typeDecls;
    private final BitSet dynamic;
    private final BitSet classes;
    private final Function<String,Symbol> lookup;
    private final Consumer<Diagnostic> report;
    private final boolean typedVariables;
    private final ClassResolver runtimeClasses;

    /**
     * @param dynamic the names that are not variables
     * @param classes the names that refer to a class (set by this class)
     * @param lookup find a type by its simple name
     * @param typedVariables whether the types of local variables are resolved
     *     (not in a config file, whose variables are untyped)
     * @param runtimeClasses the classes of the runtime, which decide whether a
     *     qualified name that is not in the JDK is a class, or null if they are
     *     not known (then such a name is an opaque class)
     */
    TypeNames(Stdlib stdlib, SourceFile source, LegacySpans spans, NodeMap<Symbol> refs, NodeMap<Type> typeRefs,
            NodeMap<TypeDecl> typeDecls, BitSet dynamic, BitSet classes, Function<String,Symbol> lookup,
            Consumer<Diagnostic> report, boolean typedVariables, ClassResolver runtimeClasses) {
        this.stdlib = stdlib;
        this.source = source;
        this.spans = spans;
        this.refs = refs;
        this.typeRefs = typeRefs;
        this.typeDecls = typeDecls;
        this.dynamic = dynamic;
        this.classes = classes;
        this.lookup = lookup;
        this.report = report;
        this.typedVariables = typedVariables;
        this.runtimeClasses = runtimeClasses;
    }

    void resolveBlock(Block block) {
        for( var stmt : block.stmts() )
            resolveStmt(stmt);
    }

    void resolveStmt(Stmt stmt) {
        // TODO(java21): pattern switch
        if( stmt instanceof Stmt.ExprStmt s ) {
            transform(s.expr());
        }
        else if( stmt instanceof Stmt.Assign s ) {
            // e.g. (a) = 1, which is a tuple assignment
            if( s.target() instanceof Expr.Paren p && p.expr() instanceof Expr.Ident ident ) {
                transform(ident);
            }
            else {
                // the names of the target are still reported if it is a class
                var root = rootIdent(s.target());
                var wasDynamic = root != null && dynamic.get(root.id());
                if( transform(s.target()) ) {
                    error(ErrorCode.E0230, "`" + className(unparen(s.target())) + "` is already defined as a type", s.target().span());
                    if( wasDynamic )
                        dynamic.set(root.id());
                    return;
                }
            }
            transform(s.value());
        }
        else if( stmt instanceof Stmt.MultiAssign s ) {
            for( var target : s.targets() )
                transform(target);
            transform(s.value());
        }
        else if( stmt instanceof Stmt.VarDecl s ) {
            for( var name : s.names() ) {
                if( typedVariables && !name.legacyType() && name.type() != null )
                    resolveType(name.type(), ScriptResolver.declaredVariableSpan(name));
            }
            if( s.init() != null )
                transform(s.init());
        }
        else if( stmt instanceof Stmt.If s ) {
            transform(s.cond());
            resolveBlock(s.then());
            if( s.orElse() instanceof Stmt.If elseIf )
                resolveStmt(elseIf);
            else if( s.orElse() instanceof Block b )
                resolveBlock(b);
        }
        else if( stmt instanceof Stmt.Try s ) {
            resolveBlock(s.body());
            for( var clause : s.catches() ) {
                if( clause.types().isEmpty() ) {
                    resolveBlock(clause.body());
                    continue;
                }
                // each type of a multi-catch is a catch clause of its own
                for( var type : clause.types() ) {
                    resolveType(type, clause.span());
                    resolveBlock(clause.body());
                }
            }
        }
        else if( stmt instanceof Stmt.Return s ) {
            if( s.value() != null )
                transform(s.value());
        }
        else if( stmt instanceof Stmt.Throw s ) {
            transform(s.value());
        }
        else if( stmt instanceof Stmt.Assert s ) {
            transform(s.cond());
            if( s.message() != null )
                transform(s.message());
        }
        else if( stmt instanceof Stmt.Labeled s ) {
            resolveStmt(s.stmt());
        }
    }

    void transformArgs(List<Arg> args) {
        for( var arg : args ) {
            if( arg instanceof Expr.NamedArg na )
                transform(na.value());
            else
                transform((Expr) arg);
        }
    }

    /**
     * Resolve the type names in an expression, as Nextflow's
     * {@code ResolveVisitor} does, and find the names that refer to a class
     * (a name that is not a variable, or a qualified name).
     *
     * @return true if the expression is a class
     */
    boolean transform(Expr expr) {
        // TODO(java21): pattern switch
        if( expr instanceof Expr.Ident e ) {
            if( !dynamic.get(e.id()) )
                return false;
            var symbol = lookup.apply(e.name());
            if( symbol == null )
                return false;
            dynamic.clear(e.id());
            classes.set(e.id());
            refs.put(e, symbol);
            return true;
        }
        if( expr instanceof Expr.Paren e )
            return transform(e.expr());
        if( expr instanceof Expr.Property e ) {
            if( transform(e.receiver()) ) {
                enumConstant(e);
                return false;
            }
            var symbol = qualifiedClass(e);
            if( symbol == null )
                return false;
            classes.set(e.id());
            refs.put(e, symbol);
            return true;
        }
        if( expr instanceof Expr.Call e ) {
            transformArgs(ScriptResolver.callArgs(e));
            if( e.receiver() != null )
                transform(e.receiver());
        }
        else if( expr instanceof Expr.Invoke e ) {
            transformArgs(e.args());
            if( !(e.target() instanceof Expr.StrLit) )
                transform(e.target());
        }
        else if( expr instanceof Expr.Index e ) {
            transform(e.receiver());
            transform(e.index());
        }
        else if( expr instanceof Expr.Unary e ) {
            transform(e.operand());
        }
        else if( expr instanceof Expr.Binary e ) {
            transform(e.left());
            transform(e.right());
        }
        else if( expr instanceof Expr.Ternary e ) {
            transform(e.cond());
            transform(e.then());
            transform(e.orElse());
        }
        else if( expr instanceof Expr.Cast e ) {
            resolveType(e.type(), spans.of(e));
            transform(e.expr());
        }
        else if( expr instanceof Expr.InstanceOf e ) {
            transform(e.expr());
            resolveType(e.type(), e.type().span());
        }
        else if( expr instanceof Expr.New e ) {
            var decl = resolveType(e.type(), spans.of(e));
            if( decl != null && decl.isAbstract() )
                error(ErrorCode.E0231, "`" + decl.qualifiedName() + "` is an abstract type and cannot be constructed directly", spans.of(e));
            transformArgs(e.args());
        }
        else if( expr instanceof Expr.ListLit e ) {
            for( var el : e.elements() )
                transform(el);
        }
        else if( expr instanceof Expr.MapLit e ) {
            for( var entry : e.entries() ) {
                transform(entry.key());
                transform(entry.value());
            }
        }
        else if( expr instanceof Expr.InterpStr e ) {
            for( var part : e.parts() ) {
                if( part instanceof Expr.Interp i )
                    transform(i.expr());
            }
        }
        else if( expr instanceof Expr.Closure e ) {
            for( var param : e.params() ) {
                if( !param.legacyType() && param.type() != null )
                    resolveType(param.type(), spans.of(e));
                if( param.value() != null )
                    transform(param.value());
            }
            resolveBlock(e.body());
        }
        return false;
    }

    /**
     * Link a property of an enum type of a script to its constant, e.g.
     * {@code Color.RED}.
     */
    private void enumConstant(Expr.Property node) {
        if( !(refs.get(unparen(node.receiver())) instanceof Symbol.TopLevel tl) || !(tl.decl() instanceof Decl.EnumType d) )
            return;
        for( var constant : d.constants() ) {
            if( constant.name().text().equals(node.name().text()) ) {
                refs.put(node, new Symbol.EnumConstant(constant.name().text(), tl, constant));
                return;
            }
        }
    }

    private static Expr.Ident rootIdent(Expr expr) {
        while( true ) {
            expr = unparen(expr);
            if( expr instanceof Expr.Property p )
                expr = p.receiver();
            else
                return expr instanceof Expr.Ident i ? i : null;
        }
    }

    private String className(Expr expr) {
        var symbol = refs.get(expr);
        if( symbol instanceof Symbol.Builtin b && b.type() != null )
            return b.type().qualifiedName();
        if( symbol instanceof Symbol.TopLevel tl && tl.type() != null )
            return tl.type().qualifiedName();
        return symbol != null ? symbol.name() : "";
    }

    /**
     * The class named by a property chain {@code p1.p2...pn.C}, if any.
     *
     * <p>A JDK class is found by its qualified name, and a name in a
     * {@code java} package must be one. Any other qualified name
     * is an opaque class (such as {@code nextflow.util.Duration} or a class in
     * {@code lib/}), unless {@code p1} is a variable or another declared
     * name, so that {@code params.FOO} and {@code meta.ID} are properties. A
     * namespace {@code p1} is a package only if a lowercase name that is not
     * a member of the namespace follows (e.g. {@code nextflow.util}). An
     * undefined {@code p1} must be followed by at least one more package name,
     * and the package names must not be capitalized, so that {@code foo.Bar}
     * and {@code Foo.bar.Baz} still report that the first name is not defined.
     * When the runtime classes are known, the class must be one of them, so
     * that a misspelled class name also reports the first name.
     */
    private Symbol qualifiedClass(Expr.Property node) {
        var outer = node.name().text();
        if( outer.isEmpty() || Character.isLowerCase(outer.charAt(0)) )
            return null;
        var segments = new ArrayDeque<String>();
        Expr expr = node;
        while( true ) {
            expr = unparen(expr);
            if( expr instanceof Expr.Property p ) {
                segments.addFirst(p.name().text());
                expr = p.receiver();
            }
            else {
                break;
            }
        }
        if( !(expr instanceof Expr.Ident first) || classes.get(first.id()) )
            return null;
        var rootSymbol = refs.get(first);
        if( rootSymbol != null && !isNamespace(rootSymbol) )
            return null;
        var name = first.name() + "." + String.join(".", segments);
        var jdk = stdlib.resolveClass(name);
        if( jdk != null ) {
            dynamic.clear(first.id());
            return Symbol.Builtin.type(jdk);
        }
        if( isJdkPackage(name) )
            return null;
        var second = segments.peekFirst();
        if( rootSymbol == null ) {
            if( segments.size() < 2 || !isPackageName(first.name()) )
                return null;
            var packages = new ArrayList<>(segments).subList(0, segments.size() - 1);
            if( !packages.stream().allMatch(TypeNames::isPackageName) )
                return null;
        }
        else {
            if( segments.size() < 2 || Character.isUpperCase(second.charAt(0)) || isNamespaceMember(rootSymbol, second) )
                return null;
        }
        if( !isRuntimeClass(name) )
            return null;
        dynamic.clear(first.id());
        return Symbol.Builtin.type(TypeDecl.opaque(name));
    }

    /**
     * True for a name in a {@code java} package, which only the JDK can
     * declare, so a class that the JDK does not have does not exist.
     */
    private static boolean isJdkPackage(String name) {
        return name.startsWith("java.");
    }

    /**
     * Whether a qualified name that is not in the JDK can be a class: the
     * runtime has it, or the runtime classes are not known.
     */
    private boolean isRuntimeClass(String name) {
        return runtimeClasses == null || runtimeClasses.resolveQualified(name) != null;
    }

    private static boolean isPackageName(String name) {
        return !name.isEmpty() && !Character.isUpperCase(name.charAt(0));
    }

    private static boolean isNamespace(Symbol symbol) {
        return symbol instanceof Symbol.Builtin b
            && b.isConstant()
            && b.property().type() instanceof Type.ClassType ct
            && ct.decl().kind() == TypeDecl.Kind.NAMESPACE;
    }

    private static boolean isNamespaceMember(Symbol symbol, String name) {
        var decl = ((Type.ClassType) ((Symbol.Builtin) symbol).property().type()).decl();
        return !decl.findMethods(name).isEmpty() || decl.findProperty(name) != null;
    }

    /**
     * Resolve a type annotation, including its type arguments, and report
     * each type that is not defined on the given span.
     *
     * @return the declaration of the type, or null
     */
    TypeDecl resolveType(TypeRef type, Span span) {
        if( !(type instanceof TypeRef.Named named) )
            return null;
        var unresolved = new ArrayList<String>();
        resolveNamed(named, unresolved);
        for( var name : unresolved )
            error(ErrorCode.E0220, "`" + name + "` is not defined", span);
        return typeDecls.get(named);
    }

    private Type resolveNamed(TypeRef.Named type, List<String> unresolved) {
        var name = type.name().text();
        TypeDecl decl = null;
        Type special = null;
        if( "void".equals(name) )
            special = Type.VOID;
        else if( PRIMITIVE_TYPES.contains(name) )
            decl = stdlib.standardType(type.typeName());
        else if( name.contains(".") ) {
            decl = stdlib.resolveClass(name);
            // a class that is not in the JDK, such as a class of the runtime or
            // of a dependency, is opaque
            if( decl == null && !isJdkPackage(name) && isRuntimeClass(name) )
                decl = TypeDecl.opaque(name);
        }
        else {
            decl = typeDeclOf(lookup.apply(name));
        }
        var index = unresolved.size();
        if( decl == null && special == null )
            unresolved.add(null);
        var args = new ArrayList<Type>();
        // a `?` type argument is untyped, as in the Groovy AST (not a wildcard)
        for( var arg : type.args() )
            args.add(arg instanceof TypeRef.Named n ? resolveNamed(n, unresolved) : Type.UNKNOWN);
        // the name is shown with the type arguments, which are resolved by now
        if( decl == null && special == null )
            unresolved.set(index, groovyName(type));
        Type result;
        if( special != null )
            result = special;
        else if( decl == null )
            result = Type.UNKNOWN;
        else if( decl.javaClass() == Object.class )
            result = Type.OBJECT;
        else
            result = stdlib.typeOf(decl, args).withNullable(type.nullable());
        typeRefs.put(type, result);
        if( decl != null )
            typeDecls.put(type, decl);
        return result;
    }

    /**
     * The name of a type as Groovy shows it: the qualified name of a resolved
     * class, with the type arguments, e.g. {@code Foo<java.lang.Integer>}.
     */
    private String groovyName(TypeRef type) {
        if( !(type instanceof TypeRef.Named named) )
            return "java.lang.Object";
        var name = named.name().text();
        var decl = typeDecls.get(named);
        var result = new StringBuilder(decl != null && !PRIMITIVE_TYPES.contains(name) ? decl.qualifiedName() : name);
        if( !named.args().isEmpty() ) {
            result.append('<');
            result.append(named.args().stream().map(this::groovyName).collect(Collectors.joining(", ")));
            result.append('>');
        }
        return result.toString();
    }

    static TypeDecl typeDeclOf(Symbol symbol) {
        if( symbol instanceof Symbol.TopLevel tl )
            return tl.type();
        if( symbol instanceof Symbol.PipelinePart pp )
            return pp.type();
        if( symbol instanceof Symbol.Builtin b )
            return b.type();
        return null;
    }

    private static Expr unparen(Expr expr) {
        while( expr instanceof Expr.Paren p )
            expr = p.expr();
        return expr;
    }

    private void error(ErrorCode code, String message, Span span) {
        report.accept(Diagnostic.of(code, message, source, span, null));
    }
}
