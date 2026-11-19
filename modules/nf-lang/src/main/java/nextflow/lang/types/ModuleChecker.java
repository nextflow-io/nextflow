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
package nextflow.lang.types;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.IdentityHashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.function.Function;

import nextflow.lang.ast.Arg;
import nextflow.lang.ast.Block;
import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Directive;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.NodeMap;
import nextflow.lang.ast.Nodes;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.Section;
import nextflow.lang.ast.Stmt;
import nextflow.lang.ast.TypeRef;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.resolve.ConfigModule;
import nextflow.lang.resolve.LegacySpans;
import nextflow.lang.resolve.Module;
import nextflow.lang.resolve.Resolution;
import nextflow.lang.resolve.Symbol;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;
import nextflow.script.types.Channel;
import nextflow.script.types.ParamsMap;
import nextflow.script.types.Value;

import static nextflow.lang.types.Assignability.fields;
import static nextflow.lang.types.Assignability.isAssignableFrom;
import static nextflow.lang.types.Assignability.isDynamic;
import static nextflow.lang.types.Assignability.isEqual;
import static nextflow.lang.types.Assignability.isNullable;
import static nextflow.lang.types.Assignability.isObject;
import static nextflow.lang.types.Assignability.isParams;
import static nextflow.lang.types.Assignability.isRecord;
import static nextflow.lang.types.Inference.elementType;
import static nextflow.lang.types.Inference.hasUnbound;
import static nextflow.lang.types.Inference.isFunctional;
import static nextflow.lang.types.Inference.makeType;

/**
 * Check the types of a typed module: a port of Nextflow's
 * {@code TypeCheckingVisitor}, {@code ReturnStatementVisitor} and
 * {@code DataflowOpResolver} onto the new AST, with the same rules and
 * messages.
 *
 * <p>The former checker stored inferred types in the Groovy AST and computed
 * the type of an expression lazily, on first use, when it had not been visited
 * yet. This checker keeps the same order of visits and the same laziness, with
 * the inferred types in side tables, so that it infers the same types: a call
 * to a function declared later in the module sees its declared return type,
 * and closures whose call is not resolved are not checked.
 *
 * <p>The expressions of a config file are typed by a checker without a
 * module (see {@link ConfigTypes}), which never meets script declarations.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
final class ModuleChecker {

    private final TypeChecker checker;
    private final Stdlib stdlib;
    private final Module module;
    private final Node root;
    private final int nodeCount;
    private final SourceFile source;
    private final Resolution resolution;
    private final LegacySpans spans;

    private final Table<Type> types;
    private final Table<MethodDecl> targets;
    private final Table<PropertyDecl> properties;
    private final Table<Symbol.TopLevel> callees;
    private final Table<Type> returnTypes;
    private final Table<ParamDecl.NamedParam> namedParams;

    // set after the analysis, so that its tables (the Typing) no longer change
    private boolean frozen;
    private final List<Diagnostic> diagnostics = new ArrayList<>();

    // the inferred types of variables and params, as the former checker
    // stored them on their declarations
    private final Map<Symbol.Local,Type> localTypes = new IdentityHashMap<>();
    // the type of each catch param, for the catch clause being visited
    private final Map<Symbol.Local,Type> catchTypes = new IdentityHashMap<>();
    // the types of named arguments, which are not nodes
    private final Map<Node,Type> namedArgsTypes = new IdentityHashMap<>();

    // the qualified type names, which messages show qualified (by identity)
    private final Map<Type,Boolean> qualifiedTypes = new IdentityHashMap<>();

    private final Type nullableObject;
    private final TypeDecl channelDecl;
    private final TypeDecl valueDecl;
    private final TypeDecl bagDecl;
    private final TypeDecl listDecl;
    private final TypeDecl mapDecl;
    private final TypeDecl iterableDecl;
    private final Type stringType;
    private final Type integerType;
    private final Type floatType;
    private final Type booleanType;
    private final Type pathType;

    private boolean hasParamsBlock;
    private Type paramsType;
    private Decl.Output outputBlock;

    // the type of `params` in a config file, or null
    private final Function<Expr.Ident,Type> configParams;

    ModuleChecker(TypeChecker checker, Module module, Resolution resolution) {
        this(checker.stdlib(), checker, module, module.root(), module.root().nodeCount(), module.source(), new LegacySpans(module.root()), resolution, null);
    }

    /**
     * A checker of the expressions of a config file.
     *
     * @param stdlib
     * @param config
     * @param resolution
     * @param params the type of a reference to {@code params}, or null for the default type
     */
    ModuleChecker(Stdlib stdlib, ConfigModule config, Resolution resolution, Function<Expr.Ident,Type> params) {
        this(stdlib, null, null, config.root(), config.root().nodeCount(), config.source(), new LegacySpans(config.root()), resolution, params);
    }

    private ModuleChecker(Stdlib stdlib, TypeChecker checker, Module module, Node root, int n, SourceFile source, LegacySpans spans, Resolution resolution, Function<Expr.Ident,Type> configParams) {
        this.checker = checker;
        this.stdlib = stdlib;
        this.module = module;
        this.root = root;
        this.nodeCount = n;
        this.source = source;
        this.resolution = resolution;
        this.spans = spans;
        this.configParams = configParams;
        this.types = new Table<>();
        this.targets = new Table<>();
        this.properties = new Table<>();
        this.callees = new Table<>();
        this.returnTypes = new Table<>();
        this.namedParams = new Table<>();
        this.nullableObject = new Type.ClassType(stdlib.decl(Object.class), List.of(), true);
        this.channelDecl = stdlib.decl(Channel.class);
        this.valueDecl = stdlib.decl(Value.class);
        this.bagDecl = stdlib.decl(nextflow.script.types.shim.Bag.class);
        this.listDecl = stdlib.decl(nextflow.script.types.shim.List.class);
        this.mapDecl = stdlib.decl(nextflow.script.types.shim.Map.class);
        this.iterableDecl = stdlib.decl(nextflow.script.types.shim.Iterable.class);
        this.stringType = stdlib.typeOf(String.class);
        this.integerType = stdlib.typeOf(Integer.class);
        this.floatType = stdlib.typeOf(Double.class);
        this.booleanType = stdlib.typeOf(Boolean.class);
        this.pathType = stdlib.typeOf(java.nio.file.Path.class);
        if( module != null )
            this.paramsType = paramsType(module);
    }

    /** The results so far, which other modules read while this module is checked. */
    Typing typing() {
        return new Typing(types.checked, targets.checked, properties.checked, callees.checked, returnTypes.checked, namedParams.checked, diagnostics);
    }

    /**
     * Keep the results computed from now on (by on-demand queries) apart
     * from the tables of the analysis, so that the tables do not depend on
     * the queries made after the analysis.
     */
    void freeze() {
        frozen = true;
    }

    /**
     * A table of results: those of the analysis, and after it those of
     * on-demand queries, which are kept in a cache of their own.
     */
    private final class Table<V> {
        final NodeMap<V> checked = new NodeMap<>(nodeCount);
        private NodeMap<V> cache;

        V get(Node node) {
            var result = checked.get(node);
            if( result == null && cache != null )
                result = cache.get(node);
            return result;
        }

        void put(Node node, V value) {
            if( !frozen ) {
                checked.put(node, value);
                return;
            }
            if( cache == null )
                cache = new NodeMap<>(nodeCount);
            cache.put(node, value);
        }
    }

    Typing check() {
        Decl.Params params = null;
        Decl entry = null;
        Decl.Snippet snippet = null;
        var functions = new ArrayList<Decl.Function>();
        var processes = new ArrayList<Decl.Process>();
        var agents = new ArrayList<Decl.Agent>();
        var workflows = new ArrayList<Decl>();
        var hasDeclarations = false;
        for( var decl : module.root().decls() ) {
            // TODO(java21): pattern switch
            if( decl instanceof Decl.FeatureFlag d )
                visitFeatureFlag(d);
            else if( decl instanceof Decl.Params d )
                params = d;
            else if( decl instanceof Decl.Function d )
                functions.add(d);
            else if( decl instanceof Decl.Process d )
                processes.add(d);
            else if( decl instanceof Decl.Agent d )
                agents.add(d);
            else if( decl instanceof Decl.Workflow d )
                workflows.add(d);
            else if( decl instanceof Decl.UnnamedWorkflow d ) {
                workflows.add(d);
                entry = d;
            }
            else if( decl instanceof Decl.Snippet d )
                snippet = d;
            else if( decl instanceof Decl.Output d )
                outputBlock = d;
            if( !(decl instanceof Decl.Snippet || decl instanceof Decl.Error) )
                hasDeclarations = true;
        }
        if( snippet != null ) {
            workflows.add(snippet);
            if( !hasDeclarations )
                entry = snippet;
        }

        if( params != null ) {
            for( var param : params.params() ) {
                visitParameter(param, true);
                hasParamsBlock = true;
            }
        }
        for( var d : functions )
            visitFunction(d);
        var exports = checker.resolver().exports(module);
        for( var d : processes ) {
            if( d.body() == null )
                continue;
            if( exports.isTyped(d) )
                visitProcessV2(d);
            else
                visitProcessV1(d);
        }
        for( var d : agents )
            visitAgent(d);
        for( var d : workflows )
            visitWorkflow(d);
        if( outputBlock != null ) {
            for( var output : outputBlock.outputs() )
                visitOutput(output);
        }
        return typing();
    }

    /**
     * The type of {@code params} in the entry workflow and output block of a
     * script: the params block, or else the declared params, if any. Known
     * before the module is checked, for on-demand queries on a module that
     * is not checked.
     */
    private Type paramsType(Module module) {
        Decl.Params params = null;
        Decl entry = null;
        var hasSnippet = false;
        var hasDeclarations = false;
        for( var decl : module.root().decls() ) {
            if( decl instanceof Decl.Params d )
                params = d;
            else if( decl instanceof Decl.UnnamedWorkflow d )
                entry = d;
            else if( decl instanceof Decl.Snippet )
                hasSnippet = true;
            if( !(decl instanceof Decl.Snippet || decl instanceof Decl.Error) )
                hasDeclarations = true;
        }
        if( entry == null && !(hasSnippet && !hasDeclarations) )
            return null;
        return params != null ? paramsType(params) : checker.declaredParams(module);
    }

    /**
     * The type of {@code params} in the entry workflow and output block of a
     * script with a params block.
     */
    private Type paramsType(Decl.Params params) {
        var base = stdlib.decl(ParamsMap.class);
        var decl = TypeDecl.ofParams(base, params, d -> {
            var result = new ArrayList<PropertyDecl>();
            for( var param : params.params() )
                result.add(new PropertyDecl(d, param.name().text(), declaredType(module, param), null, false));
            return new TypeDecl.Members(List.of(), List.of(), result, List.of(), null);
        });
        return new Type.ClassType(decl);
    }

    // -- script declarations

    private void visitFeatureFlag(Decl.FeatureFlag node) {
        var flag = stdlib.featureFlags().get(node.name().text());
        if( flag == null )
            return;
        var expectedType = flag.type();
        var actualType = literalType(node.value());
        if( !isAssignableFrom(expectedType, actualType) )
            error(ErrorCode.E0300, "Feature flag `" + node.name().text() + "` expects a " + getName(expectedType) + " but received a " + getName(actualType), node.span());
    }

    private void visitParameter(Param node, boolean allowPathCoercion) {
        if( node.value() == null )
            return;
        var expectedType = declaredType(module, node);
        var actualType = typeOf(node.value());
        if( isAssignableFrom(expectedType, actualType) )
            return;
        if( allowPathCoercion && isEqual(expectedType, pathType) && isEqual(actualType, stringType) )
            return;
        error(ErrorCode.E0301, "Parameter `" + node.name().text() + "` with type " + getName(expectedType) + " cannot be assigned to default value with type " + getName(actualType), node.span());
    }

    private void visitFunction(Decl.Function node) {
        for( var param : node.params() ) {
            checkLegacyType(param, param.span());
            visitParameter(param, false);
        }
        visitBlock(node.body());

        // check return statements against declared return type
        var returnType = declaredReturnType(module, node);
        var visitor = new ReturnChecker(returnType, false);
        visitor.visit(node.span(), node.body());

        var inferred = visitor.inferredReturnType;
        if( inferred != null && isDynamic(returnType) )
            returnTypes.put(node, inferred);
    }

    private void visitProcessV2(Decl.Process node) {
        visitProcessDirectives(node.directives());
        if( node.stage() != null ) {
            for( var call : node.stage().calls() )
                visitExpr(call);
        }
        if( node.when() != null )
            visitExpr(node.when().condition());
        visitBlock(node.body().body());
        if( node.stub() != null )
            visitBlock(node.stub().body());
        var outputs = outputs(node.output());
        visitOutputs(outputs);
        checkOutputSources(outputs, "Process output");
        if( node.topic() != null )
            visitProcessTopics(node.topic().topics());
    }

    /**
     * An untyped process in a typed script (declared before static typing
     * is enabled): the directives, inputs and outputs are checked as calls.
     */
    private void visitProcessV1(Decl.Process node) {
        for( var directive : node.directives() )
            visitCall(directiveCall(directive));
        if( node.input() instanceof Section.LegacyInput s ) {
            for( var input : s.inputs() )
                visitCall(directiveCall(input));
        }
        if( node.output() instanceof Section.OutputLegacy s ) {
            for( var output : s.outputs() )
                visitCall(directiveCall(output));
        }
        if( node.when() != null )
            visitExpr(node.when().condition());
        visitBlock(node.body().body());
        if( node.stub() != null )
            visitBlock(node.stub().body());
    }

    private void visitAgent(Decl.Agent node) {
        if( node.prompt() == null )
            return;
        visitProcessDirectives(node.directives());
        // several outputs are reported by the resolver, and not checked
        if( !(node.output() instanceof Section.OutputNamed s && s.outputs().size() > 1) )
            visitOutputs(outputs(node.output()));
        visitBlock(node.prompt().body());
    }

    private void visitProcessDirectives(List<Directive> directives) {
        for( var directive : directives ) {
            var args = directive.args();
            if( args.size() == 1 && args.get(0) instanceof Expr.Closure ) {
                var name = directive.name().text();
                warning(ErrorCode.W0300, "Closure is no longer required for dynamic process directives", new Span(directive.span().start(), directive.span().start() + name.length()));
                continue;
            }
            visitCall(directiveCall(directive));
        }
    }

    private void visitWorkflow(Decl decl) {
        // TODO(java21): pattern switch
        if( decl instanceof Decl.Workflow d ) {
            visitBlock(d.main().body());
            var emits = outputs(d.emit());
            checkWorkflowEmitTypes(emits);
            visitOutputs(emits);
            checkOutputSources(emits, "Workflow emit");
        }
        else if( decl instanceof Decl.UnnamedWorkflow d ) {
            visitBlock(d.main().body());
            visitWorkflowOutputs(d.span(), d.publish());
            if( d.onComplete() != null )
                visitBlock(d.onComplete().body());
            if( d.onError() != null )
                visitBlock(d.onError().body());
        }
        else if( decl instanceof Decl.Snippet d ) {
            visitBlock(d.body());
            visitWorkflowOutputs(d.span(), null);
        }
    }

    private void visitWorkflowOutputs(Span span, Section.Publish publish) {
        var publishers = publish != null ? publish.outputs() : List.<Param>of();
        if( outputBlock != null && publishers.isEmpty() )
            error(ErrorCode.E0302, "Output block is defined but entry workflow does not define a `publish:` section", span);
        if( outputBlock == null && !publishers.isEmpty() )
            error(ErrorCode.E0303, "Entry workflow defines a `publish:` section but no output block is defined", new Span(publishers.get(0).span().start(), publishers.get(publishers.size() - 1).span().end()));
        if( outputBlock == null )
            return;

        for( var publisher : publishers ) {
            var name = publisher.name().text();
            var decl = outputBlock.outputs().stream()
                .filter(output -> output.name().text().equals(name))
                .findFirst().orElse(null);
            if( decl == null ) {
                error(ErrorCode.E0304, "Workflow output `" + name + "` was assigned in the entry workflow but not declared in the output block", publisher.span());
                continue;
            }
            var value = publisher.value();
            visitExpr(value);
            var sourceType = typeOf(value);
            var targetType = asDataflowType(typeRef(module, decl.type()), sourceType);
            if( !isAssignableFrom(targetType, sourceType) )
                error(ErrorCode.E0305, "Workflow output `" + name + "` with type " + getName(targetType) + " cannot be assigned to value with type " + getName(sourceType), publisher.span());
        }
    }

    private Type asDataflowType(Type type, Type sourceType) {
        if( isDataflow(type) )
            return type;
        if( isValue(sourceType) )
            return makeType(valueDecl.asType(), type);
        return type;
    }

    private void checkWorkflowEmitTypes(List<Node> emits) {
        for( var emit : emits ) {
            if( !(emit instanceof Param p) )
                continue;
            var type = declaredType(module, p);
            if( isDynamic(type) || isDataflow(type) )
                continue;
            error(ErrorCode.E0306, "Workflow emit `" + p.name().text() + "` must be declared as a Channel or Value, not " + getName(type), outputTargetSpan(p));
        }
    }

    /**
     * Visit the outputs of a process, workflow or agent: a named output with
     * a value is an assignment to its name, any other output is an
     * expression.
     */
    private void visitOutputs(List<Node> outputs) {
        for( var output : outputs ) {
            if( output instanceof Param p ) {
                if( !isNamedOutputWithoutValue(p) )
                    applyAssignment(p, null, p.value(), null, p.span());
            }
            else {
                visitExpr((Expr) output);
            }
        }
    }

    /**
     * Check each typed output name (e.g. `x: T`) against the body
     * variable that it refers to, as if it were `x: T = x`.
     */
    private void checkOutputSources(List<Node> outputs, String typeLabel) {
        for( var output : outputs ) {
            if( !(output instanceof Param p) || !isNamedOutputWithoutValue(p) || p.type() == null )
                continue;
            if( !(resolution.refs().get(p.value()) instanceof Symbol.Local local) )
                continue;
            var targetType = declaredType(module, p);
            var sourceType = variableType(local);
            if( !isAssignableFrom(targetType, sourceType) )
                error(ErrorCode.E0307, typeLabel + " `" + p.name().text() + "` with type " + getName(targetType) + " cannot be assigned to value with type " + getName(sourceType), outputTargetSpan(p));
        }
    }

    private void visitProcessTopics(List<Expr.Binary> topics) {
        for( var topic : topics ) {
            visitExpr(topic.left());
            visitExpr(topic.right());
            var targetType = typeOf(topic.right());
            if( !isEqual(stringType, targetType) )
                error(ErrorCode.E0308, "Topic name should be a String but was specified as a " + getName(targetType), spanOf(topic.right()));
        }
    }

    private void visitOutput(Decl.WorkflowOutput node) {
        var elementType = dataflowElementType(typeRef(module, node.type()));
        for( var stmt : node.body().stmts() ) {
            var call = asCallStmt(stmt);
            if( call == null )
                continue;
            if( checkPublishStatements(call, elementType) )
                continue;
            visitCall(call);
        }
    }

    private boolean checkPublishStatements(CallView call, Type elementType) {
        if( !"path".equals(call.name()) || call.args().size() != 1 )
            return false;
        if( !(call.args().get(0) instanceof Expr.Closure closure) )
            return false;
        if( closure.params().size() == 1 && resolution.decls().get(closure.params().get(0)) instanceof Symbol.Local local ) {
            localTypes.put(local, elementType);
            types.put(closure.params().get(0), elementType);
        }
        var stmts = closure.body().stmts();
        var checkPublish = stmts.stream().anyMatch(stmt -> asPublishStatement(stmt) != null);
        for( var stmt : stmts ) {
            if( checkPublish )
                checkPublishStatement(stmt);
            else
                visitStmt(stmt);
        }
        return true;
    }

    private void checkPublishStatement(Stmt node) {
        var publish = asPublishStatement(node);
        if( publish == null ) {
            error(ErrorCode.E0309, "Statement is not a valid publish statement (hint: make sure right-hand side of `>>` expression is wrapped in parentheses)", node.span());
            return;
        }
        var source = publish.left();
        var target = publish.right();
        visitExpr(source);
        visitExpr(target);
        var sourceType = typeOf(source);
        if( !isAssignableFrom(pathType, sourceType) && !isAssignableFrom(iterableDecl.asType(), sourceType) )
            error(ErrorCode.E0310, "Publish source should be a Path or Iterable<Path> but was specified as a " + getName(sourceType), spanOf(source));
        var targetType = typeOf(target);
        if( !isAssignableFrom(stringType, targetType) )
            error(ErrorCode.E0311, "Publish target should be a String but was specified as a " + getName(targetType), spanOf(target));
    }

    private static Expr.Binary asPublishStatement(Stmt node) {
        while( node instanceof Stmt.Labeled l )
            node = l.stmt();
        return node instanceof Stmt.ExprStmt es
            && es.expr() instanceof Expr.Binary be
            && be.op() == Expr.BinaryOp.RIGHT_SHIFT ? be : null;
    }

    // -- statements

    private void visitBlock(Block block) {
        for( var stmt : block.stmts() )
            visitStmt(stmt);
    }

    private void visitStmt(Stmt stmt) {
        // TODO(java21): pattern switch
        if( stmt instanceof Stmt.ExprStmt s ) {
            visitExpr(s.expr());
        }
        else if( stmt instanceof Stmt.Assign s ) {
            applyAssignment(s.target(), s.op(), s.value(), null, s.span());
        }
        else if( stmt instanceof Stmt.VarDecl s ) {
            for( var name : s.names() )
                checkLegacyType(name, name.name().span());
            if( s.init() == null )
                return;
            if( s.tuple() )
                applyAssignment(null, null, s.init(), s.names(), s.span());
            else
                applyAssignment(s.names().get(0), null, s.init(), null, s.span());
        }
        else if( stmt instanceof Stmt.MultiAssign s ) {
            applyAssignment(null, null, s.value(), s.targets(), s.span());
        }
        else if( stmt instanceof Stmt.If s ) {
            visitExpr(s.cond());
            visitBlock(s.then());
            if( s.orElse() instanceof Stmt.If elseIf )
                visitStmt(elseIf);
            else if( s.orElse() instanceof Block b )
                visitBlock(b);
        }
        else if( stmt instanceof Stmt.Try s ) {
            visitBlock(s.body());
            for( var clause : s.catches() ) {
                // each type of a multi-catch is a catch clause of its own
                var local = resolution.decls().get(clause.variable()) instanceof Symbol.Local l ? l : null;
                if( clause.types().isEmpty() ) {
                    visitBlock(clause.body());
                    continue;
                }
                for( var type : clause.types() ) {
                    if( local != null )
                        catchTypes.put(local, typeRef(module, type).withNullable(false));
                    visitBlock(clause.body());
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

    private void checkLegacyType(Param param, Span span) {
        if( param.legacyType() )
            error(ErrorCode.E0312, "Legacy type annotations are not supported with static typing -- use `name: Type` instead", span);
    }

    /**
     * Check an assignment or declaration. The target is one of: an
     * expression (assignment), a declared or output name ({@code Param}), or
     * a list of names (tuple assignment or declaration).
     *
     * @param target an Expr or a Param, or null for a tuple
     * @param op the assignment operator, or null for {@code =}
     * @param value
     * @param tuple the names of a tuple assignment, or null
     * @param span the span of the assignment
     */
    private void applyAssignment(Node target, Stmt.AssignOp op, Expr value, List<? extends Node> tuple, Span span) {
        if( target instanceof Expr e )
            visitExpr(e);
        visitExpr(value);
        var targetType = tuple != null ? Type.UNKNOWN : targetType(target);
        var sourceType = typeOf(value);

        if( target instanceof Expr e && isRecordField(e) ) {
            error(ErrorCode.E0313, "Record fields cannot be assigned -- records are immutable", span);
            return;
        }

        // a call with no return value (e.g. a function with a void return type or a
        // process/workflow that declares no outputs) cannot be assigned to a variable
        if( sourceType == Type.VOID ) {
            error(ErrorCode.E0314, "Cannot assign the result of a call that does not return a value", span);
            return;
        }

        // a compound assignment (e.g. `total += 1`) is equivalent to applying the
        // corresponding binary operator and assigning the result (e.g. `total = total + 1`),
        // so resolve the operator result type and use it as the source type
        var opMethod = op != null ? compoundAssignmentMethod(op) : null;
        if( opMethod != null ) {
            if( isDynamic(targetType) || isDynamic(sourceType) )
                return;
            var resultType = resolveOpResultType(targetType, sourceType, opsType(targetType), opsType(sourceType), opMethod);
            if( resultType == null ) {
                error(ErrorCode.E0315, String.format("The `%s` operator is not defined for operands with types %s and %s", op.text, getName(targetType), getName(sourceType)), span);
                return;
            }
            sourceType = resultType;
        }

        if( isAssignableFrom(targetType, sourceType) ) {
            if( tuple != null )
                applyTupleAssignment(tuple, sourceType, span);
            else
                inferTargetType(target, targetType, sourceType);
        }
        else {
            error(ErrorCode.E0316, "Assignment target with type " + getName(targetType) + " cannot be assigned to value with type " + getName(sourceType), span);
        }
    }

    /** The type of an assignment target before the assignment. */
    private Type targetType(Node target) {
        if( target instanceof Expr e )
            return typeOf(e);
        var p = (Param) target;
        // the name of a declaration or of a named output
        if( resolution.decls().get(p) instanceof Symbol.Local local )
            return unbound(variableType(local));
        var cached = types.get(p);
        if( cached != null )
            return unbound(cached);
        var result = declaredType(module, p);
        types.put(p, result);
        return result;
    }

    /**
     * Record the type of an untyped variable from its assigned value.
     */
    private void inferTargetType(Node target, Type targetType, Type sourceType) {
        if( target instanceof Param p ) {
            if( !isDynamic(declaredType(module, p)) )
                return;
            types.put(p, sourceType);
            if( resolution.decls().get(p) instanceof Symbol.Local local )
                localTypes.put(local, sourceType);
            return;
        }
        if( !(unparen((Expr) target) instanceof Expr.Ident ident) )
            return;
        var symbol = resolution.refs().get(ident);
        if( !(symbol instanceof Symbol.Local local) ) {
            // an undeclared name is a dynamic variable
            if( symbol == null )
                types.put(ident, sourceType);
            return;
        }
        if( !isDynamic(declaredType(local)) )
            return;
        types.put(ident, sourceType);
        // an implicit declaration (`x = 1`) declares the variable
        if( local.binder() == ident ) {
            localTypes.put(local, sourceType);
            return;
        }
        // a variable declared with an empty value (e.g. `[]`) takes the type of its next assignment
        if( hasUnbound(targetType) && !isDynamic(sourceType) && isVariableDeclaration(local) )
            localTypes.put(local, sourceType);
    }

    private boolean isRecordField(Expr target) {
        return unparen(target) instanceof Expr.Property pe && isRecord(typeOf(pe.receiver()));
    }

    private static String compoundAssignmentMethod(Stmt.AssignOp op) {
        // TODO(java21): pattern switch
        switch( op ) {
            case ADD:                   return "plus";
            case SUB:                   return "minus";
            case MUL:                   return "multiply";
            case DIV:                   return "div";
            case MOD:                   return "mod";
            case POWER:                 return "power";
            case LEFT_SHIFT:            return "leftShift";
            case RIGHT_SHIFT:           return "rightShift";
            case UNSIGNED_RIGHT_SHIFT:  return "rightShiftUnsigned";
            case BIT_AND:               return "and";
            case BIT_OR:                return "or";
            case BIT_XOR:               return "xor";
            default:                    return null;
        }
    }

    private void applyTupleAssignment(List<? extends Node> targets, Type sourceType, Span span) {
        if( !(sourceType instanceof Type.TupleType tt) ) {
            error(ErrorCode.E0317, "Tuple assignment is not compatible with type " + getName(sourceType), tupleSpan(targets, span));
            return;
        }
        var components = tt.components();
        if( components.isEmpty() )
            return;
        if( targets.size() == components.size() ) {
            for( int i = 0; i < targets.size(); i++ ) {
                var target = targets.get(i);
                types.put(target, components.get(i));
                var local = resolution.decls().get(target) instanceof Symbol.Local l ? l
                    : resolution.refs().get(target) instanceof Symbol.Local l2 && l2.binder() == target ? l2
                    : null;
                if( local != null )
                    localTypes.put(local, components.get(i));
            }
        }
        else {
            error(ErrorCode.E0318, "Assignment target with " + targets.size() + " components cannot be assigned to tuple with " + components.size() + " components", tupleSpan(targets, span));
        }
    }

    /** The span of the targets of a tuple assignment, from the start of the statement to the closing paren. */
    private Span tupleSpan(List<? extends Node> targets, Span span) {
        var text = source.text();
        var end = targets.get(targets.size() - 1).span().end();
        while( end < text.length() && text.charAt(end) != ')' )
            end++;
        return new Span(span.start(), Math.min(end + 1, text.length()));
    }

    // -- expressions

    private void visitExpr(Expr expr) {
        // TODO(java21): pattern switch
        if( expr instanceof Expr.Paren e ) {
            visitExpr(e.expr());
        }
        else if( expr instanceof Expr.InterpStr e ) {
            for( var part : e.parts() ) {
                if( part instanceof Expr.Interp i )
                    visitExpr(i.expr());
            }
        }
        else if( expr instanceof Expr.ListLit e ) {
            visitList(e);
        }
        else if( expr instanceof Expr.MapLit e ) {
            visitMap(e);
        }
        else if( expr instanceof Expr.Closure e ) {
            visitClosure(e);
        }
        else if( expr instanceof Expr.Property e ) {
            visitProperty(e);
        }
        else if( expr instanceof Expr.Call e ) {
            visitCall(callView(e));
        }
        else if( expr instanceof Expr.Invoke e ) {
            visitCall(invokeView(e));
        }
        else if( expr instanceof Expr.Index e ) {
            visitBinary(e, e.receiver(), e.index(), null);
        }
        else if( expr instanceof Expr.Unary e ) {
            visitExpr(e.operand());
            if( e.op() != Expr.UnaryOp.NOT )
                visitUnary(e);
        }
        else if( expr instanceof Expr.Binary e ) {
            if( e.op() == Expr.BinaryOp.ELVIS ) {
                visitExpr(e.left());
                visitExpr(e.right());
                applyConditional(e, e.left(), e.right());
            }
            else if( e.op() == Expr.BinaryOp.RANGE || e.op() == Expr.BinaryOp.RANGE_EXCLUSIVE ) {
                visitRange(e);
            }
            else {
                visitBinary(e, e.left(), e.right(), e.op());
            }
        }
        else if( expr instanceof Expr.Ternary e ) {
            visitExpr(e.cond());
            visitExpr(e.then());
            visitExpr(e.orElse());
            applyConditional(e, e.then(), e.orElse());
        }
        else if( expr instanceof Expr.Cast e ) {
            visitCast(e);
        }
        else if( expr instanceof Expr.InstanceOf e ) {
            visitExpr(e.expr());
        }
        else if( expr instanceof Expr.New e ) {
            var type = typeRef(module, e.type());
            if( isRecord(type) )
                error(ErrorCode.E0335, "Record type " + getName(type) + " cannot be used as a constructor -- use `record()` instead", spanOf(e));
            for( var arg : e.args() )
                visitExpr(arg instanceof Expr.NamedArg na ? na.value() : (Expr) arg);
        }
    }

    private void visitList(Expr.ListLit node) {
        for( var el : node.elements() )
            visitExpr(el);

        Type elementType = null;
        for( var el : node.elements() ) {
            var type = typeOf(el);
            if( elementType == null ) {
                elementType = type;
            }
            else if( !isEqual(elementType, type) ) {
                error(ErrorCode.E0339, String.format("List expression has inconsistent element types -- some elements have type %s while others have type %s", getName(elementType), getName(type)), spanOf(node));
                elementType = Type.UNKNOWN;
                break;
            }
        }

        if( elementType != null )
            types.put(node, makeType(listDecl.asType(), elementType));
    }

    private void visitMap(Expr.MapLit node) {
        for( var entry : node.entries() ) {
            visitExpr(entry.key());
            visitExpr(entry.value());
        }
        if( node.entries().isEmpty() )
            return;
        // infer key and value type args, falling back to `?` when heterogeneous
        var keyType = commonType(node.entries().stream().map(e -> typeOf(e.key())).toList());
        var valueType = commonType(node.entries().stream().map(e -> typeOf(e.value())).toList());
        types.put(node, makeType(mapDecl.asType(), keyType, valueType));
    }

    private static Type commonType(List<Type> types) {
        return types.stream()
            .reduce((a, b) -> isEqual(a, b) ? a : Type.UNKNOWN)
            .orElse(Type.UNKNOWN);
    }

    private void visitClosure(Expr.Closure node) {
        for( var param : node.params() ) {
            if( param.value() != null )
                visitExpr(param.value());
        }
        visitBlock(node.body());

        // resolve return type and check against declared return type. A closure
        // always returns its last expression, and a void signature discards it,
        // so there is nothing to check against.
        var returnType = returnTypes.get(node);
        if( returnType != null && returnType != Type.VOID ) {
            // any value can be coerced to a boolean, so a predicate can return any
            // type, as long as it returns a value
            var coerce = isEqual(returnType, booleanType);
            var visitor = new ReturnChecker(returnType, coerce);
            visitor.visit(node.span(), node.body());
            if( visitor.inferredReturnType != null )
                returnTypes.put(node, visitor.inferredReturnType);
        }
    }

    private void visitRange(Expr.Binary node) {
        visitExpr(node.left());
        visitExpr(node.right());
        var lhsType = typeOf(node.left());
        var rhsType = typeOf(node.right());

        if( !isEqual(lhsType, rhsType) ) {
            error(ErrorCode.E0340, "Lower bound and upper bound of range expression should have the same type", spanOf(node));
            types.put(node, Type.UNKNOWN);
            return;
        }

        Type elementType = null;
        if( isEqual(integerType, lhsType) )
            elementType = integerType;
        else if( isEqual(stringType, lhsType) )
            elementType = stringType;

        if( elementType != null ) {
            types.put(node, makeType(listDecl.asType(), elementType));
        }
        else {
            error(ErrorCode.E0341, "Range expression with elements of type " + getName(lhsType) + " is not supported", spanOf(node));
            types.put(node, Type.UNKNOWN);
        }
    }

    private void visitUnary(Expr.Unary node) {
        var type = typeOf(node.operand());
        var method = switch( node.op() ) {
            case NEG -> "negative";
            case POS -> "positive";
            default -> "bitwiseNegate";
        };
        var resultType = resolveOpResultType(opsType(type), method);
        if( resultType != null )
            types.put(node, resultType);
        else
            error(ErrorCode.E0342, String.format("The `%s` operator is not defined for an operand with type %s", node.op().text, getName(type)), spanOf(node));
    }

    /**
     * Check a binary expression or an index expression ({@code op} is null).
     */
    private void visitBinary(Expr node, Expr left, Expr right, Expr.BinaryOp op) {
        visitExpr(left);
        visitExpr(right);

        if( op == Expr.BinaryOp.ADD && checkRecordSum(node, left, right) )
            return;
        if( op == null && checkTupleComponent(node, left, right) )
            return;

        var lhsType = typeOf(left);
        var rhsType = typeOf(right);
        if( isDynamic(lhsType) || isDynamic(rhsType) )
            return;

        var lhsOps = opsType(lhsType);
        var rhsOps = opsType(rhsType);

        Type resultType = null;
        if( op == null ) {
            resultType = resolveOpResultType(lhsType, rhsType, lhsOps, rhsOps, "getAt");
        }
        else {
            switch( op ) {
                case POWER:
                    resultType = resolveOpResultType(lhsType, rhsType, lhsOps, rhsOps, "power");
                    break;
                case MUL:
                    resultType = resolveOpResultType(lhsType, rhsType, lhsOps, rhsOps, "multiply");
                    break;
                case DIV:
                    resultType = resolveOpResultType(lhsType, rhsType, lhsOps, rhsOps, "div");
                    break;
                case MOD:
                    resultType = resolveOpResultType(lhsType, rhsType, lhsOps, rhsOps, "mod");
                    break;
                case ADD:
                    resultType = resolveOpResultType(lhsType, rhsType, lhsOps, rhsOps, "plus");
                    break;
                case SUB:
                    resultType = resolveOpResultType(lhsType, rhsType, lhsOps, rhsOps, "minus");
                    break;
                case LEFT_SHIFT:
                    resultType = resolveOpResultType(lhsType, rhsType, lhsOps, rhsOps, "leftShift");
                    break;
                case RIGHT_SHIFT:
                    resultType = resolveOpResultType(lhsType, rhsType, lhsOps, rhsOps, "rightShift");
                    break;
                case UNSIGNED_RIGHT_SHIFT:
                    resultType = resolveOpResultType(lhsType, rhsType, lhsOps, rhsOps, "rightShiftUnsigned");
                    break;
                case COMPARE:
                    resultType = resolveOpResultType(lhsType, rhsType, lhsOps, rhsOps, "compareTo");
                    break;
                case LT:
                case LE:
                case GT:
                case GE:
                    resultType = resolveOpResultType(lhsType, rhsType, lhsOps, rhsOps, "compareTo") != null ? booleanType : null;
                    break;
                case IN:
                case NOT_IN:
                    resultType = resolveOpResultType(lhsType, rhsType, lhsOps, rhsOps, "isCase");
                    break;
                case EQ:
                case NE:
                    resultType = Assignability.isComparable(lhsType, rhsType) || resolveOpResultType(lhsType, rhsType, lhsOps, rhsOps, "compareTo") != null
                        ? booleanType
                        : null;
                    break;
                case FIND:
                    resultType = isEqual(stringType, lhsType) && isEqual(stringType, rhsType) ? Type.UNKNOWN : null;
                    break;
                case MATCH:
                    resultType = isEqual(stringType, lhsType) && isEqual(stringType, rhsType) ? booleanType : null;
                    break;
                case BIT_AND:
                    resultType = resolveOpResultType(lhsType, rhsType, lhsOps, rhsOps, "and");
                    break;
                case BIT_XOR:
                    resultType = resolveOpResultType(lhsType, rhsType, lhsOps, rhsOps, "xor");
                    break;
                case BIT_OR:
                    resultType = resolveOpResultType(lhsType, rhsType, lhsOps, rhsOps, "or");
                    break;
                case AND:
                case OR:
                    return;
                default:
                    break;
            }
        }

        if( resultType != null )
            types.put(node, resultType);
        else
            error(ErrorCode.E0315, String.format("The `%s` operator is not defined for operands with types %s and %s", op != null ? op.text : "[", getName(lhsType), getName(rhsType)), spanOf(node));
    }

    /**
     * Resolve the type of a record sum.
     *
     * For example, the expression `record(foo: 1) + record(bar: '...')` has type
     * Record { foo: Integer ; bar: String }.
     */
    private boolean checkRecordSum(Expr node, Expr left, Expr right) {
        var lhsType = typeOf(left);
        var rhsType = typeOf(right);
        if( !isRecord(lhsType) || !isRecord(rhsType) )
            return false;
        types.put(node, recordSumType(lhsType, rhsType));
        return true;
    }

    /**
     * Resolve the type of a tuple component expression.
     *
     * For example, the expression `tuple('hello', 42, true)[1]` has type Integer.
     */
    private boolean checkTupleComponent(Expr node, Expr left, Expr right) {
        var lhsType = typeOf(left);
        if( !(lhsType instanceof Type.TupleType tt) )
            return false;
        var index = intLiteral(unparen(right));
        if( index == null ) {
            error(ErrorCode.E0336, "Tuple component index should be an integer literal", spanOf(right));
            return true;
        }
        var components = tt.components();
        if( components.isEmpty() )
            return true;
        if( index < 0 || index >= components.size() ) {
            error(ErrorCode.E0337, "Tuple component index is out of range -- it should range between 0 and " + (components.size() - 1), spanOf(node));
            return true;
        }
        types.put(node, components.get(index));
        return true;
    }

    private void applyConditional(Expr node, Expr trueExpr, Expr falseExpr) {
        var trueType = typeOf(trueExpr);
        var falseType = typeOf(falseExpr);
        var trueNull = isNullConstant(trueExpr);
        var falseNull = isNullConstant(falseExpr);

        Type resultType;
        boolean nullable = true;
        if( trueNull && falseNull ) {
            resultType = null;
        }
        else if( !trueNull && falseNull ) {
            resultType = trueType;
        }
        else if( trueNull ) {
            resultType = falseType;
        }
        else if( isDynamic(trueType) || isDynamic(falseType) ) {
            types.put(node, Type.UNKNOWN);
            return;
        }
        else if( isEqual(trueType, falseType) ) {
            resultType = trueType;
            nullable = isNullable(trueType) || isNullable(falseType);
        }
        else if( hasUnbound(falseType) && isAssignableFrom(trueType, falseType) ) {
            resultType = trueType;
            nullable = isNullable(trueType);
        }
        else if( hasUnbound(trueType) && isAssignableFrom(falseType, trueType) ) {
            resultType = falseType;
            nullable = isNullable(falseType);
        }
        else {
            error(ErrorCode.E0338, String.format("Conditional expression has inconsistent types -- true branch has type %s but false branch has type %s", getName(trueType), getName(falseType)), spanOf(node));
            types.put(node, Type.UNKNOWN);
            return;
        }

        if( resultType == null ) {
            types.put(node, Type.UNKNOWN);
            return;
        }
        types.put(node, nullable ? rawNullable(resultType) : resultType);
    }

    /**
     * The class of a type as a nullable type, without type arguments or
     * record fields, as the former checker made it.
     */
    private Type rawNullable(Type type) {
        // TODO(java21): pattern switch
        if( type instanceof Type.ClassType ct ) {
            if( ct.decl().kind() == TypeDecl.Kind.RECORD )
                return new Type.RecordType(Map.of(), true);
            if( ct.decl().kind() == TypeDecl.Kind.OPAQUE )
                return ct;
            return new Type.ClassType(ct.decl(), List.of(), true);
        }
        if( type instanceof Type.RecordType )
            return new Type.RecordType(Map.of(), true);
        if( type instanceof Type.TupleType )
            return new Type.TupleType(List.of(), true);
        if( type instanceof Type.FunctionType )
            return Type.FunctionType.closure(Type.UNKNOWN);
        if( type == Type.VOID )
            return type;
        return nullableObject;
    }

    private void visitCast(Expr.Cast node) {
        visitExpr(node.expr());
        var sourceType = typeOf(node.expr());
        var targetType = typeRef(module, node.type());
        if( isObject(sourceType) || isAssignableFrom(targetType, sourceType) )
            return;
        if( checkRecordCast(targetType, sourceType, node) )
            return;
        if( resolveOpResultType(sourceType, opsType(targetType), "ofType") == null )
            error(ErrorCode.E0343, String.format("Value of type %s cannot be cast to %s", getName(sourceType), getName(targetType)), spanOf(node));
    }

    private boolean checkRecordCast(Type targetType, Type sourceType, Expr node) {
        if( !(targetType instanceof Type.ClassType ct && ct.decl().kind() == TypeDecl.Kind.RECORD) )
            return false;
        if( !isRecord(sourceType) )
            return false;
        var sourceFields = fields(sourceType);
        for( var entry : fields(targetType).entrySet() ) {
            var name = entry.getKey();
            var type = entry.getValue();
            if( isNullable(type) )
                continue;
            var field = sourceFields.get(name);
            if( field == null ) {
                error(ErrorCode.E0344, String.format("Record mismatch -- source record is missing field `%s` required by %s", name, getName(targetType)), spanOf(node));
                continue;
            }
            if( !isAssignableFrom(type, field) )
                error(ErrorCode.E0345, String.format("Record mismatch -- field `%s` of %s expects a %s but received a %s", name, getName(targetType), getName(type), getName(field)), spanOf(node));
        }
        return true;
    }

    private void visitProperty(Expr.Property node) {
        if( isClass(node) || resolution.refs().get(node) instanceof Symbol.EnumConstant ) {
            typeOf(node);
            return;
        }
        visitExpr(node.receiver());

        var receiverType = typeOf(node.receiver());
        if( isDynamic(receiverType) )
            return;
        if( receiverType instanceof Type.RecordType rt && rt.fields().isEmpty() )
            return;

        if( node.access() == Expr.Access.SPREAD ) {
            checkSpreadProperty(node, receiverType);
            return;
        }

        var name = node.name().text();
        var target = resolveProperty(node.receiver(), receiverType, name);
        if( target != null ) {
            types.put(node, target.type());
            if( target.property() != null )
                properties.put(node, target.property());
            return;
        }

        if( isParams(receiverType) ) {
            if( hasParamsBlock )
                error(ErrorCode.E0346, "Unrecognized parameter `" + name + "`", spanOf(node));
        }
        else {
            error(ErrorCode.E0347, String.format("Unrecognized property `%s` for %s", name, className(node.receiver(), receiverType)), spanOf(node));
        }
    }

    /**
     * Check a spread-dot property access against an Iterable receiver,
     * e.g. `files('*.txt')*.name` has type Iterable<String>.
     */
    private void checkSpreadProperty(Expr.Property node, Type receiverType) {
        if( !isAssignableFrom(iterableDecl.asType(), receiverType) ) {
            error(ErrorCode.E0322, "Spread-dot is only supported for Iterable types", spanOf(node));
            return;
        }
        var elementType = elementType(receiverType);
        if( elementType instanceof Type.RecordType rt && rt.fields().isEmpty() )
            return;
        var name = node.name().text();
        var target = resolveProperty(null, elementType, name);
        if( target != null ) {
            types.put(node, makeType(receiverType, target.type()));
            if( target.property() != null )
                properties.put(node, target.property());
        }
        else {
            error(ErrorCode.E0348, String.format("Unrecognized property `%s` for element type %s", name, getName(elementType)), spanOf(node));
        }
    }

    private String className(Expr receiver, Type receiverType) {
        if( receiverType instanceof Type.ClassType ct && ct.decl().kind() == TypeDecl.Kind.NAMESPACE )
            return "namespace `" + text(receiver) + "`";
        return "type " + getName(receiverType);
    }

    private String text(Expr expr) {
        expr = unparen(expr);
        if( expr instanceof Expr.Ident i )
            return i.name();
        return source.text(expr.span());
    }

    // -- calls

    /**
     * A call as in the Groovy AST: an optional receiver (null for an
     * implicit {@code this}), a name, and the arguments, with the named
     * arguments as one map argument first and a trailing closure last. Each
     * argument is an {@link Expr} or {@link NamedArgs}.
     */
    private record CallView(Node node, Expr receiver, boolean spread, String name, Span nameSpan, List<Object> args) {}

    /** The named arguments of a call, as one map argument. */
    private record NamedArgs(Node owner, List<Expr.NamedArg> entries) {}

    private CallView callView(Expr.Call e) {
        var args = new ArrayList<Arg>(e.args());
        if( e.trailing() != null )
            args.add(e.trailing());
        return new CallView(e, e.receiver(), e.access() == Expr.Access.SPREAD, e.name().text(), e.name().span(), groovyArgs(e, args));
    }

    private CallView invokeView(Expr.Invoke e) {
        // e.g. "m"()
        if( e.target() instanceof Expr.StrLit s )
            return new CallView(e, null, false, s.value(), s.span(), groovyArgs(e, e.args()));
        return new CallView(e, e.target(), false, "call", e.target().span(), groovyArgs(e, e.args()));
    }

    private CallView directiveCall(Directive d) {
        return new CallView(d, null, false, d.name().text(), d.name().span(), groovyArgs(d, d.args()));
    }

    private CallView asCallStmt(Stmt stmt) {
        while( stmt instanceof Stmt.Labeled l )
            stmt = l.stmt();
        if( !(stmt instanceof Stmt.ExprStmt es) )
            return null;
        var expr = unparen(es.expr());
        if( expr instanceof Expr.Call c )
            return callView(c);
        if( expr instanceof Expr.Invoke i )
            return invokeView(i);
        return null;
    }

    private static List<Object> groovyArgs(Node owner, List<Arg> args) {
        var result = new ArrayList<Object>();
        var named = new ArrayList<Expr.NamedArg>();
        for( var arg : args ) {
            if( arg instanceof Expr.NamedArg na )
                named.add(na);
            else
                result.add(arg);
        }
        if( !named.isEmpty() )
            result.add(0, new NamedArgs(owner, named));
        return result;
    }

    private void visitArg(Object arg) {
        if( arg instanceof NamedArgs na ) {
            for( var entry : na.entries() )
                visitExpr(entry.value());
            var valueType = commonType(na.entries().stream().map(e -> typeOf(e.value())).toList());
            namedArgsTypes.put(na.owner(), makeType(mapDecl.asType(), stringType, valueType));
        }
        else {
            visitExpr((Expr) arg);
        }
    }

    private Type argType(Object arg) {
        if( arg instanceof NamedArgs na ) {
            var result = namedArgsTypes.get(na.owner());
            return result != null ? result : mapDecl.asType();
        }
        return typeOf((Expr) arg);
    }

    /**
     * The span of an argument. The named arguments had no position in the
     * Groovy AST; they span from the first to the last.
     */
    private Span argSpan(Object arg) {
        if( arg instanceof NamedArgs na ) {
            var entries = na.entries();
            return new Span(entries.get(0).span().start(), entries.get(entries.size() - 1).span().end());
        }
        return spanOf((Expr) arg);
    }

    private static boolean isClosure(Object arg) {
        return arg instanceof Expr.Closure;
    }

    private static boolean isNullArg(Object arg) {
        return arg instanceof Expr e && isNullConstant(e);
    }

    private void visitCall(CallView call) {
        // resolve argument types (except for closures)
        var arguments = call.args();
        var hasClosureArgs = false;
        for( var argument : arguments ) {
            if( isClosure(argument) ) {
                hasClosureArgs = true;
                continue;
            }
            visitArg(argument);
        }

        // resolve receiver type
        var receiver = call.receiver();
        if( receiver != null ) {
            visitExpr(receiver);
            if( call.spread() ) {
                checkSpreadMethodCall(call);
                return;
            }
            if( isDynamic(typeOf(receiver)) || typeOf(receiver) instanceof Type.FunctionType )
                return;
        }

        // resolve params and outputs for pipeline calls
        if( checkPipelineCall(call) )
            return;

        // resolve dataflow inputs and outputs for process calls
        if( checkProcessCall(call) )
            return;

        // resolve record return type for record() calls
        if( checkRecordCall(call) )
            return;

        // resolve tuple return type for tuple() calls
        if( checkTupleCall(call) )
            return;

        // resolve method target
        var receiverType = receiver != null ? typeOf(receiver) : null;
        var candidates = candidates(call);
        var target = resolveMethodCall(candidates, receiverType, arguments);
        if( target != null ) {
            if( !arguments.isEmpty() && arguments.get(0) instanceof NamedArgs na && !target.params().isEmpty() )
                checkNamedParams(target.params().get(0), na);

            if( hasClosureArgs )
                visitClosureArguments(receiverType, arguments, target);

            var conflicts = new ArrayList<Conflict>();
            var dummy = resolveGenericReturnType(receiverType, target, arguments, conflicts);
            checkGenericsConflicts(conflicts);
            targets.put(call.node(), dummy.method());
            types.put(call.node(), dummy.returnType());
            if( target.symbol() instanceof Symbol.TopLevel tl && tl.isFunction() )
                callees.put(call.node(), tl);

            checkOperatorCall(call, dummy);
            checkWorkflowCall(call, target);
        }
        else if( candidates.size() == 1 ) {
            var fn = candidates.get(0);
            // plugin functions have no known signature
            if( fn.synthetic() )
                return;
            var params = Inference.paramsForArguments(fn.params(), arguments.size());
            if( params.size() != arguments.size() ) {
                var maxCount = fn.params().size();
                var minCount = Inference.requiredCount(fn.params());
                var expected = minCount < maxCount ? minCount + " to " + maxCount : String.valueOf(maxCount);
                error(ErrorCode.E0319, String.format("%s `%s` expects %s argument(s) but received %d", fn.kind(), call.name(), expected, arguments.size()), call.nameSpan());
            }
            else {
                checkArguments(params, arguments);
                if( !arguments.isEmpty() && arguments.get(0) instanceof NamedArgs na )
                    checkNamedParams(fn.params().get(0), na);
            }

            if( !fn.isDataflow() )
                targets.put(call.node(), fn.method());
        }
        else if( candidates.size() > 1 ) {
            error(ErrorCode.E0320, String.format("Function `%s` (with multiple signatures) was called with incorrect number of arguments and/or incorrect argument types", call.name()), call.nameSpan());
        }
        else if( receiver != null ) {
            error(ErrorCode.E0321, String.format("Unrecognized method `%s` for %s", call.name(), className(receiver, receiverType)), call.nameSpan());
        }
    }

    /**
     * Check a spread-dot method call against an Iterable receiver by
     * resolving the method against the receiver's element type, e.g.
     * `files('*.txt')*.size()` has type Iterable<Integer>.
     */
    private void checkSpreadMethodCall(CallView call) {
        var receiverType = typeOf(call.receiver());
        if( !isAssignableFrom(iterableDecl.asType(), receiverType) ) {
            error(ErrorCode.E0322, "Spread-dot is only supported for Iterable types", spanOf(call.node()));
            return;
        }
        var elementType = elementType(receiverType);
        var arguments = call.args();
        var target = resolveMethodCall(receiverCandidates(null, elementType, call.name()), elementType, arguments);
        if( target != null ) {
            visitClosureArguments(elementType, arguments, target);

            var conflicts = new ArrayList<Conflict>();
            var dummy = resolveGenericReturnType(elementType, target, arguments, conflicts);
            checkGenericsConflicts(conflicts);
            targets.put(call.node(), dummy.method());
            types.put(call.node(), makeType(receiverType, dummy.returnType()));
        }
        else {
            error(ErrorCode.E0323, String.format("Unrecognized method `%s` for element type %s", call.name(), getName(elementType)), spanOf(call.node()));
        }
    }

    /**
     * A function, method, process, workflow or agent that a call can resolve
     * to, with the params and return type that the call is checked against.
     *
     * @param method the method, with the params of a process, workflow or agent
     * @param symbol the script declaration, or null for a method of the stdlib
     * @param kind "Function", "Process", "Workflow" or "Agent"
     * @param synthetic a function included from a plugin, whose signature is not known
     */
    record Fn(MethodDecl method, Symbol symbol, String kind, boolean synthetic) {
        List<ParamDecl> params() {
            return method.params();
        }
        Type returnType() {
            return method.returnType();
        }
        String name() {
            return method.name();
        }
        boolean isDataflow() {
            return !"Function".equals(kind);
        }
    }

    /**
     * The methods that a call can resolve to: the definitions that the name
     * of an implicit call resolves to, or the methods of the receiver type.
     */
    private List<Fn> candidates(CallView call) {
        if( call.receiver() == null ) {
            var symbol = resolution.refs().get(call.node());
            return symbolCandidates(symbol);
        }
        return receiverCandidates(call.receiver(), typeOf(call.receiver()), call.name());
    }

    private List<Fn> symbolCandidates(Symbol symbol) {
        // TODO(java21): pattern switch
        if( symbol instanceof Symbol.Builtin b )
            return b.methods().stream().map(m -> new Fn(m, null, "Function", false)).toList();
        if( symbol instanceof Symbol.TopLevel tl ) {
            if( tl.isFunction() && tl.module() == module ) {
                var result = new ArrayList<Fn>();
                for( var other : checker.resolver().exports(module).methods() ) {
                    if( other.isFunction() && other.name().equals(tl.name()) )
                        result.add(checker.checkerOf(other.module()).fnOf(other));
                }
                return result;
            }
            return List.of(checker.checkerOf(tl.module()).fnOf(tl));
        }
        if( symbol instanceof Symbol.PipelinePart pp && pp.isWorkflow() )
            return List.of(new Fn(new MethodDecl(checker.scriptDecl(pp.module()), pp.name(), List.of(), List.of(), Type.UNKNOWN, null, false, false, false), pp, "Workflow", false));
        if( symbol instanceof Symbol.Unknown u )
            return List.of(new Fn(new MethodDecl(checker.scriptDecl(module), u.name(), List.of(), List.of(), Type.UNKNOWN, null, false, false, false), u, "Function", true));
        return List.of();
    }

    private List<Fn> receiverCandidates(Expr receiver, Type receiverType, String name) {
        // static methods are declared on the class itself, not its standard type
        var classDecl = receiver != null ? classDecl(receiver) : null;
        var decl = classDecl != null ? classDecl : memberDecl(receiverType);
        if( decl == null || decl.javaClass() == Object.class )
            return List.of();
        var methods = new ArrayList<>(decl.findMethods(name));
        // a constant (e.g. `extension`) can be called as its method (`getExtension()`)
        for( var d : decl.hierarchy() ) {
            for( var p : d.properties() ) {
                if( p.getter() != null && p.getter().name().equals(name) )
                    methods.add(p.getter());
            }
        }
        // a class named by a script was read from its class file
        if( classDecl != null && classDecl.kind() == TypeDecl.Kind.CLASS )
            methods = new ArrayList<>(stdlib.inDeclarationOrder(methods));
        return methods.stream().map(m -> new Fn(m, null, "Function", false)).toList();
    }

    /** The declaration that gives the methods of an instance of a type. */
    private TypeDecl memberDecl(Type type) {
        if( type instanceof Type.ClassType ct ) {
            if( ct.decl().kind() == TypeDecl.Kind.RECORD )
                return stdlib.decl(nextflow.script.types.Record.class);
            return ct.decl();
        }
        return stdlib.declOf(type);
    }

    private Fn resolveMethodCall(List<Fn> candidates, Type receiverType, List<Object> arguments) {
        var placeholders = Inference.placeholders(receiverType);
        for( var fn : candidates ) {
            if( isCompatibleMethod(fn, arguments, placeholders, false) )
                return fn;
        }
        for( var fn : candidates ) {
            if( isCompatibleMethod(fn, arguments, placeholders, true) )
                return fn;
        }
        return null;
    }

    /**
     * Determine whether a method is compatible with the given call arguments.
     *
     * When assigning a closure to a parameter with a functional type, and the
     * functional type accepts one parameter, the closure can instead accept
     * multiple parameters if the target parameter type is a tuple with the same
     * number of components. Destructuring is only considered when no overload
     * matches the closure arity exactly.
     */
    private boolean isCompatibleMethod(Fn fn, List<Object> arguments, Map<String,Type> placeholders, boolean allowDestructure) {
        var params = Inference.paramsForArguments(Inference.expandVarargs(fn.params(), arguments.size()), arguments.size());
        if( params.size() != arguments.size() )
            return false;
        for( int i = 0; i < params.size(); i++ ) {
            var paramType = Inference.apply(placeholders, params.get(i).type());
            var source = arguments.get(i);

            if( source instanceof Expr.Closure ce && isFunctional(paramType) ) {
                var samParams = ((Type.FunctionType) paramType).params();
                var closureParams = ce.params();
                if( samParams.size() == 1 && closureParams.size() > 1 ) {
                    if( !allowDestructure || !isTupleDestructure(samParams.get(0), closureParams) )
                        return false;
                }
                else if( samParams.size() != closureParams.size() ) {
                    return false;
                }
                else {
                    for( int j = 0; j < closureParams.size(); j++ ) {
                        if( !isAssignableFrom(declaredType(module, closureParams.get(j)), samParams.get(j)) )
                            return false;
                    }
                }
            }
            else if( !isAssignableFrom(paramType, argType(source)) ) {
                return false;
            }
        }
        return true;
    }

    private boolean isTupleDestructure(Type samParamType, List<Param> closureParams) {
        if( isDynamic(samParamType) )
            return true;
        if( !(samParamType instanceof Type.TupleType tt) )
            return false;
        var components = tt.components();
        if( components.isEmpty() )
            return true;
        if( components.size() != closureParams.size() )
            return false;
        for( int i = 0; i < closureParams.size(); i++ ) {
            if( !isAssignableFrom(declaredType(module, closureParams.get(i)), components.get(i)) )
                return false;
        }
        return true;
    }

    /**
     * Visit closure arguments after the target method is resolved, so that
     * closure parameters can be inferred from the corresponding method
     * parameter, e.g. in `[1, 2, 3].collect { v -> v * 2 }` the type of `v`
     * is Integer.
     */
    private void visitClosureArguments(Type receiverType, List<Object> arguments, Fn method) {
        var params = method.params();
        for( int i = 0; i < arguments.size(); i++ ) {
            if( !(arguments.get(i) instanceof Expr.Closure closure) )
                continue;
            if( i < params.size() ) {
                var placeholders = resolveGenericsConnections(receiverType, method, arguments);
                resolveClosureParameterTypes(closure, params.get(i), placeholders);
            }
            visitClosure(closure);
        }
    }

    /**
     * Bind the type parameters of the receiver and of a method from the
     * call arguments (other than closures, except for their typed params).
     */
    private Map<String,Type> resolveGenericsConnections(Type receiverType, Fn method, List<Object> arguments) {
        var placeholders = Inference.placeholders(receiverType);

        // a wildcard type argument stands for an unknown type -- `Channel<?>` should
        // disable downstream checking the same way a raw `Channel` does
        placeholders.replaceAll((name, type) -> type == Type.OBJECT ? Type.UNKNOWN : type);

        var typeParams = method.method().typeParams();
        if( typeParams.isEmpty() )
            return placeholders;

        var methodTypeParams = new ArrayList<String>();
        for( var tp : typeParams ) {
            var applied = Inference.apply(placeholders, tp);
            if( applied instanceof Type.TypeVar tv )
                methodTypeParams.add(tv.name());
        }
        var params = Inference.expandVarargs(method.params(), arguments.size());

        for( int i = 0; i < arguments.size() && i < params.size(); i++ ) {
            var paramType = params.get(i).type();
            if( !hasUnbound(paramType) )
                continue;
            var argument = arguments.get(i);
            if( isNullArg(argument) )
                continue;

            var connections = new HashMap<String,Type>();

            // extract generics connections from closure parameter types (if specified)
            if( argument instanceof Expr.Closure ce && isFunctional(paramType) ) {
                var samParams = ((Type.FunctionType) paramType).params();
                var closureParams = ce.params();
                for( int j = 0; j < closureParams.size() && j < samParams.size(); j++ ) {
                    var declared = declaredType(module, closureParams.get(j));
                    if( !isDynamic(declared) )
                        Inference.extractConnections(connections, declared, samParams.get(j));
                }
            }
            // extract generics connections from argument types
            else {
                Inference.extractConnections(connections, argType(argument), paramType);
            }

            // apply connections to placeholders mapping
            connections.forEach((name, type) -> {
                if( methodTypeParams.contains(name) )
                    placeholders.putIfAbsent(name, type);
            });
        }

        return placeholders;
    }

    /**
     * Resolve the parameter types of a closure argument from the method
     * parameter, and the expected return type of the closure.
     */
    private void resolveClosureParameterTypes(Expr.Closure closure, ParamDecl target, Map<String,Type> placeholders) {
        if( !isFunctional(target.type()) )
            return;

        var targetType = (Type.FunctionType) Inference.apply(placeholders, target.type());
        var samParams = targetType.params();
        var closureParams = closure.params();

        if( samParams.size() == 1 && closureParams.size() > 1 ) {
            var components = Assignability.args(samParams.get(0));
            for( int i = 0; components != null && i < closureParams.size() && i < components.size(); i++ )
                applyTargetType(closureParams.get(i), components.get(i));
        }
        else {
            for( int i = 0; i < closureParams.size() && i < samParams.size(); i++ )
                applyTargetType(closureParams.get(i), samParams.get(i));
        }

        returnTypes.put(closure, targetType.result());
    }

    /** Record the inferred type of an untyped closure param. */
    private void applyTargetType(Param param, Type type) {
        if( !isDynamic(declaredType(module, param)) )
            return;
        types.put(param, type);
        if( resolution.decls().get(param) instanceof Symbol.Local local )
            localTypes.put(local, type);
    }

    /** A method with its type parameters bound by a call. */
    private record Instance(MethodDecl method, Type returnType) {}

    /**
     * An argument that inferred a different type for a type parameter than
     * an earlier argument, e.g. `channel.of(1, 'a')`.
     */
    private record Conflict(Object argument, Type expectedType, Type actualType) {}

    /**
     * Resolve a parameterized method based on the call arguments, e.g.
     * `channel.of(E...) -> Channel<E>` called with (1, 2, 3) returns
     * Channel<Integer>.
     */
    private Instance resolveGenericReturnType(Type receiverType, Fn fn, List<Object> arguments, List<Conflict> conflicts) {
        var method = fn.method();
        var returnType = method.returnType();
        if( !hasUnbound(returnType) && method.params().stream().noneMatch(p -> hasUnbound(p.type())) )
            return new Instance(method, returnType);

        var context = Inference.placeholders(receiverType);

        // the method type params, with the type arguments of the receiver for
        // those named like a type param of the receiver
        var resolved = new HashMap<String,Type>();
        for( var tp : method.typeParams() ) {
            var applied = Inference.apply(context, tp);
            if( applied instanceof Type.TypeVar tv )
                resolved.put(tv.name(), tv);
        }

        var params = new ArrayList<ParamDecl>();
        for( var p : method.params() ) {
            var type = isFunctional(p.type()) ? p.type() : Inference.apply(context, p.type());
            params.add(new ParamDecl(p.name(), type, p.vararg(), p.optional(), p.namedParams()));
        }

        // also bind the type parameters of an empty receiver (e.g. `channel.empty().mix(ch)`)
        var expanded = Inference.expandVarargs(params, arguments.size());
        var connections = extractConnectionsFromArguments(expanded, arguments, conflicts);
        Inference.applyConnections(connections, context);
        Inference.applyConnections(connections, resolved);

        // resolve the functional-interface parameters, which were left unresolved
        // above so that method type params could be inferred from the closure arguments
        for( int i = 0; i < params.size(); i++ ) {
            var p = params.get(i);
            if( !isFunctional(p.type()) )
                continue;
            var type = Inference.apply(resolved, Inference.apply(context, p.type()));
            params.set(i, new ParamDecl(p.name(), type, p.vararg(), p.optional(), p.namedParams()));
        }

        returnType = Inference.apply(context, Inference.apply(resolved, returnType));

        var owner = receiverType instanceof Type.ClassType ct ? ct.decl() : method.owner();
        var dummy = new MethodDecl(owner, method.name(), List.of(), params, returnType, method.description(), method.operator(), method.deprecated(), method.isStatic());
        return new Instance(dummy, returnType);
    }

    /**
     * Bind method type params from the call arguments. The first argument
     * to bind a type param wins; a later argument that binds it to a
     * different type is a conflict.
     */
    private Map<String,Type> extractConnectionsFromArguments(List<ParamDecl> params, List<Object> arguments, List<Conflict> conflicts) {
        var result = new HashMap<String,Type>();

        for( int i = 0; i < arguments.size() && i < params.size(); i++ ) {
            var paramType = params.get(i).type();
            if( !hasUnbound(paramType) )
                continue;
            var argument = arguments.get(i);
            if( isNullArg(argument) )
                continue;

            var connections = new HashMap<String,Type>();
            var isClosureArg = argument instanceof Expr.Closure && isFunctional(paramType);

            if( isClosureArg ) {
                var samReturnType = ((Type.FunctionType) paramType).result();
                var closureReturnType = returnTypes.get((Expr.Closure) argument);
                Inference.extractConnections(connections, closureReturnType, samReturnType);
            }
            else {
                Inference.extractConnections(connections, argType(argument), paramType);
            }

            connections.forEach((name, type) -> {
                var existing = result.putIfAbsent(name, type);
                // a closure infers a type parameter from its return type, which is
                // checked against the expected return type separately
                if( existing != null && !isClosureArg && isConflict(existing, type) )
                    conflicts.add(new Conflict(argument, existing, type));
            });
        }

        return result;
    }

    private static boolean isConflict(Type a, Type b) {
        // a dynamic type is not a witness for anything
        if( isObject(a) || isObject(b) )
            return false;
        return !isEqual(a, b);
    }

    private void checkGenericsConflicts(List<Conflict> conflicts) {
        for( var conflict : conflicts )
            addArgumentTypeError(conflict.argument(), conflict.actualType(), conflict.expectedType());
    }

    private void addArgumentTypeError(Object argument, Type argType, Type paramType) {
        error(ErrorCode.E0325, "Argument with type " + getName(argType) + " is not compatible with parameter of type " + getName(paramType), argSpan(argument));
    }

    /**
     * Check the arguments of an invalid method call and report appropriate
     * errors for each invalid argument.
     */
    private void checkArguments(List<ParamDecl> params, List<Object> arguments) {
        for( int i = 0; i < params.size(); i++ ) {
            var param = params.get(i);
            var paramType = param.type();
            var argument = arguments.get(i);
            var argType = argType(argument);
            // a vararg param is an array, which only an untyped value can be assigned to
            if( param.vararg() ? isDynamic(argType) : isAssignableFrom(paramType, argType) )
                continue;
            if( argument instanceof Expr.Closure ce && isFunctional(paramType) ) {
                var paramTypes = ce.params().stream().map(p -> declaredType(module, p)).toList();
                error(ErrorCode.E0324, "Closure with signature " + getName(paramTypes, Type.UNKNOWN) + " is not compatible with expected signature: " + getName(paramType), spanOf(ce));
            }
            else {
                addArgumentTypeError(argument, argType, paramType);
            }
        }
    }

    /**
     * Check named arguments against the named parameters of a method, if
     * they are declared with @NamedParams.
     */
    private void checkNamedParams(ParamDecl param, NamedArgs args) {
        if( !(param.type() instanceof Type.ClassType ct && ct.decl() == mapDecl) )
            return;
        if( param.namedParams().isEmpty() )
            return;
        var byName = new HashMap<String,ParamDecl.NamedParam>();
        for( var np : param.namedParams() )
            byName.putIfAbsent(np.name(), np);

        for( var entry : args.entries() ) {
            var name = entry.name().text();
            var value = entry.value();
            var namedParam = byName.get(name);
            if( namedParam == null ) {
                error(ErrorCode.E0326, "Named param `" + name + "` is not defined", entry.span());
                continue;
            }
            var argType = typeOf(value);
            if( !isAssignableFrom(namedParam.type(), argType) )
                error(ErrorCode.E0327, "Named param `" + name + "` expects a " + getName(namedParam.type()) + " but received a " + getName(argType), spanOf(value));
            namedParams.put(entry, namedParam);
        }
    }

    /**
     * Resolve the return type of dataflow operators where applicable.
     */
    private void checkOperatorCall(CallView call, Instance instance) {
        if( call.receiver() == null )
            return;
        var receiverType = typeOf(call.receiver());
        if( !isDataflow(receiverType) )
            return;

        var method = instance.method();
        if( method.deprecated() )
            warning(ErrorCode.W0301, "Operator `" + method.name() + "` is discouraged from use with static typing", call.nameSpan());

        var lhsType = elementType(receiverType);
        var resultType = new DataflowOps(receiverType).apply(lhsType, method, call.args());
        if( isDynamic(resultType) )
            return;
        types.put(call.node(), resultType);
    }

    /**
     * Resolve the return type of a workflow based on the declared outputs.
     */
    private void checkWorkflowCall(CallView call, Fn target) {
        if( target.symbol() instanceof Symbol.TopLevel tl && tl.isWorkflow() && "Workflow".equals(target.kind()) ) {
            var decl = (Decl.Workflow) tl.decl();
            types.put(call.node(), checker.checkerOf(tl.module()).outputType(outputs(decl.emit()), null));
        }
    }

    /**
     * Check a call to an included pipeline against its params block, and
     * resolve the return type from its output block.
     */
    private boolean checkPipelineCall(CallView call) {
        if( call.receiver() != null || !(resolution.refs().get(call.node()) instanceof Symbol.PipelinePart pp) || !pp.isWorkflow() )
            return false;
        var pipeline = pp.module();
        Decl.Params params = null;
        Decl.Output outputs = null;
        for( var decl : pipeline.root().decls() ) {
            if( decl instanceof Decl.Params d )
                params = d;
            else if( decl instanceof Decl.Output d )
                outputs = d;
        }
        types.put(call.node(), pipelineOutputType(pipeline, outputs));

        var name = call.name();
        var arguments = call.args();
        if( params == null ) {
            if( !arguments.isEmpty() )
                error(ErrorCode.E0328, "Pipeline `" + name + "` does not declare any params, so it should be called with no arguments", spanOf(call.node()));
            return true;
        }
        if( arguments.size() != 1 ) {
            error(ErrorCode.E0329, "Pipeline `" + name + "` should be called with a record", spanOf(call.node()));
            return true;
        }
        var argument = arguments.get(0);
        var argType = argType(argument);
        if( !isRecord(argType) ) {
            if( !isDynamic(argType) )
                error(ErrorCode.E0329, "Pipeline `" + name + "` should be called with a record, but received a " + getName(argType), argSpan(argument));
            return true;
        }
        var argFields = fields(argType);
        if( argFields.isEmpty() )
            return true;
        checkPipelineParams(call, argument, pipeline, params, argFields);
        return true;
    }

    private void checkPipelineParams(CallView call, Object argument, Module pipeline, Decl.Params params, Map<String,Type> argFields) {
        var byName = new LinkedHashMap<String,Param>();
        for( var p : params.params() )
            byName.putIfAbsent(p.name().text(), p);

        argFields.forEach((name, type) -> {
            var declaration = byName.get(name);
            if( declaration == null ) {
                error(ErrorCode.E0330, "Param `" + name + "` is not defined by pipeline `" + call.name() + "`", argSpan(argument));
                return;
            }
            var paramType = declaredType(pipeline, declaration);
            if( !isAssignableFrom(paramType, type) )
                error(ErrorCode.E0331, "Param `" + name + "` expects a " + getName(paramType) + " but received a " + getName(type), argSpan(argument));
        });

        var missing = params.params().stream()
            .filter(p -> !argFields.containsKey(p.name().text()))
            .filter(p -> {
                var type = declaredType(pipeline, p);
                return p.value() == null && !isNullable(type) && !Assignability.isPipelineParams(type);
            })
            .map(p -> p.name().text())
            .toList();
        if( !missing.isEmpty() )
            error(ErrorCode.E0332, "Pipeline `" + call.name() + "` requires the following params: " + String.join(", ", missing), spanOf(call.node()));
    }

    private Type pipelineOutputType(Module pipeline, Decl.Output outputs) {
        if( outputs == null )
            return Type.VOID;
        if( outputs.outputs().size() == 1 )
            return workflowEmitType(typeRef(pipeline, outputs.outputs().get(0).type()));
        var fields = new LinkedHashMap<String,Type>();
        for( var output : outputs.outputs() )
            fields.put(output.name().text(), workflowEmitType(typeRef(pipeline, output.type())));
        return new Type.RecordType(fields);
    }

    Type workflowEmitType(Type innerType) {
        if( isDynamic(innerType) )
            return innerType;
        if( isDataflow(innerType) )
            return innerType;
        return makeType(valueDecl.asType(), innerType);
    }

    /**
     * Check process calls against the declared process inputs, and resolve
     * the return type based on the declared process outputs.
     *
     * When calling a process, each argument can be either the same type as
     * the declared input, a channel of that type, or a dataflow value of that
     * type. When a process is called with a channel argument, the outputs are
     * channels, otherwise dataflow values.
     */
    private boolean checkProcessCall(CallView call) {
        if( call.receiver() != null || !(resolution.refs().get(call.node()) instanceof Symbol.TopLevel tl) )
            return false;
        List<Node> outputs;
        if( tl.decl() instanceof Decl.Process d && d.body() != null && checker.resolver().exports(tl.module()).isTyped(d) )
            outputs = outputs(d.output());
        else if( tl.decl() instanceof Decl.Agent d && d.prompt() != null && !(d.output() instanceof Section.OutputNamed s && s.outputs().size() > 1) )
            outputs = outputs(d.output());
        else
            return false;
        var fn = checker.checkerOf(tl.module()).fnOf(tl);
        var label = fn.kind();

        var params = fn.params();
        var arguments = call.args();
        if( params.size() != arguments.size() )
            return false;

        for( int i = 0; i < params.size(); i++ ) {
            var paramType = params.get(i).type();
            var argType = argType(arguments.get(i));
            var elementType = dataflowElementType(argType);
            if( !isAssignableFrom(paramType, elementType) )
                error(ErrorCode.E0333, "Argument with type " + getName(elementType) + " is not compatible with " + label.toLowerCase() + " input of type " + getName(paramType), argSpan(arguments.get(i)));
        }

        var numChannelArgs = arguments.stream().filter(arg -> isChannel(argType(arg))).count();
        var numDynamicArgs = arguments.stream().filter(arg -> !isNullArg(arg) && isDynamic(argType(arg))).count();
        if( numChannelArgs > 1 )
            error(ErrorCode.E0334, label + " `" + tl.name() + "` was called with multiple channel arguments which can lead to non-deterministic behavior -- make sure that at most one argument is a channel and that all other arguments are dataflow values", spanOf(call.node()));

        var dataflowType = numChannelArgs + numDynamicArgs > 0 ? channelDecl : valueDecl;
        types.put(call.node(), checker.checkerOf(tl.module()).outputType(outputs, dataflowType));
        return true;
    }

    /**
     * Resolve record() calls with a record type whose fields are the named
     * arguments, e.g. `record(id: '1', count: 42)` has type
     * Record { id: String ; count: Integer }.
     */
    private boolean checkRecordCall(CallView call) {
        if( call.receiver() != null || !"record".equals(call.name()) )
            return false;
        var target = singleBuiltin(call);
        if( target == null || !(target.returnType() instanceof Type.RecordType rt && rt.fields().isEmpty()) )
            return false;

        var fields = new LinkedHashMap<String,Type>();
        if( !call.args().isEmpty() && call.args().get(0) instanceof NamedArgs na ) {
            for( var entry : na.entries() )
                fields.put(entry.name().text(), typeOf(entry.value()));
        }
        types.put(call.node(), new Type.RecordType(fields));
        return true;
    }

    /**
     * Resolve tuple() calls with a tuple type of the argument types, e.g.
     * `tuple('hello', 42, true)` has type Tuple<String, Integer, Boolean>.
     */
    private boolean checkTupleCall(CallView call) {
        if( call.receiver() != null || !"tuple".equals(call.name()) )
            return false;
        var target = singleBuiltin(call);
        if( target == null || !(target.returnType() instanceof Type.TupleType tt && tt.components().isEmpty()) )
            return false;

        var argTypes = call.args().stream().map(this::argType).toList();
        var params = new ArrayList<ParamDecl>();
        for( int i = 0; i < argTypes.size(); i++ )
            params.add(new ParamDecl("arg" + i, argTypes.get(i)));
        var returnType = new Type.TupleType(argTypes);
        targets.put(call.node(), new MethodDecl(target.owner(), target.name(), List.of(), params, returnType, target.description(), false, target.deprecated(), false));
        types.put(call.node(), returnType);
        return true;
    }

    /** The single built-in method that an implicit call resolves to, or null. */
    private MethodDecl singleBuiltin(CallView call) {
        if( resolution.refs().get(call.node()) instanceof Symbol.Builtin b && b.methods().size() == 1 )
            return b.methods().get(0);
        return null;
    }

    // -- dataflow operators

    /**
     * The result types of the dataflow operators whose result depends on the
     * argument types: {@code combine}, {@code groupBy} and {@code join}.
     */
    private final class DataflowOps {

        private final Type receiverType;

        DataflowOps(Type receiverType) {
            this.receiverType = receiverType;
        }

        Type apply(Type lhsType, MethodDecl method, List<Object> arguments) {
            var name = method.name();
            if( "combine".equals(name) )
                return applyCombine(lhsType, arguments);
            if( "groupBy".equals(name) )
                return applyGroupBy(lhsType);
            if( "join".equals(name) )
                return applyJoin(lhsType, arguments);
            return Type.UNKNOWN;
        }

        /**
         * Given arguments of type `L` and `R`, `combine` produces a tuple of type
         * `(L, R)`, with tuples flattened into the resulting tuple.
         */
        private Type applyCombine(Type lhsType, List<Object> arguments) {
            if( arguments.size() == 1 && arguments.get(0) instanceof NamedArgs na )
                return applyCombineNamedArgs(lhsType, na);
            if( arguments.isEmpty() )
                return Type.UNKNOWN;
            var rhsType = dataflowOnlyElementType(argType(arguments.get(0)));
            var components = new ArrayList<Type>();
            if( !combineTupleOrValue(components, lhsType) || !combineTupleOrValue(components, rhsType) )
                return makeType(receiverType, new Type.TupleType(List.of()));
            return makeType(receiverType, new Type.TupleType(components));
        }

        private Type applyCombineNamedArgs(Type lhsType, NamedArgs na) {
            if( !isRecord(lhsType) )
                return Type.UNKNOWN;
            var fields = new LinkedHashMap<String,Type>();
            for( var entry : na.entries() ) {
                var value = entry.value();
                fields.put(entry.name().text(), dataflowValueType(typeOf(value), value));
            }
            return makeType(receiverType, recordSumType(lhsType, new Type.RecordType(fields)));
        }

        private Type dataflowValueType(Type type, Expr node) {
            if( isChannel(type) ) {
                error(ErrorCode.E0349, "Named argument of a `combine` operation cannot be a channel -- it must be a dataflow value or plain value", spanOf(node));
                return Type.UNKNOWN;
            }
            if( isValue(type) )
                return elementType(type);
            return type;
        }

        private static boolean combineTupleOrValue(List<Type> components, Type type) {
            if( type instanceof Type.TupleType tt ) {
                if( tt.components().isEmpty() )
                    return false;
                components.addAll(tt.components());
            }
            else {
                components.add(type);
            }
            return true;
        }

        /**
         * Given source tuples of type `(K, N, V)` or `(K, V)`, `groupBy`
         * produces a tuple of type `(K, Bag<V>)`.
         */
        private Type applyGroupBy(Type lhsType) {
            if( !(lhsType instanceof Type.TupleType tt) )
                return Type.UNKNOWN;
            var components = tt.components();
            if( components.size() != 2 && components.size() != 3 )
                return Type.UNKNOWN;
            var keyType = components.get(0);
            var valueType = components.get(components.size() - 1);
            return makeType(receiverType, new Type.TupleType(List.of(keyType, makeType(bagDecl.asType(), valueType))));
        }

        /**
         * Given two matching records R1 and R2, `join` produces R1 + R2.
         */
        private Type applyJoin(Type lhsType, List<Object> arguments) {
            if( !isRecord(lhsType) || arguments.isEmpty() )
                return Type.UNKNOWN;
            var argType = argType(arguments.get(arguments.size() - 1));
            var rhsType = dataflowOnlyElementType(argType);
            if( !isRecord(rhsType) )
                return Type.UNKNOWN;
            checkJoinFields(lhsType, rhsType, arguments);
            return makeType(channelDecl.asType(), recordSumType(lhsType, rhsType));
        }

        // Report an error if the `by` field is not present in both records,
        // and a soft error if any other field is present in both records.
        private void checkJoinFields(Type lhsType, Type rhsType, List<Object> arguments) {
            if( !(arguments.get(0) instanceof NamedArgs na) )
                return;
            var lhsFields = fields(lhsType);
            var rhsFields = fields(rhsType);
            for( var entry : na.entries() ) {
                if( !"by".equals(entry.name().text()) )
                    continue;
                var field = entry.value();
                if( !(unparen(field) instanceof Expr.StrLit s) )
                    continue;
                var name = s.value();
                var lhsMissing = !lhsFields.containsKey(name);
                var rhsMissing = !rhsFields.containsKey(name);
                if( lhsMissing )
                    error(ErrorCode.E0350, "Join field `" + name + "` is not present in left-hand side", spanOf(field));
                if( rhsMissing )
                    error(ErrorCode.E0350, "Join field `" + name + "` is not present in right-hand side", spanOf(field));
                if( lhsMissing || rhsMissing )
                    continue;
                var overwritten = rhsFields.keySet().stream()
                    .filter(fieldName -> !fieldName.equals(name) && lhsFields.containsKey(fieldName))
                    .toList();
                if( !overwritten.isEmpty() )
                    warning(ErrorCode.W0302, "Join fields " + overwritten + " are present in both records -- the left-hand values will be overwritten by the right-hand values", spanOf(field));
            }
        }

        private Type dataflowOnlyElementType(Type type) {
            return isDataflow(type) ? elementType(type) : Type.UNKNOWN;
        }
    }

    private static Type recordSumType(Type lhsType, Type rhsType) {
        var fields = new LinkedHashMap<String,Type>(fields(lhsType));
        fields.putAll(fields(rhsType));
        return new Type.RecordType(fields);
    }

    // -- types of expressions

    /**
     * The type of an expression: the type computed when it was visited, or
     * else computed now from its parts, as the former checker did lazily.
     * An unbound type parameter is the unknown type.
     */
    Type typeOf(Expr expr) {
        var cached = types.get(expr);
        if( cached != null )
            return unbound(cached);
        var result = unbound(resolveType(expr));
        types.put(expr, result);
        return result;
    }

    private static Type unbound(Type type) {
        return type instanceof Type.TypeVar ? Type.UNKNOWN : type;
    }

    /**
     * Visit an expression on its own, e.g. the value of a config setting,
     * to infer the types of its parts.
     */
    void visit(Expr expr) {
        visitExpr(expr);
    }

    /**
     * The type of the values that a visited closure returns, inferred without
     * an expected return type, or the unknown type.
     */
    Type inferReturnType(Expr.Closure closure) {
        var visitor = new ReturnChecker(Type.UNKNOWN, false);
        visitor.visit(closure.span(), closure.body());
        return visitor.inferredReturnType != null ? unbound(visitor.inferredReturnType) : Type.UNKNOWN;
    }

    /**
     * The type of a local variable or param: its inferred type, or else its
     * declared type.
     */
    Type typeOf(Symbol.Local local) {
        // not the type of the binder: the binder of `it` is its closure
        return unbound(variableType(local));
    }

    /**
     * The method that a call, directive or operator call resolves to, with
     * its type parameters bound by the call: the target found when the
     * module was checked, or else resolved now from the declared types of the
     * arguments. A call that does not resolve to a single method with
     * matching arguments resolves to the only candidate, if there is one, as
     * when it was checked. The calls of processes, workflows and agents
     * resolve to none.
     */
    MethodDecl methodTarget(Node node) {
        var cached = targets.get(node);
        if( cached != null )
            return cached;
        // TODO(java21): pattern switch
        CallView call = null;
        if( node instanceof Expr.Call e )
            call = callView(e);
        else if( node instanceof Expr.Invoke e )
            call = invokeView(e);
        else if( node instanceof Directive d )
            call = directiveCall(d);
        if( call == null )
            return null;

        var receiverType = call.receiver() != null ? typeOf(call.receiver()) : null;
        List<Fn> candidates;
        if( call.spread() ) {
            if( !isAssignableFrom(iterableDecl.asType(), receiverType) )
                return null;
            receiverType = elementType(receiverType);
            candidates = receiverCandidates(null, receiverType, call.name());
        }
        else {
            candidates = candidates(call);
        }
        var fn = resolveMethodCall(candidates, receiverType, call.args());
        MethodDecl result = null;
        if( fn != null && !fn.isDataflow() )
            result = resolveGenericReturnType(receiverType, fn, call.args(), new ArrayList<>()).method();
        else if( fn == null && candidates.size() == 1 && !candidates.get(0).synthetic() && !candidates.get(0).isDataflow() )
            result = candidates.get(0).method();
        if( result != null )
            targets.put(node, result);
        return result;
    }

    /**
     * The property that a property access resolves to: the target found when
     * the module was checked, or else resolved now from the type of the
     * receiver. A field of a record or of a {@code params} block has no
     * declaration.
     */
    PropertyDecl propertyTarget(Expr.Property node) {
        var cached = properties.get(node);
        if( cached != null )
            return cached;
        if( isClass(node) || resolution.refs().get(node) instanceof Symbol.EnumConstant )
            return null;
        var receiver = node.receiver();
        var receiverType = typeOf(receiver);
        if( node.access() == Expr.Access.SPREAD ) {
            if( !isAssignableFrom(iterableDecl.asType(), receiverType) )
                return null;
            receiver = null;
            receiverType = elementType(receiverType);
        }
        var target = resolveProperty(receiver, receiverType, node.name().text());
        if( target == null || target.property() == null )
            return null;
        properties.put(node, target.property());
        return target.property();
    }

    /**
     * The named param that a named argument resolves to: the named param of
     * the first param of the method that its call resolves to.
     */
    ParamDecl.NamedParam namedParam(Expr.NamedArg node) {
        var cached = namedParams.get(node);
        if( cached != null )
            return cached;
        var owner = parents().get(node);
        var target = owner != null ? methodTarget(owner) : null;
        if( target == null || target.params().isEmpty() )
            return null;
        var name = node.name().text();
        for( var np : target.params().get(0).namedParams() ) {
            if( np.name().equals(name) ) {
                namedParams.put(node, np);
                return np;
            }
        }
        return null;
    }

    private NodeMap<Node> parents;

    private NodeMap<Node> parents() {
        if( parents == null )
            parents = Nodes.parents(root, nodeCount);
        return parents;
    }

    private Type resolveType(Expr expr) {
        // TODO(java21): pattern switch
        if( expr instanceof Expr.Paren e )
            return typeOf(e.expr());
        if( expr instanceof Expr.Ident e )
            return identType(e);
        if( expr instanceof Expr.Property e ) {
            if( isClass(e) ) {
                // a qualified class name
                var type = classType(resolution.refs().get(e));
                if( type instanceof Type.ClassType ct ) {
                    type = new Type.ClassType(ct.decl(), ct.args(), ct.nullable());
                    qualifiedTypes.put(type, true);
                }
                return type;
            }
            if( resolution.refs().get(e) instanceof Symbol.EnumConstant c )
                return c.owner().type().asType();
            var receiverType = typeOf(e.receiver());
            var target = resolveProperty(e.receiver(), receiverType, e.name().text());
            return target != null ? target.type() : Type.UNKNOWN;
        }
        if( expr instanceof Expr.Call e )
            return lazyCallType(callView(e));
        if( expr instanceof Expr.Invoke e )
            return lazyCallType(invokeView(e));
        if( expr instanceof Expr.Cast e )
            return typeRef(module, e.type());
        if( expr instanceof Expr.New e )
            return typeRef(module, e.type());
        return staticType(expr);
    }

    /** The type of a call that was not visited: the declared return type of its target. */
    private Type lazyCallType(CallView call) {
        var receiverType = call.receiver() != null ? typeOf(call.receiver()) : null;
        var target = resolveMethodCall(candidates(call), receiverType, call.args());
        return target != null ? target.returnType() : Type.UNKNOWN;
    }

    /** The type of an expression from its kind, as in the Groovy AST. */
    private Type staticType(Expr expr) {
        // TODO(java21): pattern switch
        if( expr instanceof Expr.IntLit || expr instanceof Expr.FloatLit || expr instanceof Expr.BoolLit || expr instanceof Expr.StrLit )
            return literalType(expr);
        if( expr instanceof Expr.InterpStr )
            return stringType;
        if( expr instanceof Expr.ListLit )
            return listDecl.asType();
        if( expr instanceof Expr.MapLit )
            return mapDecl.asType();
        if( expr instanceof Expr.Closure )
            return Type.FunctionType.closure(Type.UNKNOWN);
        if( expr instanceof Expr.Unary e && e.op() == Expr.UnaryOp.NOT )
            return booleanType;
        if( expr instanceof Expr.Binary e && (e.op() == Expr.BinaryOp.RANGE || e.op() == Expr.BinaryOp.RANGE_EXCLUSIVE) )
            return new Type.ClassType(listDecl);
        return Type.UNKNOWN;
    }

    private Type literalType(Expr expr) {
        // TODO(java21): pattern switch
        if( expr instanceof Expr.IntLit )
            return integerType;
        if( expr instanceof Expr.FloatLit )
            return floatType;
        if( expr instanceof Expr.BoolLit )
            return booleanType;
        if( expr instanceof Expr.StrLit )
            return stringType;
        return Type.UNKNOWN;
    }

    private Type identType(Expr.Ident node) {
        var symbol = resolution.refs().get(node);
        // TODO(java21): pattern switch
        if( symbol instanceof Symbol.Local local )
            return variableType(local);
        if( symbol instanceof Symbol.Builtin b ) {
            if( b.type() != null )
                return classType(b);
            if( b.property() != null ) {
                if( "params".equals(b.name()) && paramsType != null && isParams(b.property().type()) )
                    return paramsType;
                if( "params".equals(b.name()) && configParams != null ) {
                    var type = configParams.apply(node);
                    if( type != null )
                        return type;
                }
                return b.property().type();
            }
            return Type.UNKNOWN;
        }
        if( symbol instanceof Symbol.TopLevel tl && tl.isType() )
            return classType(tl);
        if( symbol instanceof Symbol.PipelinePart pp && !pp.isWorkflow() )
            return classType(pp);
        return Type.UNKNOWN;
    }

    /**
     * The type of a variable or param: its inferred type, or else its
     * declared type.
     */
    private Type variableType(Symbol.Local local) {
        var inferred = localTypes.get(local);
        if( inferred != null )
            return inferred;
        return declaredType(local);
    }

    private Type declaredType(Symbol.Local local) {
        if( local.kind() == Symbol.LocalKind.CATCH_PARAM ) {
            var result = catchTypes.get(local);
            return result != null ? result : Type.UNKNOWN;
        }
        if( local.binder() instanceof Param p )
            return declaredType(module, p);
        return Type.UNKNOWN;
    }

    /** True for a variable declared in a body (by a declaration or an assignment), as opposed to a param. */
    private static boolean isVariableDeclaration(Symbol.Local local) {
        return local.kind() == Symbol.LocalKind.VARIABLE;
    }

    /**
     * The declared type of a param, variable or output of a module, or the
     * unknown type if it has none (a Groovy-style type is no type).
     */
    Type declaredType(Module m, Param p) {
        if( p.type() == null || p.legacyType() )
            return Type.UNKNOWN;
        return typeRef(m, p.type());
    }

    private Type declaredReturnType(Module m, Decl.Function f) {
        if( f.returnType() == null || f.legacyReturnType() )
            return Type.UNKNOWN;
        return typeRef(m, f.returnType());
    }

    /** The resolved type of a type annotation of a module. */
    Type typeRef(Module m, TypeRef type) {
        if( m != module )
            return qualify(type, checker.typeRef(m, type));
        var result = type != null ? resolution.typeRefs().get(type) : null;
        return qualify(type, result != null ? result : Type.UNKNOWN);
    }

    /**
     * A type named by its qualified name (e.g. {@code java.util.Date}) is
     * shown qualified in messages, as before.
     */
    private Type qualify(TypeRef ref, Type type) {
        if( !(ref instanceof TypeRef.Named named) || !(type instanceof Type.ClassType ct) )
            return type;
        var args = ct.args();
        if( args.size() == named.args().size() ) {
            var result = new ArrayList<Type>(args.size());
            for( int i = 0; i < args.size(); i++ )
                result.add(qualify(named.args().get(i), args.get(i)));
            args = result;
        }
        if( !named.name().text().contains(".") )
            return args == ct.args() ? ct : new Type.ClassType(ct.decl(), args, ct.nullable());
        var result = new Type.ClassType(ct.decl(), args, ct.nullable());
        qualifiedTypes.put(result, true);
        return result;
    }

    /** The display name of a type, with a qualified name if it was written so. */
    private String getName(Type type) {
        if( type instanceof Type.ClassType ct && qualifiedTypes.containsKey(type) ) {
            var name = ct.decl().qualifiedName();
            if( !ct.args().isEmpty() )
                name += ct.args().stream().map(this::getName).collect(java.util.stream.Collectors.joining(", ", "<", ">"));
            return ct.nullable() ? name + "?" : name;
        }
        if( type instanceof Type.ClassType ct && !ct.args().isEmpty() && ct.args().stream().anyMatch(qualifiedTypes::containsKey) ) {
            var name = Assignability.getName(new Type.ClassType(ct.decl(), List.of(), false));
            name += ct.args().stream().map(this::getName).collect(java.util.stream.Collectors.joining(", ", "<", ">"));
            return ct.nullable() ? name + "?" : name;
        }
        return Assignability.getName(type);
    }

    private String getName(List<Type> params, Type result) {
        return Assignability.getName(params, result);
    }

    // -- signatures of script declarations

    /**
     * The signature of a function, process, workflow or agent of this
     * module, which calls are checked against: the params are the inputs of a
     * process or agent and the takes of a workflow, and the return type of a
     * function is its inferred return type if it has been checked.
     */
    Fn fnOf(Symbol.TopLevel symbol) {
        var owner = checker.scriptDecl(module);
        var decl = symbol.decl();
        var params = new ArrayList<ParamDecl>();
        // TODO(java21): pattern switch
        if( decl instanceof Decl.Function d ) {
            for( var p : d.params() )
                params.add(new ParamDecl(p.name().text(), declaredType(module, p), false, p.value() != null, List.of()));
            var inferred = returnTypes.get(d);
            var returnType = inferred != null ? inferred : declaredReturnType(module, d);
            return new Fn(new MethodDecl(owner, symbol.name(), List.of(), params, returnType, null, false, false, false), symbol, "Function", false);
        }
        if( decl instanceof Decl.Process d ) {
            Type returnType = Type.UNKNOWN;
            if( d.body() != null && checker.resolver().exports(module).isTyped(d) ) {
                if( d.input() instanceof Section.Input s )
                    inputParams(s.inputs(), params);
            }
            else if( d.body() != null ) {
                var n = d.input() instanceof Section.LegacyInput s ? s.inputs().size() : 0;
                for( int i = 0; i < n; i++ )
                    params.add(new ParamDecl("", Type.UNKNOWN));
                var emits = new LinkedHashMap<String,Type>();
                if( d.output() instanceof Section.OutputLegacy s ) {
                    for( var output : s.outputs() ) {
                        var emit = emitName(output);
                        if( emit != null )
                            emits.put(emit, Type.UNKNOWN);
                    }
                }
                returnType = new Type.RecordType(emits);
            }
            return new Fn(new MethodDecl(owner, symbol.name(), List.of(), params, returnType, null, false, false, false), symbol, "Process", false);
        }
        if( decl instanceof Decl.Agent d ) {
            if( d.prompt() != null && d.input() != null )
                inputParams(d.input().inputs(), params);
            return new Fn(new MethodDecl(owner, symbol.name(), List.of(), params, Type.OBJECT, null, false, false, false), symbol, "Agent", false);
        }
        if( decl instanceof Decl.Workflow d ) {
            if( d.take() != null ) {
                for( var p : d.take().params() )
                    params.add(new ParamDecl(p.name().text(), declaredType(module, p)));
            }
            return new Fn(new MethodDecl(owner, symbol.name(), List.of(), params, Type.UNKNOWN, null, false, false, false), symbol, "Workflow", false);
        }
        return new Fn(new MethodDecl(owner, symbol.name(), List.of(), params, Type.UNKNOWN, null, false, false, false), symbol, "Function", false);
    }

    private void inputParams(List<Section.InputDecl> inputs, List<ParamDecl> params) {
        for( var input : inputs ) {
            // a destructured input is a record with the given fields, or a tuple
            // with the given components
            if( input instanceof Section.Destructure d ) {
                Type type;
                if( d.kind() == Section.DestructureKind.RECORD ) {
                    var fields = new LinkedHashMap<String,Type>();
                    for( var f : d.fields() )
                        fields.put(f.name().text(), declaredType(module, f));
                    type = new Type.RecordType(fields);
                }
                else {
                    type = new Type.TupleType(d.fields().stream().map(f -> declaredType(module, f)).toList());
                }
                params.add(new ParamDecl("", type));
            }
            else {
                var p = (Param) input;
                params.add(new ParamDecl(p.name().text(), declaredType(module, p)));
            }
        }
    }

    /** The {@code emit} name of an untyped process output, or null. */
    private static String emitName(Directive output) {
        for( var arg : output.args() ) {
            if( arg instanceof Expr.NamedArg na && "emit".equals(na.name().text()) && na.value() instanceof Expr.Ident i )
                return i.name();
        }
        return null;
    }

    /**
     * The type of the outputs of a process (wrapped in the given dataflow
     * type) or workflow (null): the type of the single output, or a record of
     * the named outputs.
     */
    Type outputType(List<Node> outputs, TypeDecl dataflowType) {
        if( outputs.isEmpty() )
            return Type.VOID;
        if( outputs.size() == 1 )
            return emitType(dataflowType, outputTypeOf(outputs.get(0)));
        var fields = new LinkedHashMap<String,Type>();
        for( var output : outputs ) {
            var name = output instanceof Param p ? p.name().text() : unparen((Expr) output) instanceof Expr.Ident i ? i.name() : null;
            if( name != null )
                fields.put(name, emitType(dataflowType, outputTypeOf(output)));
        }
        return new Type.RecordType(fields);
    }

    private Type emitType(TypeDecl dataflowType, Type innerType) {
        if( dataflowType == null )
            return workflowEmitType(innerType);
        return makeType(dataflowType.asType(), innerType);
    }

    private Type outputTypeOf(Node output) {
        if( output instanceof Param p ) {
            if( isNamedOutputWithoutValue(p) )
                return p.type() != null ? declaredType(module, p) : typeOf(p.value());
            return targetType(p);
        }
        return typeOf((Expr) output);
    }

    // -- classes

    /** True for a name or qualified name that refers to a class. */
    private boolean isClass(Expr expr) {
        var symbol = resolution.refs().get(expr);
        if( symbol instanceof Symbol.Builtin b )
            return b.type() != null;
        if( symbol instanceof Symbol.TopLevel tl )
            return tl.isType();
        if( symbol instanceof Symbol.PipelinePart pp )
            return !pp.isWorkflow();
        return false;
    }

    private TypeDecl classDecl(Expr receiver) {
        receiver = unparen(receiver);
        if( !isClass(receiver) )
            return null;
        var symbol = resolution.refs().get(receiver);
        if( symbol instanceof Symbol.Builtin b )
            return b.type();
        if( symbol instanceof Symbol.TopLevel tl )
            return tl.type();
        if( symbol instanceof Symbol.PipelinePart pp )
            return pp.type();
        return null;
    }

    /** The type of a class used as a value, e.g. the receiver of a static call. */
    private Type classType(Symbol symbol) {
        TypeDecl decl = null;
        if( symbol instanceof Symbol.Builtin b )
            decl = b.type();
        else if( symbol instanceof Symbol.TopLevel tl )
            decl = tl.type();
        else if( symbol instanceof Symbol.PipelinePart pp )
            decl = pp.type();
        if( decl == null || decl.kind() == TypeDecl.Kind.OPAQUE )
            return Type.UNKNOWN;
        return stdlib.typeOf(decl, List.of());
    }

    // -- properties

    private record PropertyTarget(Type type, PropertyDecl property) {}

    /**
     * Find the type of a property of a receiver: a field (of a record,
     * enum, params or Java class), an own {@code @Constant} of the receiver
     * type, or the value type of a {@code Map<String,V>}.
     */
    private PropertyTarget resolveProperty(Expr receiver, Type receiverType, String name) {
        var classDecl = receiver != null ? classDecl(receiver) : null;
        if( classDecl != null ) {
            if( classDecl.javaClass() != null )
                classDecl = stdlib.decl(Stdlib.normalize(classDecl.javaClass()));
            var pn = findField(classDecl, name);
            return pn != null ? new PropertyTarget(pn.type(), pn) : null;
        }
        if( isRecord(receiverType) || isParams(receiverType) ) {
            var type = fields(receiverType).get(name);
            return type != null ? new PropertyTarget(type, null) : null;
        }
        var decl = receiverType instanceof Type.ClassType ct ? ct.decl() : stdlib.declOf(receiverType);
        if( decl != null ) {
            var pn = findField(decl, name);
            if( pn != null )
                return new PropertyTarget(Inference.apply(Inference.placeholders(receiverType), pn.type()), pn);
        }
        return resolveMapProperty(receiverType, name);
    }

    /** A property declared by a declaration, or a field of a Java class or its superclasses. */
    private static PropertyDecl findField(TypeDecl decl, String name) {
        var hierarchy = decl.kind() == TypeDecl.Kind.CLASS ? decl.hierarchy() : List.of(decl);
        for( var d : hierarchy ) {
            for( var pn : d.properties() ) {
                if( pn.name().equals(name) )
                    return pn;
            }
        }
        return null;
    }

    private PropertyTarget resolveMapProperty(Type type, String name) {
        if( !(type instanceof Type.ClassType ct) || !isAssignableFrom(mapDecl.asType(), type) )
            return null;
        var args = ct.args();
        if( args.size() != 2 || args.get(0) instanceof Type.TypeVar )
            return new PropertyTarget(Type.UNKNOWN, null);
        if( !isEqual(stringType, args.get(0)) )
            return null;
        return new PropertyTarget(args.get(1), null);
    }

    // -- operators

    /** The ops type of a type, with its type parameters bound by name. */
    private record Ops(TypeDecl decl, Map<String,Type> placeholders) {}

    private Ops opsType(Type type) {
        if( !(type instanceof Type.ClassType ct) || ct.decl().javaClass() == null )
            return null;
        var ops = ct.decl().ops();
        if( ops == null )
            return null;
        var placeholders = new HashMap<String,Type>();
        var receiver = Inference.placeholders(type);
        for( var tp : ops.typeParams() )
            placeholders.put(tp.name(), Inference.apply(receiver, tp));
        return new Ops(ops, placeholders);
    }

    private Type resolveOpResultType(Type lhsType, Type rhsType, Ops lhsOps, Ops rhsOps, String name) {
        var result = resolveOpResultType(lhsType, rhsType, lhsOps, name);
        if( result == null )
            result = resolveOpResultType(lhsType, rhsType, rhsOps, name);
        return result;
    }

    private Type resolveOpResultType(Type lhsType, Type rhsType, Ops ops, String name) {
        if( ops == null )
            return null;
        var placeholders = new HashMap<>(ops.placeholders());
        for( var mn : ops.decl().methods() ) {
            if( !mn.name().equals(name) || mn.params().size() != 2 )
                continue;
            if( !isAssignableFrom(Inference.apply(placeholders, mn.params().get(0).type()), lhsType) )
                continue;
            if( !isAssignableFrom(Inference.apply(placeholders, mn.params().get(1).type()), rhsType) )
                continue;
            bindOperands(placeholders, mn, lhsType, rhsType);
            return Inference.apply(placeholders, mn.returnType());
        }
        return null;
    }

    /**
     * Bind the type parameters of an empty operand from the other
     * operand (e.g. `[] + ['a']` has type List<String>).
     */
    private static void bindOperands(Map<String,Type> placeholders, MethodDecl mn, Type lhsType, Type rhsType) {
        var operandTypes = new Type[] { lhsType, rhsType };
        var connections = new HashMap<String,Type>();
        for( int i = 0; i < 2; i++ ) {
            if( !hasUnbound(operandTypes[i]) )
                Inference.extractConnections(connections, operandTypes[i], mn.params().get(i).type());
        }
        Inference.applyConnections(connections, placeholders);
    }

    /** The result of a unary op with a different source type, e.g. a cast from String to Duration. */
    private Type resolveOpResultType(Type sourceType, Ops ops, String name) {
        if( ops == null )
            return null;
        for( var mn : ops.decl().methods() ) {
            if( !mn.name().equals(name) || mn.params().size() != 1 )
                continue;
            if( isAssignableFrom(Inference.apply(ops.placeholders(), mn.params().get(0).type()), sourceType) )
                return Inference.apply(ops.placeholders(), mn.returnType());
        }
        return null;
    }

    /** The result of a unary op, e.g. `-x`. */
    private Type resolveOpResultType(Ops ops, String name) {
        if( ops == null )
            return null;
        for( var mn : ops.decl().methods() ) {
            if( mn.name().equals(name) && mn.params().isEmpty() )
                return Inference.apply(ops.placeholders(), mn.returnType());
        }
        return null;
    }

    // -- return statements

    /**
     * Infer the return type of a function or closure body from its implicit
     * and explicit return statements, and check them against the declared
     * return type: a port of {@code ReturnStatementVisitor}.
     *
     * <p>As before, the explicit returns of nested closures are counted as
     * returns of the body.
     */
    private final class ReturnChecker {

        private final Type returnType;
        private final boolean coerce;
        private Type inferredReturnType;
        private final List<Span> missingReturns = new ArrayList<>();

        ReturnChecker(Type returnType, boolean coerce) {
            this.returnType = returnType;
            this.coerce = coerce;
        }

        void visit(Span owner, Block body) {
            addReturnsIfNeeded(body, owner);
            if( returnsValue() ) {
                for( var span : missingReturns )
                    error(ErrorCode.E0351, "Missing return statement", span);
            }
        }

        /**
         * Visit the return statements, with trailing expression statements as
         * returns, and record any code path that ends without a value.
         */
        private void addReturnsIfNeeded(Block block, Span parent) {
            var stmts = block.stmts();
            if( stmts.isEmpty() ) {
                missingReturns.add(parent);
                return;
            }
            for( int i = 0; i < stmts.size() - 1; i++ )
                visitStmt(stmts.get(i));
            addReturnsIfNeeded(stmts.get(stmts.size() - 1), block.span());
        }

        private void addReturnsIfNeeded(Stmt stmt, Span parent) {
            while( stmt instanceof Stmt.Labeled l )
                stmt = l.stmt();
            // TODO(java21): pattern switch
            if( stmt instanceof Stmt.ExprStmt es ) {
                visitReturn(es.expr(), es.span());
                return;
            }
            if( stmt instanceof Stmt.If s ) {
                visitExpr(s.cond());
                addReturnsIfNeeded(s.then(), s.span());
                if( s.orElse() instanceof Stmt.If elseIf )
                    addReturnsIfNeeded(elseIf, s.span());
                else if( s.orElse() instanceof Block b )
                    addReturnsIfNeeded(b, s.span());
                else
                    missingReturns.add(s.span());
                return;
            }
            if( stmt instanceof Stmt.Try s ) {
                addReturnsIfNeeded(s.body(), s.span());
                for( var clause : s.catches() ) {
                    var n = Math.max(1, clause.types().size());
                    for( int i = 0; i < n; i++ )
                        addReturnsIfNeeded(clause.body(), clause.span());
                }
                return;
            }
            visitStmt(stmt);
            if( !(stmt instanceof Stmt.Return) && !(stmt instanceof Stmt.Throw) )
                missingReturns.add(stmt.span());
        }

        private void visitStmt(Stmt stmt) {
            // TODO(java21): pattern switch
            if( stmt instanceof Stmt.Return s ) {
                visitReturn(s.value(), s.span());
            }
            else if( stmt instanceof Stmt.ExprStmt s ) {
                visitExpr(s.expr());
            }
            else if( stmt instanceof Stmt.Assign s ) {
                visitExpr(s.target());
                visitExpr(s.value());
            }
            else if( stmt instanceof Stmt.VarDecl s ) {
                if( s.init() != null )
                    visitExpr(s.init());
            }
            else if( stmt instanceof Stmt.MultiAssign s ) {
                visitExpr(s.value());
            }
            else if( stmt instanceof Stmt.If s ) {
                visitExpr(s.cond());
                visitBlock(s.then());
                if( s.orElse() instanceof Stmt.If elseIf )
                    visitStmt(elseIf);
                else if( s.orElse() instanceof Block b )
                    visitBlock(b);
            }
            else if( stmt instanceof Stmt.Try s ) {
                visitBlock(s.body());
                for( var clause : s.catches() ) {
                    var n = Math.max(1, clause.types().size());
                    for( int i = 0; i < n; i++ )
                        visitBlock(clause.body());
                }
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

        private void visitBlock(Block block) {
            for( var stmt : block.stmts() )
                visitStmt(stmt);
        }

        /** Find the explicit returns of nested closures. */
        private void visitExpr(Expr expr) {
            nextflow.lang.ast.Nodes.walk(expr, node -> {
                if( node instanceof Expr.Closure c ) {
                    visitBlock(c.body());
                    return false;
                }
                return true;
            });
        }

        private boolean returnsValue() {
            if( !isDynamic(returnType) )
                return returnType != Type.VOID;
            return inferredReturnType != null && inferredReturnType != Type.VOID;
        }

        private void visitReturn(Expr value, Span span) {
            // a bare `return` yields no value, unlike `return null`
            var sourceType = value == null ? Type.VOID : typeOf(value);
            if( coerce ) {
                // a void expression has no value to coerce
                if( sourceType == Type.VOID )
                    error(ErrorCode.E0352, String.format("Return value with type void does not match the declared return type (%s)", getName(returnType)), span);
                return;
            }
            if( inferredReturnType != null && !isDynamic(returnType) ) {
                if( !isAssignableFrom(inferredReturnType, sourceType) )
                    error(ErrorCode.E0353, String.format("Return value with type %s does not match previous return type (%s)", getName(sourceType), getName(inferredReturnType)), span);
            }
            else if( isAssignableFrom(returnType, sourceType) ) {
                inferredReturnType = sourceType;
            }
            else {
                error(ErrorCode.E0352, String.format("Return value with type %s does not match the declared return type (%s)", getName(sourceType), getName(returnType)), span);
            }
        }
    }

    // -- helpers

    static List<Node> outputs(Section.Emit emit) {
        if( emit instanceof Section.EmitValue s )
            return List.of(s.value());
        if( emit instanceof Section.EmitNamed s )
            return List.copyOf(s.outputs());
        return List.of();
    }

    static List<Node> outputs(Section.Output output) {
        if( output instanceof Section.OutputValue s )
            return List.of(s.value());
        if( output instanceof Section.OutputNamed s )
            return List.copyOf(s.outputs());
        return List.of();
    }

    static boolean isNamedOutputWithoutValue(Param p) {
        return p.value() instanceof Expr.Ident i && i.span().equals(p.name().span());
    }

    private static Span outputTargetSpan(Param p) {
        return p.type() != null ? new Span(p.span().start(), p.type().span().end()) : p.name().span();
    }

    private Type dataflowElementType(Type type) {
        return isDataflow(type) ? elementType(type) : type;
    }

    private boolean isChannel(Type type) {
        return type instanceof Type.ClassType ct && ct.decl() == channelDecl;
    }

    private boolean isValue(Type type) {
        return type instanceof Type.ClassType ct && ct.decl() == valueDecl;
    }

    private boolean isDataflow(Type type) {
        return isChannel(type) || isValue(type);
    }

    private static boolean isNullConstant(Expr expr) {
        return unparen(expr) instanceof Expr.NullLit;
    }

    /** The value of an integer literal that Groovy reads as an {@code Integer}, or null. */
    private Integer intLiteral(Expr expr) {
        if( !(expr instanceof Expr.IntLit lit) )
            return null;
        var text = source.text(lit.span()).replace("_", "");
        var last = Character.toLowerCase(text.charAt(text.length() - 1));
        if( last == 'l' || last == 'g' )
            return null;
        if( last == 'i' )
            return (int) lit.value();
        return lit.value() >= Integer.MIN_VALUE && lit.value() <= Integer.MAX_VALUE ? (int) lit.value() : null;
    }

    private static Expr unparen(Expr expr) {
        while( expr instanceof Expr.Paren p )
            expr = p.expr();
        return expr;
    }

    private Span spanOf(Node node) {
        return spans.of(node);
    }

    private void error(ErrorCode code, String message, Span span) {
        diagnostics.add(Diagnostic.of(code, message, source, span, null));
    }

    private void warning(ErrorCode code, String message, Span span) {
        diagnostics.add(Diagnostic.of(code, message, source, span, null));
    }
}
