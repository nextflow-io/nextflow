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

import java.lang.reflect.Method;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.HashMap;
import java.util.HashSet;
import java.util.IdentityHashMap;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.stream.Collectors;

import nextflow.lang.ast.Arg;
import nextflow.lang.ast.Block;
import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Directive;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Name;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.NodeMap;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.ScriptFile;
import nextflow.lang.ast.Section;
import nextflow.lang.ast.Stmt;
import nextflow.lang.ast.TypeRef;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.diag.Label;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;
import nextflow.lang.types.MethodDecl;
import nextflow.lang.types.Stdlib;
import nextflow.lang.types.Type;
import nextflow.lang.types.TypeDecl;
import nextflow.script.dsl.AgentDsl;
import nextflow.script.dsl.EntryWorkflowDsl;
import nextflow.script.dsl.OutputDsl;
import nextflow.script.dsl.ProcessDsl;
import nextflow.script.dsl.ScriptDsl;
import nextflow.script.dsl.WorkflowDsl;
import nextflow.script.dsl.WorkflowDslV1;

/**
 * Resolve the names of one module: includes, declarations, variable
 * scopes, and type names.
 *
 * <p>The checks are those of Nextflow's {@code ResolveIncludeVisitor},
 * {@code VariableScopeVisitor}, {@code ScriptResolveVisitor} and
 * {@code ResolveVisitor}, with the same messages, on the same parts of a
 * script, and in the same order. A diagnostic is reported on the span of the
 * node that the former visitor used (e.g. a whole declaration rather than its
 * name), so that lint ranges stay the same.
 *
 * <p>Resolution runs in two steps, {@link #resolve()} and {@link #finish()},
 * so that every module's types are resolved before a module reads the
 * types of an included record.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class ScriptResolver {

    private static final List<String> KEYWORDS = List.of("case", "for", "switch", "while");

    private static final List<String> WARN_GLOBALS = List.of("baseDir", "launchDir", "projectDir", "workDir");

    private static final List<String> DECLARING_INPUT_TYPES = List.of("val", "file", "path");

    private static final List<String> EMIT_AND_TOPIC = List.of("emit", "topic");

    private static final List<String> PRIMITIVE_TYPES = List.of("boolean", "char", "byte", "short", "int", "long", "float", "double");

    private static final List<String> AGENT_OUTPUT_TYPES = List.of("java.lang.Boolean", "java.lang.Float", "java.lang.Integer", "java.nio.file.Path", "java.lang.String");

    /** The names of the methods declared by {@code ScriptDsl}, which script declarations cannot have. */
    private static final Set<String> SCRIPT_DSL_METHODS = Arrays.stream(ScriptDsl.class.getDeclaredMethods())
        .filter(m -> !m.isSynthetic())
        .map(Method::getName)
        .collect(Collectors.toUnmodifiableSet());

    private enum Definition { WORKFLOW, PROCESS, AGENT, FUNCTION }

    private record Found(Symbol symbol, Scope scope) {}

    private record Callee(Symbol symbol, int count) {}

    /** A call with a single target, whose arguments are counted by {@link CallArity}. */
    record CallSite(Node call, Symbol target, int argCount, Span span) {}

    private final Resolver resolver;
    private final Stdlib stdlib;
    private final Module module;
    private final ScriptFile root;
    private final SourceFile source;
    private final boolean typed;
    private final TypeDecl scriptDsl;
    private final LegacySpans spans;

    private final List<Diagnostic> diagnostics = new ArrayList<>();
    private final NodeMap<Symbol> refs;
    private final NodeMap<Symbol> decls;
    private final NodeMap<Type> typeRefs;
    private final NodeMap<TypeDecl> typeDecls;
    private final Map<String,List<Symbol>> topLevel = new LinkedHashMap<>();

    // includes
    private final Map<Decl.IncludeName,Symbol> includeTargets = new IdentityHashMap<>();
    private final Map<String,Symbol> includes = new HashMap<>();
    private final List<Symbol> includedTypes = new ArrayList<>();

    // the script declarations that are functions of the module, by name
    private final Map<String,List<Symbol.TopLevel>> scriptMethods = new HashMap<>();

    // variable scopes
    private Scope scope;
    private Definition definition;
    private Scope definitionScope;
    private Expr.Closure currentClosure;
    private Scope closureScope;
    private boolean inOperatorCall;
    private boolean reportUndefined = true;
    private final Set<Symbol.Local> unused = new LinkedHashSet<>();
    private final Map<Symbol.Local,Span> localSpans = new HashMap<>();
    private final BitSet dynamic = new BitSet();
    private final BitSet classes = new BitSet();
    private final List<Expr.Ident> undefined = new ArrayList<>();
    // the targets of assignments that were reported as undeclared
    private final BitSet undeclaredAssignments = new BitSet();
    private final List<CallSite> callSites = new ArrayList<>();

    private Resolution resolution;

    ScriptResolver(Resolver resolver, Module module) {
        this.resolver = resolver;
        this.stdlib = resolver.stdlib();
        this.module = module;
        this.root = module.root();
        this.source = module.source();
        this.typed = root.typed();
        this.scriptDsl = stdlib.decl(ScriptDsl.class);
        this.spans = new LegacySpans(root);
        var n = root.nodeCount();
        this.refs = new NodeMap<>(n);
        this.decls = new NodeMap<>(n);
        this.typeRefs = new NodeMap<>(n);
        this.typeDecls = new NodeMap<>(n);
    }

    public Module module() {
        return module;
    }

    NodeMap<Type> typeRefs() {
        return typeRefs;
    }

    List<CallSite> callSites() {
        return callSites;
    }

    /**
     * Resolve includes, declarations, variables and type names.
     */
    public void resolve() {
        resolveIncludes();
        declare();
        visitScopes();
        reportUnused();
        resolveTypes();
    }

    /**
     * Check the types of agent outputs, report the names that are not
     * defined, and return the result. Call after {@link #resolve()} on
     * every module.
     */
    public Resolution finish() {
        if( resolution != null )
            return resolution;
        checkAgentOutputs();
        for( var id : undefined ) {
            if( dynamic.get(id.id()) )
                error(ErrorCode.E0220, "`" + id.name() + "` is not defined", spans.of(id));
        }
        resolution = new Resolution(refs, decls, typeRefs, topLevel, diagnostics);
        return resolution;
    }

    public Resolution resolution() {
        return resolution;
    }

    // -- includes

    private void resolveIncludes() {
        for( var decl : root.decls() ) {
            if( decl instanceof Decl.Include include )
                resolveInclude(include);
        }
    }

    private void resolveInclude(Decl.Include include) {
        var target = resolver.graph().target(module, include);
        if( target instanceof IncludeTarget.Plugin ) {
            for( var entry : include.names() )
                includeTargets.put(entry, new Symbol.Unknown(nameOrAlias(entry)));
            return;
        }
        if( target instanceof IncludeTarget.Invalid invalid ) {
            error(ErrorCode.E0200, String.valueOf(invalid.message()), include.span());
            return;
        }
        var uri = ((IncludeTarget.Script) target).uri();
        var included = resolver.graph().get(uri);
        if( included == null ) {
            error(ErrorCode.E0201, "Invalid include source: '" + uri.getPath() + "'", include.span());
            return;
        }
        if( !included.isWellFormed() ) {
            error(ErrorCode.E0202, "Module could not be parsed: '" + uri.getPath() + "'", include.span());
            return;
        }
        var exports = resolver.exports(included);
        var hasPipeline = false;
        for( var entry : include.names() ) {
            var name = entry.name().text();
            var symbol = exports.lookup(name, entry.alias() != null ? entry.alias().text() : null);
            if( symbol == null ) {
                error(ErrorCode.E0203, "Included name '" + name + "' is not defined in module '" + uri.getPath() + "'", include.span());
                continue;
            }
            hasPipeline |= symbol instanceof Symbol.PipelinePart;
            includeTargets.put(entry, symbol);
        }
        if( hasPipeline && !typed )
            error(ErrorCode.E0204, "Including a pipeline requires `nextflow.enable.types = true` in the including script", include.span());
        if( hasPipeline && !included.root().typed() )
            report(Diagnostic.of(ErrorCode.E0205, "An included pipeline must enable static typing", source, include.span(), null)
                .withHint("set `nextflow.enable.types = true` in '" + uri.getPath() + "'"));
    }

    private static String nameOrAlias(Decl.IncludeName entry) {
        return entry.alias() != null ? entry.alias().text() : entry.name().text();
    }

    // -- declarations

    private void declare() {
        for( var decl : root.decls() ) {
            if( decl instanceof Decl.Include include )
                declareInclude(include);
        }

        var exports = resolver.exports(module);
        for( var symbol : exports.methods() ) {
            if( symbol.isWorkflow() )
                declareMethod(symbol);
        }
        for( var symbol : exports.methods() ) {
            if( symbol.isProcess() )
                declareMethod(symbol);
        }
        for( var symbol : exports.methods() ) {
            if( symbol.isAgent() )
                declareMethod(symbol);
        }
        for( var symbol : exports.methods() ) {
            if( symbol.isFunction() )
                declareMethod(symbol);
        }

        var types = exports.types();
        for( int i = 0; i < types.size(); i++ ) {
            var second = types.get(i);
            var name = second.name();
            decls.put(second.decl(), second);
            topLevel.computeIfAbsent(name, k -> new ArrayList<>()).add(second);
            if( includes.containsKey(name) )
                error(ErrorCode.E0208, "`" + name + "` is already included", second.decl().span());
            for( int j = 0; j < i; j++ ) {
                var first = types.get(j);
                if( !first.name().equals(name) )
                    continue;
                report(Diagnostic.of(ErrorCode.E0210, "`" + name + "` is already declared", source, second.decl().span(), null)
                    .withSecondary(new Label(first.decl().span(), "First declared here")));
            }
            if( second.decl() instanceof Decl.EnumType et ) {
                for( var constant : et.constants() )
                    decls.put(constant, new Symbol.EnumConstant(constant.name().text(), second, constant));
            }
        }
    }

    private void declareInclude(Decl.Include include) {
        for( var entry : include.names() ) {
            var target = includeTargets.get(entry);
            if( target == null )
                continue;
            refs.put(entry, target);
            decls.put(entry, target);
            // an included type is visible by its own name, even if the include is invalid
            if( target instanceof Symbol.TopLevel tl && tl.isType()
                    || target instanceof Symbol.PipelinePart pp && !pp.isWorkflow() )
                includedTypes.add(target);
            // the parts of an included pipeline must be aliased, whereas types cannot be aliased
            var isPipelinePart = target instanceof Symbol.PipelinePart;
            if( isPipelinePart && entry.alias() == null ) {
                error(ErrorCode.E0206, "An included pipeline must be aliased, e.g. `" + entry.name().text() + " as MY_PIPELINE`", entry.span());
                continue;
            }
            if( !isPipelinePart && target instanceof Symbol.TopLevel tl && tl.isType() && entry.alias() != null ) {
                error(ErrorCode.E0207, "Included types cannot be aliased", entry.span());
                continue;
            }
            var name = nameOrAlias(entry);
            if( includes.containsKey(name) )
                error(ErrorCode.E0208, "`" + name + "` is already included", include.span());
            includes.put(name, target);
            topLevel.computeIfAbsent(name, k -> new ArrayList<>()).add(target);
        }
    }

    private void declareMethod(Symbol.TopLevel symbol) {
        var name = symbol.name();
        var decl = symbol.decl();
        decls.put(decl, symbol);
        topLevel.computeIfAbsent(name, k -> new ArrayList<>()).add(symbol);
        if( includes.containsKey(name) )
            error(ErrorCode.E0208, "`" + name + "` is already included", decl.span());
        // a script declaration cannot have the name of a built-in function,
        // and only functions can be overloaded
        if( SCRIPT_DSL_METHODS.contains(name) ) {
            error(ErrorCode.E0210, "`" + name + "` is already declared", decl.span());
            return;
        }
        var others = scriptMethods.getOrDefault(name, List.of());
        for( var other : others ) {
            if( symbol.isFunction() && other.isFunction() )
                continue;
            var line = line(decl.span());
            var otherLine = line(other.decl().span());
            var first = line < otherLine ? decl : other.decl();
            var second = line < otherLine ? other.decl() : decl;
            report(Diagnostic.of(ErrorCode.E0210, "`" + name + "` is already declared", source, second.span(), null)
                .withSecondary(new Label(first.span(), "First declared here")));
            return;
        }
        scriptMethods.computeIfAbsent(name, k -> new ArrayList<>()).add(symbol);
    }

    // -- variable scopes

    private void visitScopes() {
        scope = new Scope(null, scriptDsl);
        var typing = false;
        var workflows = new ArrayList<Decl>();
        var processes = new ArrayList<Decl.Process>();
        var processTyping = new IdentityHashMap<Decl.Process,Boolean>();
        var agents = new ArrayList<Decl.Agent>();
        var functions = new ArrayList<Decl.Function>();
        Decl.Params params = null;
        Decl.Output outputs = null;
        Decl.Snippet snippet = null;
        var legacyParams = new ArrayList<Decl.LegacyParam>();
        for( var decl : root.decls() ) {
            // TODO(java21): pattern switch
            if( decl instanceof Decl.FeatureFlag d ) {
                visitFeatureFlag(d);
                if( "nextflow.enable.types".equals(d.name().text()) && d.value() instanceof Expr.BoolLit b && b.value() )
                    typing = true;
            }
            else if( decl instanceof Decl.Params d )
                params = d;
            else if( decl instanceof Decl.LegacyParam d ) {
                // a legacy param is dropped in a typed script
                if( !typing )
                    legacyParams.add(d);
            }
            else if( decl instanceof Decl.Workflow || decl instanceof Decl.UnnamedWorkflow )
                workflows.add(decl);
            else if( decl instanceof Decl.Snippet d )
                snippet = d;
            else if( decl instanceof Decl.Process d ) {
                processes.add(d);
                processTyping.put(d, typing);
            }
            else if( decl instanceof Decl.Agent d )
                agents.add(d);
            else if( decl instanceof Decl.Function d )
                functions.add(d);
            else if( decl instanceof Decl.Output d )
                outputs = d;
        }
        if( snippet != null )
            workflows.add(snippet);

        if( params != null )
            visitParams(params);
        for( var d : legacyParams )
            hint(ErrorCode.H0201, "Legacy parameter declarations are discouraged -- use the `params` block instead", tokenSpan(d.span().start(), "params"));
        for( var d : workflows )
            visitWorkflow(d);
        for( var d : processes ) {
            if( processTyping.get(d) )
                visitProcessV2(d);
            else
                visitProcessV1(d);
        }
        for( var d : agents )
            visitAgent(d);
        for( var d : functions )
            visitFunction(d);
        if( outputs != null )
            visitOutputs(outputs);
    }

    private void visitFeatureFlag(Decl.FeatureFlag node) {
        var name = node.name().text();
        var flag = stdlib.featureFlags().get(name);
        if( flag == null ) {
            error(ErrorCode.E0213, "Unrecognized feature flag '" + name + "'", node.span());
            return;
        }
        if( flag.deprecated() )
            hint(ErrorCode.H0200, "`" + name + "` is deprecated and will be removed in a future version", tokenSpan(node.span().start(), name));
    }

    private void visitParams(Decl.Params node) {
        var declared = new HashMap<String,Span>();
        for( var param : node.params() ) {
            var name = param.name().text();
            var other = declared.get(name);
            if( other != null )
                report(Diagnostic.of(ErrorCode.E0211, "Parameter `" + name + "` is already declared", source, param.span(), null)
                    .withSecondary(new Label(other, "First declared here")));
            else
                declared.put(name, param.span());
            // undefined names in a default value are not reported
            if( param.value() != null )
                withoutReporting(() -> visitExpr(param.value()));
        }
    }

    private void visitWorkflow(Decl decl) {
        var entry = !(decl instanceof Decl.Workflow);
        var dsl = stdlib.decl(entry ? EntryWorkflowDsl.class : WorkflowDsl.class);
        // the operators of an untyped workflow can be called as functions
        List<MethodDecl> extra = typed
            ? List.of()
            : stdlib.decl(WorkflowDslV1.class).methods().stream().filter(MethodDecl::operator).toList();
        pushScope(dsl, extra);
        definition = Definition.WORKFLOW;
        definitionScope = scope;

        // TODO(java21): pattern switch
        if( decl instanceof Decl.Workflow d ) {
            if( d.take() != null ) {
                for( var take : d.take().params() )
                    declareParam(take, Symbol.LocalKind.TAKE);
            }
            visitMain(d.main().body());
            visitTypedOutputs(outputs(d.emit()), "Workflow emit", true);
        }
        else if( decl instanceof Decl.UnnamedWorkflow d ) {
            visitMain(d.main().body());
            visitTypedOutputs(d.publish() != null ? d.publish().outputs() : List.of(), "Workflow output", true);
            if( d.onComplete() != null )
                visitBlock(d.onComplete().body(), true);
            if( d.onError() != null )
                visitBlock(d.onError().body(), true);
        }
        else if( decl instanceof Decl.Snippet d ) {
            visitMain(d.body());
        }

        definition = null;
        definitionScope = null;
        popScope();
    }

    /**
     * The variables declared at the top of the main body are also visible
     * to the outputs of the workflow.
     */
    private void visitMain(Block main) {
        if( main.stmts().isEmpty() )
            return;
        var mainScope = visitBlock(main, true);
        scope.variables.putAll(mainScope.variables);
    }

    private static List<Node> outputs(Section.Emit emit) {
        if( emit == null )
            return List.of();
        if( emit instanceof Section.EmitValue s )
            return List.of(s.value());
        return List.copyOf(((Section.EmitNamed) emit).outputs());
    }

    private static List<Node> outputs(Section.Output output) {
        if( output instanceof Section.OutputValue s )
            return List.of(s.value());
        if( output instanceof Section.OutputNamed s )
            return List.copyOf(s.outputs());
        return List.of();
    }

    /**
     * Visit the outputs of a workflow, process or agent. Each output is an
     * expression, or a named output: {@code name = value}, a bare name, or
     * {@code name: Type}, which implies {@code name: Type = name} for a
     * workflow or process.
     */
    private void visitTypedOutputs(List<? extends Node> outputs, String label, boolean hasBody) {
        var declared = new HashMap<String,Span>();
        for( var output : outputs ) {
            String name = null;
            Span target = null;
            if( output instanceof Param p ) {
                name = p.name().text();
                target = outputTargetSpan(p);
                if( isNamedOutputWithoutValue(p) ) {
                    var ident = (Expr.Ident) p.value();
                    if( p.type() == null ) {
                        visitIdent(ident);
                    }
                    else if( hasBody ) {
                        var found = findVariable(name, ident.span());
                        if( found != null )
                            refs.put(ident, found.symbol());
                        else
                            error(ErrorCode.E0220, "`" + name + "` is not defined", target);
                    }
                }
                else {
                    visitExpr(p.value());
                }
            }
            else if( output instanceof Expr.Ident ident ) {
                visitIdent(ident);
                name = ident.name();
                target = ident.span();
            }
            else {
                visitExpr((Expr) output);
            }
            if( name != null ) {
                var other = declared.get(name);
                if( other != null )
                    report(Diagnostic.of(ErrorCode.E0212, label + " `" + name + "` is already declared", source, target, null)
                        .withSecondary(new Label(other, "First declared here")));
                else
                    declared.put(name, target);
            }
        }
    }

    private static boolean isNamedOutputWithoutValue(Param p) {
        return p.value() instanceof Expr.Ident i && i.span().equals(p.name().span());
    }

    private static Span outputTargetSpan(Param p) {
        return p.type() != null ? new Span(p.span().start(), p.type().span().end()) : p.name().span();
    }

    private void visitAgent(Decl.Agent node) {
        pushScope(stdlib.decl(AgentDsl.class));
        definition = Definition.AGENT;
        definitionScope = scope;

        if( node.prompt() != null ) {
            // every input is sent to the model, so none is unused
            if( node.input() != null ) {
                for( var input : flatInputs(node.input().inputs()) ) {
                    declareParam(input, Symbol.LocalKind.INPUT);
                    findVariable(input.name().text(), input.span());
                }
            }

            pushScope(stdlib.decl(AgentDsl.DirectiveDsl.class));
            for( var directive : node.directives() )
                visitDirective(directive, directive.span(), directive.name(), directive.args(), "agent directive");
            popScope();

            visitBlock(node.prompt().body(), true);

            // several outputs are an error, and are not checked
            if( !isSeveralOutputs(node.output()) ) {
                pushScope(stdlib.decl(AgentDsl.AgentOutputDsl.class));
                visitTypedOutputs(outputs(node.output()), "Agent output", false);
                popScope();
            }
        }

        definition = null;
        definitionScope = null;
        popScope();
    }

    private static boolean isSeveralOutputs(Section.Output output) {
        return output instanceof Section.OutputNamed s && s.outputs().size() > 1;
    }

    private static List<Param> flatInputs(List<Section.InputDecl> inputs) {
        var result = new ArrayList<Param>();
        for( var input : inputs ) {
            if( input instanceof Section.Destructure d )
                result.addAll(d.fields());
            else
                result.add((Param) input);
        }
        return result;
    }

    private void visitProcessV2(Decl.Process node) {
        pushScope(stdlib.decl(ProcessDsl.class));
        definition = Definition.PROCESS;
        definitionScope = scope;

        if( node.body() != null ) {
            // Path inputs are staged implicitly, so no input is unused
            if( node.input() instanceof Section.Input s ) {
                for( var input : flatInputs(s.inputs()) ) {
                    declareParam(input, Symbol.LocalKind.INPUT);
                    findVariable(input.name().text(), input.span());
                }
            }

            pushScope(stdlib.decl(ProcessDsl.StageDsl.class));
            if( node.stage() != null ) {
                for( var call : node.stage().calls() )
                    visitDirective(call, call.span(), call.name(), callArgs(call), "stage directive");
            }
            popScope();

            visitBlock(node.body().body(), true);
            if( node.stub() != null )
                visitBlock(node.stub().body(), true);

            pushScope(stdlib.decl(ProcessDsl.DirectiveDsl.class));
            for( var directive : node.directives() )
                visitDirective(directive, directive.span(), directive.name(), directive.args(), "process directive");
            popScope();

            pushScope(stdlib.decl(ProcessDsl.OutputDslV2.class));
            visitTypedOutputs(outputs(node.output()), "Process output", true);
            if( node.topic() != null ) {
                for( var topic : node.topic().topics() )
                    visitExpr(topic);
            }
            popScope();
        }

        definition = null;
        definitionScope = null;
        popScope();
    }

    private void visitProcessV1(Decl.Process node) {
        pushScope(stdlib.decl(ProcessDsl.class));
        definition = Definition.PROCESS;
        definitionScope = scope;

        if( node.body() != null ) {
            var inputs = node.input() instanceof Section.LegacyInput s ? s.inputs() : List.<Directive>of();
            declareProcessInputsV1(inputs);

            pushScope(stdlib.decl(ProcessDsl.InputDslV1.class));
            for( var input : inputs )
                visitDirective(input, input.span(), input.name(), input.args(), "process input qualifier");
            popScope();

            if( node.when() != null )
                visitExpr(node.when().condition());

            visitBlock(node.body().body(), true);
            if( node.stub() != null )
                visitBlock(node.stub().body(), true);

            pushScope(stdlib.decl(ProcessDsl.DirectiveDsl.class));
            for( var directive : node.directives() )
                visitDirective(directive, directive.span(), directive.name(), directive.args(), "process directive");
            popScope();

            pushScope(stdlib.decl(ProcessDsl.OutputDslV1.class));
            if( node.output() instanceof Section.OutputLegacy s ) {
                for( var output : s.outputs() )
                    visitDirective(output, output.span(), output.name(), output.args(), "process output qualifier");
            }
            popScope();
        }

        definition = null;
        definitionScope = null;
        popScope();
    }

    /**
     * Declare the inputs of an untyped process: the last argument of
     * {@code val}, {@code file} and {@code path} (also in a {@code tuple}),
     * and the name or call of {@code each}.
     */
    private void declareProcessInputsV1(List<Directive> inputs) {
        for( var input : inputs ) {
            var name = input.name().text();
            var args = callArgs(input.args());
            if( "tuple".equals(name) ) {
                for( var arg : args ) {
                    var call = asCall(arg);
                    if( call != null )
                        declareProcessInput(call);
                }
            }
            else if( "each".equals(name) ) {
                if( args.size() != 1 )
                    continue;
                var call = asCall(args.get(0));
                if( call != null )
                    declareProcessInput(call);
                else if( unparen(args.get(0)) instanceof Expr.Ident ident )
                    declareVariable(ident);
            }
            else {
                declareProcessInput(new CallInfo(input, null, name, null, input.args()));
            }
        }
    }

    private void declareProcessInput(CallInfo call) {
        if( !DECLARING_INPUT_TYPES.contains(call.name()) )
            return;
        var args = callArgs(call.args());
        if( args.isEmpty() )
            return;
        if( unparen(args.get(args.size() - 1)) instanceof Expr.Ident ident ) {
            declareVariable(ident);
        }
    }

    private void visitFunction(Decl.Function node) {
        pushScope(null);
        definition = Definition.FUNCTION;
        definitionScope = scope;

        for( var param : node.params() ) {
            // undefined names in a default value are not reported
            if( param.value() != null )
                withoutReporting(() -> visitExpr(param.value()));
            declareParam(param, Symbol.LocalKind.PARAM);
        }
        visitBlock(node.body(), true);

        definition = null;
        definitionScope = null;
        popScope();
    }

    private void visitOutputs(Decl.Output node) {
        pushScope(stdlib.decl(OutputDsl.class));
        for( var output : node.outputs() ) {
            for( var stmt : output.body().stmts() ) {
                var call = checkOutputDirective(stmt, "output directive");
                if( call == null )
                    continue;
                // an index definition
                var args = callArgs(call.args());
                if( "index".equals(call.name()) && args.size() == 1 && args.get(0) instanceof Expr.Closure closure ) {
                    pushScope(stdlib.decl(OutputDsl.IndexDsl.class));
                    for( var stmt1 : closure.body().stmts() ) {
                        var call1 = checkOutputDirective(stmt1, "output index directive");
                        if( call1 != null )
                            visitCallChildren(call1);
                    }
                    popScope();
                    continue;
                }
                visitCallChildren(call);
            }
        }
        popScope();
    }

    private CallInfo checkOutputDirective(Stmt stmt, String label) {
        while( stmt instanceof Stmt.Labeled l )
            stmt = l.stmt();
        var call = stmt instanceof Stmt.ExprStmt es ? asCall(es.expr()) : null;
        if( call == null ) {
            error(ErrorCode.E0225, "Invalid " + label, stmt.span());
            return null;
        }
        var callee = findFunction(call.name(), true, call.nameSpan());
        if( callee != null )
            refs.put(call.node(), callee.symbol());
        else
            error(ErrorCode.E0224, "Unrecognized " + label + " `" + call.name() + "`", stmt.span());
        return call;
    }

    /**
     * Check a directive and visit its arguments, but not the directive
     * itself as a call.
     */
    private void visitDirective(Node node, Span span, Name name, List<Arg> args, String label) {
        var callee = findFunction(name.text(), true, name.span());
        if( callee != null )
            refs.put(node, callee.symbol());
        else
            error(ErrorCode.E0224, "Unrecognized " + label + " `" + name.text() + "`", span);
        for( var arg : args )
            visitArg(arg);
    }

    // -- statements

    /**
     * Visit the statements of a block, in a new scope if requested.
     *
     * @return the scope of the statements
     */
    private Scope visitBlock(Block block, boolean newScope) {
        if( newScope )
            pushScope(null);
        for( var stmt : block.stmts() )
            visitStmt(stmt);
        var result = scope;
        if( newScope )
            popScope();
        return result;
    }

    /**
     * Visit a branch of an if or try statement: a braced block has its own
     * scope, while a single statement does not.
     */
    private void visitBranch(Block block) {
        visitBlock(block, isBraced(block));
    }

    private boolean isBraced(Block block) {
        return block.span().length() > 0 && source.text().charAt(block.span().start()) == '{';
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
                var local = declareAssignedVariable(ident);
                if( local != null ) {
                    decls.put(s, local);
                }
                else if( !isUndeclaredAssignment(ident) ) {
                    visitMutatedVariable(ident);
                    visitIdent(ident);
                }
            }
            else if( target instanceof Expr.Paren p && p.expr() instanceof Expr.Ident ident ) {
                visitTupleAssignment(List.of(ident));
            }
            else {
                visitMutatedVariable(target);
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
                var local = new Symbol.Local(name.name().text(), Symbol.LocalKind.VARIABLE, name);
                var span = declaredVariableSpan(name);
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
                    pushScope(null);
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
            if( definition == Definition.WORKFLOW && currentClosure == null )
                report(Diagnostic.of(ErrorCode.E0226, "Return statement cannot be used in a workflow body", source, s.span(), null)
                    .withHint("use `exit()` instead"));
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

    private Span declaredVariableSpan(Param p) {
        if( p.legacyType() || p.type() == null )
            return p.name().span();
        return new Span(p.span().start(), p.type().span().end());
    }

    private void visitTupleAssignment(List<Expr.Ident> targets) {
        var declared = false;
        for( var target : targets ) {
            var local = declareAssignedVariable(target);
            if( local != null || isUndeclaredAssignment(target) )
                declared = true;
        }
        if( !declared ) {
            for( var target : targets )
                visitIdent(target);
        }
    }

    private boolean isUndeclaredAssignment(Expr.Ident ident) {
        return undeclaredAssignments.get(ident.id());
    }

    /**
     * In processes and workflows, variables can be declared without
     * {@code def}, and are scoped to the process or workflow.
     *
     * @return the variable, if the assignment declares one
     */
    private Symbol.Local declareAssignedVariable(Expr.Ident ident) {
        var name = ident.name();
        var found = findVariable(name, ident.span());
        if( found != null ) {
            if( isConstant(found.symbol()) )
                error(ErrorCode.E0223, "Built-in constant or namespace cannot be re-assigned", spans.of(ident));
            refs.put(ident, found.symbol());
            return null;
        }
        if( definition == Definition.PROCESS || definition == Definition.WORKFLOW ) {
            if( currentClosure != null )
                error(ErrorCode.E0222, "Variables in a closure should be declared with `def`", spans.of(ident));
            var current = scope;
            scope = definitionScope;
            var local = declareVariable(ident);
            scope = current;
            return local;
        }
        error(ErrorCode.E0221, "`" + name + "` was assigned but not declared", spans.of(ident));
        undeclaredAssignments.set(ident.id());
        return null;
    }

    private void visitMutatedVariable(Expr node) {
        while( true ) {
            node = unparen(node);
            // e.g. obj.prop = 123
            if( node instanceof Expr.Property p )
                node = p.receiver();
            // e.g. list[1] = 123 OR map['a'] = 123
            else if( node instanceof Expr.Index i )
                node = i.receiver();
            else
                break;
        }
        if( !(node instanceof Expr.Ident target) )
            return;
        var found = findVariable(target.name(), target.span());
        if( found != null && isConstant(found.symbol()) ) {
            if( "params".equals(target.name()) )
                warning(ErrorCode.W0204, "Params should be declared at the top-level (i.e. outside the workflow)", tokenSpan(spans.of(target).start(), target.name()));
        }
        else if( found != null ) {
            checkExternalWriteInAsyncClosure(target, found);
        }
    }

    private void checkExternalWriteInAsyncClosure(Expr.Ident target, Found found) {
        if( definition != Definition.WORKFLOW || currentClosure == null || !inOperatorCall )
            return;
        if( found.symbol() instanceof Symbol.Local && !found.scope().isWithin(closureScope) )
            warning(ErrorCode.W0203, "Mutating an external variable in an operator closure can lead to a race condition", tokenSpan(spans.of(target).start(), target.name()));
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
            visitCall(new CallInfo(e, e.receiver(), e.name().text(), e.name().span(), callArgs(e)));
        }
        else if( expr instanceof Expr.Invoke e ) {
            visitCall(invokeInfo(e));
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
                if( isOutputEmitOrTopic(entry.key()) )
                    continue;
                visitExpr(entry.key());
                visitExpr(entry.value());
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

    private void visitArg(Arg arg) {
        if( arg instanceof Expr.NamedArg na ) {
            if( isOutputEmitOrTopic(na.name().text()) )
                return;
            visitExpr(na.value());
        }
        else {
            visitExpr((Expr) arg);
        }
    }

    /**
     * The {@code emit} and {@code topic} options of an untyped process
     * output are names, not expressions.
     */
    private boolean isOutputEmitOrTopic(String key) {
        return scope.dsl != null && scope.dsl.javaClass() == ProcessDsl.OutputDslV1.class && EMIT_AND_TOPIC.contains(key);
    }

    private boolean isOutputEmitOrTopic(Expr key) {
        return key instanceof Expr.StrLit s && isOutputEmitOrTopic(s.value());
    }

    private void visitCall(CallInfo call) {
        // treat `set` and `tap` operators as assignments
        var target = checkSetAssignment(call);
        if( target != null ) {
            if( call.receiver() != null )
                visitExpr(call.receiver());
            var local = declareAssignedVariable(target);
            if( local != null )
                decls.put(target, local);
            return;
        }
        if( unparen(call.receiver()) instanceof Expr.Ident ident && "Channel".equals(ident.name()) )
            warning(ErrorCode.W0205, "The use of `Channel` to access channel factories is deprecated", tokenSpan(spans.of(ident).start(), "Channel"), "use `channel` instead");

        Callee callee = null;
        if( call.receiver() == null )
            callee = checkMethodCall(call);
        var saved = inOperatorCall;
        inOperatorCall = callee != null && callee.count() == 1 && callee.symbol() instanceof Symbol.Builtin b && b.isOperator();
        visitCallChildren(call);
        inOperatorCall = saved;
    }

    private void visitCallChildren(CallInfo call) {
        if( call.receiver() != null )
            visitExpr(call.receiver());
        for( var arg : call.args() )
            visitArg(arg);
    }

    private Expr.Ident checkSetAssignment(CallInfo call) {
        if( definition != Definition.WORKFLOW )
            return null;
        if( !"set".equals(call.name()) && !"tap".equals(call.name()) )
            return null;
        var args = callArgs(call.args());
        if( args.size() != 1 || !(args.get(0) instanceof Expr.Closure closure) )
            return null;
        var stmts = closure.body().stmts();
        if( stmts.size() != 1 )
            return null;
        var stmt = stmts.get(0);
        while( stmt instanceof Stmt.Labeled l )
            stmt = l.stmt();
        return stmt instanceof Stmt.ExprStmt es && unparen(es.expr()) instanceof Expr.Ident ident ? ident : null;
    }

    private Callee checkMethodCall(CallInfo call) {
        var name = call.name();
        var callee = findFunction(name, false, call.nameSpan());
        if( callee != null ) {
            refs.put(call.node(), callee.symbol());
            if( callee.count() == 1 ) {
                if( isDataflow(callee.symbol()) )
                    checkDataflowMethod(callee.symbol(), spans.of(call.node()));
                if( reportUndefined )
                    callSites.add(new CallSite(call.node(), callee.symbol(), callArgs(call.args()).size(), spans.of(call.node())));
            }
        }
        else if( !KEYWORDS.contains(name) ) {
            error(ErrorCode.E0220, "`" + name + "` is not defined", call.nameSpan());
        }
        return callee;
    }

    private void checkDataflowMethod(Symbol symbol, Span span) {
        if( definition != Definition.WORKFLOW )
            error(ErrorCode.E0227, dataflowMethodType(symbol) + " can only be called from a workflow", span);
        else if( currentClosure != null )
            error(ErrorCode.E0228, dataflowMethodType(symbol) + " cannot be called from within a closure", span);
    }

    private static boolean isDataflow(Symbol symbol) {
        if( symbol instanceof Symbol.TopLevel tl )
            return tl.isProcess() || tl.isWorkflow() || tl.isAgent();
        if( symbol instanceof Symbol.PipelinePart pp )
            return pp.isWorkflow();
        return symbol instanceof Symbol.Builtin b && b.isOperator();
    }

    private static String dataflowMethodType(Symbol symbol) {
        if( symbol instanceof Symbol.TopLevel tl && tl.isProcess() )
            return "Processes";
        if( symbol instanceof Symbol.TopLevel tl && tl.isWorkflow() || symbol instanceof Symbol.PipelinePart )
            return "Workflows";
        if( symbol instanceof Symbol.TopLevel tl && tl.isAgent() )
            return "Agents";
        return "Operators";
    }

    private static String methodType(Symbol symbol) {
        if( symbol instanceof Symbol.TopLevel tl && tl.isProcess() )
            return "Process";
        if( symbol instanceof Symbol.TopLevel tl && tl.isAgent() )
            return "Agent";
        if( symbol instanceof Symbol.TopLevel tl && tl.isWorkflow() || symbol instanceof Symbol.PipelinePart )
            return "Workflow";
        return "Function";
    }

    private void visitClosure(Expr.Closure node) {
        var savedClosure = currentClosure;
        var savedScope = closureScope;
        currentClosure = node;
        pushScope(null);
        closureScope = scope;
        if( !node.params().isEmpty() ) {
            for( var param : node.params() ) {
                declareParam(param, Symbol.LocalKind.CLOSURE_PARAM);
                if( param.value() != null )
                    visitExpr(param.value());
            }
        }
        else {
            // a closure without params has the implicit param `it`, also with `->`
            // (as in the Groovy AST of the former parser)
            var it = new Symbol.Local("it", Symbol.LocalKind.IMPLICIT_IT, node);
            scope.variables.put("it", it);
            decls.put(node, it);
        }
        visitBlock(node.body(), true);
        popScope();
        closureScope = savedScope;
        currentClosure = savedClosure;
    }

    private void visitIdent(Expr.Ident node) {
        var name = node.name();
        var found = findVariable(name, spans.of(node));
        if( found == null ) {
            if( "args".equals(name) || "params".equals(name) ) {
                hint(ErrorCode.H0202, "The use of `" + name + "` outside the entry workflow is discouraged", tokenSpan(spans.of(node).start(), name));
            }
            else if( isStdinStdout(name) ) {
                // stdin, stdout can be declared without parentheses
            }
            else {
                dynamic.set(node.id());
                if( reportUndefined )
                    undefined.add(node);
            }
            return;
        }
        var symbol = found.symbol();
        if( symbol instanceof Symbol.Local l && l.kind() == Symbol.LocalKind.IMPLICIT_IT )
            warning(ErrorCode.W0202, "Implicit closure parameter is deprecated, declare an explicit parameter instead", tokenSpan(spans.of(node).start(), "it"));
        checkGlobalVariableInProcess(symbol, node);
        checkDataflowMethodAsVariable(symbol, node);
        refs.put(node, symbol);
    }

    private boolean isStdinStdout(String name) {
        if( scope.dsl == null )
            return false;
        var c = scope.dsl.javaClass();
        return "stdin".equals(name) && c == ProcessDsl.InputDslV1.class
            || "stdout".equals(name) && c == ProcessDsl.OutputDslV1.class;
    }

    private void checkGlobalVariableInProcess(Symbol symbol, Expr.Ident node) {
        if( definition != Definition.PROCESS )
            return;
        if( symbol instanceof Symbol.Builtin b && b.isConstant() && b.property().owner() == scriptDsl && WARN_GLOBALS.contains(node.name()) )
            warning(ErrorCode.W0206, "The use of `" + node.name() + "` in a process is discouraged", tokenSpan(spans.of(node).start(), node.name()), "input files should be provided as process inputs");
    }

    private void checkDataflowMethodAsVariable(Symbol symbol, Expr.Ident node) {
        if( !typed )
            return;
        if( isDataflow(symbol) && !(symbol instanceof Symbol.Builtin) )
            error(ErrorCode.E0229, methodType(symbol) + " `" + node.name() + "` cannot be used as a variable", spans.of(node));
    }

    private static boolean isConstant(Symbol symbol) {
        return symbol instanceof Symbol.Builtin b && b.isConstant();
    }

    // -- scopes

    private void pushScope(TypeDecl dsl) {
        scope = new Scope(scope, dsl);
    }

    private void pushScope(TypeDecl dsl, List<MethodDecl> extra) {
        scope = new Scope(scope, dsl, extra);
    }

    private void popScope() {
        scope = scope.parent;
    }

    private void withoutReporting(Runnable action) {
        var saved = reportUndefined;
        reportUndefined = false;
        action.run();
        reportUndefined = saved;
    }

    private void declareParam(Param param, Symbol.LocalKind kind) {
        var local = new Symbol.Local(param.name().text(), kind, param);
        declare(local, param.span(), param.span().start());
        decls.put(param, local);
    }

    private Symbol.Local declareVariable(Expr.Ident ident) {
        var local = new Symbol.Local(ident.name(), Symbol.LocalKind.VARIABLE, ident);
        declare(local, spans.of(ident), spans.of(ident).start());
        decls.put(ident, local);
        refs.put(ident, local);
        return local;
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
                report(otherSpan != null ? d.withSecondary(new Label(otherSpan, "First declared here")) : d);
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
     * constant, operator, or definition that can be used as a variable.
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
        var first = true;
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
                    hint(ErrorCode.H0200, "`" + name + "` is deprecated and will be removed in a future version", Span.at(span.start()));
                return Symbol.Builtin.property(property);
            }
            if( first ) {
                for( var method : s.extraMethods ) {
                    if( method.operator() && name.equals(method.name()) )
                        return Symbol.Builtin.methods(name, List.of(method));
                }
                // processes, workflows and agents can be accessed as variables
                if( s.isRoot() ) {
                    for( var symbol : scriptMethods.getOrDefault(name, List.of()) ) {
                        if( isDataflow(symbol) )
                            return symbol;
                    }
                }
            }
            first = false;
        }
        // an included definition can be accessed as a variable in a workflow
        if( WorkflowDsl.class.isAssignableFrom(s.dsl.javaClass()) ) {
            var include = includes.get(name);
            if( isMethodInclude(include) )
                return include;
        }
        return null;
    }

    /**
     * Find the definition of a function: a built-in function, operator or
     * directive, a script declaration, or an include.
     *
     * @param name
     * @param directive a directive, which only the immediate DSL scope declares
     * @param span
     */
    private Callee findFunction(String name, boolean directive, Span span) {
        for( var s = scope; s != null; s = s.parent ) {
            if( s.dsl == null )
                continue;
            var first = true;
            for( var decl : s.dsl.hierarchy() ) {
                var methods = new ArrayList<MethodDecl>();
                for( var method : decl.methods() ) {
                    if( name.equals(method.name()) )
                        methods.add(method);
                }
                List<Symbol.TopLevel> declarations = List.of();
                if( first ) {
                    for( var method : s.extraMethods ) {
                        if( name.equals(method.name()) )
                            methods.add(method);
                    }
                    if( s.isRoot() )
                        declarations = scriptMethods.getOrDefault(name, List.of());
                }
                if( methods.size() == 1 && declarations.isEmpty() && methods.get(0).deprecated() )
                    hint(ErrorCode.H0200, "`" + name + "` is deprecated and will be removed in a future version", Span.at(span.start()));
                if( !methods.isEmpty() )
                    return new Callee(Symbol.Builtin.methods(name, methods), methods.size() + declarations.size());
                if( !declarations.isEmpty() )
                    return new Callee(declarations.get(0), declarations.size());
                if( directive && s == scope )
                    return null;
                first = false;
            }
        }
        var include = includes.get(name);
        return isMethodInclude(include) ? new Callee(include, 1) : null;
    }

    private static boolean isMethodInclude(Symbol symbol) {
        if( symbol instanceof Symbol.TopLevel tl )
            return !tl.isType();
        if( symbol instanceof Symbol.PipelinePart pp )
            return pp.isWorkflow();
        return symbol instanceof Symbol.Unknown;
    }

    // -- calls

    /**
     * A call as in the Groovy AST: a name, an optional receiver (null for an
     * implicit {@code this}), and the arguments, with a trailing closure as
     * the last argument.
     */
    private record CallInfo(Node node, Expr receiver, String name, Span nameSpan, List<Arg> args) {}

    private static List<Arg> callArgs(Expr.Call call) {
        if( call.trailing() == null )
            return call.args();
        var result = new ArrayList<Arg>(call.args());
        result.add(call.trailing());
        return result;
    }

    /**
     * The arguments of a call as in the Groovy AST: the named arguments
     * (as one map argument, if any), then the positional arguments.
     */
    private static List<Expr> callArgs(List<Arg> args) {
        var result = new ArrayList<Expr>();
        Expr named = null;
        for( var arg : args ) {
            if( arg instanceof Expr.NamedArg na ) {
                if( named == null )
                    named = na.value();
            }
            else {
                result.add((Expr) arg);
            }
        }
        if( named != null )
            result.add(0, NAMED_ARGS);
        return result;
    }

    // stands for the named arguments of a call, which are not a call or a name
    private static final Expr NAMED_ARGS = new Expr.NullLit(-1, Span.NONE);

    private static CallInfo invokeInfo(Expr.Invoke e) {
        // e.g. "m"()
        if( e.target() instanceof Expr.StrLit s )
            return new CallInfo(e, null, s.value(), s.span(), e.args());
        return new CallInfo(e, e.target(), "call", e.target().span(), e.args());
    }

    private static CallInfo asCall(Expr expr) {
        expr = unparen(expr);
        if( expr instanceof Expr.Call c )
            return new CallInfo(c, c.receiver(), c.name().text(), c.name().span(), callArgs(c));
        if( expr instanceof Expr.Invoke i )
            return invokeInfo(i);
        return null;
    }

    private static Expr unparen(Expr expr) {
        while( expr instanceof Expr.Paren p )
            expr = p.expr();
        return expr;
    }

    // -- type names

    private void resolveTypes() {
        Decl.Params params = null;
        var legacyParams = new ArrayList<Decl.LegacyParam>();
        var workflows = new ArrayList<Decl>();
        Decl.Snippet snippet = null;
        var agents = new ArrayList<Decl.Agent>();
        var processes = new ArrayList<Decl.Process>();
        var functions = new ArrayList<Decl.Function>();
        var types = new ArrayList<Decl>();
        Decl.Output outputs = null;
        var typing = false;
        var processTyping = new IdentityHashMap<Decl.Process,Boolean>();
        for( var decl : root.decls() ) {
            // TODO(java21): pattern switch
            if( decl instanceof Decl.FeatureFlag d ) {
                if( "nextflow.enable.types".equals(d.name().text()) && d.value() instanceof Expr.BoolLit b && b.value() )
                    typing = true;
            }
            else if( decl instanceof Decl.Params d )
                params = d;
            else if( decl instanceof Decl.LegacyParam d ) {
                if( !typing )
                    legacyParams.add(d);
            }
            else if( decl instanceof Decl.Workflow || decl instanceof Decl.UnnamedWorkflow )
                workflows.add(decl);
            else if( decl instanceof Decl.Snippet d )
                snippet = d;
            else if( decl instanceof Decl.Agent d )
                agents.add(d);
            else if( decl instanceof Decl.Process d ) {
                processes.add(d);
                processTyping.put(d, typing);
            }
            else if( decl instanceof Decl.Function d )
                functions.add(d);
            else if( decl instanceof Decl.RecordType || decl instanceof Decl.EnumType )
                types.add(decl);
            else if( decl instanceof Decl.Output d )
                outputs = d;
        }
        if( snippet != null )
            workflows.add(snippet);

        if( params != null ) {
            for( var param : params.params() ) {
                if( param.value() != null )
                    transform(param.value());
                resolveType(param.type(), param.span());
            }
        }
        for( var d : legacyParams )
            transform(d.value());
        for( var d : workflows )
            resolveWorkflowTypes(d);
        for( var d : agents )
            resolveAgentTypes(d);
        for( var d : processes )
            resolveProcessTypes(d, processTyping.get(d));
        for( var d : functions ) {
            for( var param : d.params() ) {
                if( param.value() != null )
                    transform(param.value());
                if( !param.legacyType() && param.type() != null )
                    resolveType(param.type(), param.type().span());
            }
            if( d.returnType() != null && !d.legacyReturnType() )
                resolveType(d.returnType(), d.span());
            resolveBlockTypes(d.body());
        }
        for( var d : types ) {
            if( d instanceof Decl.RecordType rt ) {
                for( var field : rt.fields() )
                    resolveType(field.type(), field.span());
            }
        }
        if( outputs != null ) {
            for( var output : outputs.outputs() ) {
                resolveType(output.type(), output.type() != null ? output.type().span() : output.span());
                resolveBlockTypes(output.body());
            }
        }
    }

    private void resolveWorkflowTypes(Decl decl) {
        // TODO(java21): pattern switch
        if( decl instanceof Decl.Workflow d ) {
            if( d.take() != null ) {
                for( var take : d.take().params() )
                    resolveType(take.type(), take.span());
            }
            resolveBlockTypes(d.main().body());
            resolveOutputTypes(outputs(d.emit()));
        }
        else if( decl instanceof Decl.UnnamedWorkflow d ) {
            resolveBlockTypes(d.main().body());
            if( d.publish() != null ) {
                for( var output : d.publish().outputs() )
                    resolveOutputValue(output);
            }
            if( d.onComplete() != null )
                resolveBlockTypes(d.onComplete().body());
            if( d.onError() != null )
                resolveBlockTypes(d.onError().body());
        }
        else if( decl instanceof Decl.Snippet d ) {
            resolveBlockTypes(d.body());
        }
    }

    private void resolveAgentTypes(Decl.Agent d) {
        if( d.prompt() == null )
            return;
        if( d.input() != null ) {
            for( var input : flatInputs(d.input().inputs()) )
                resolveType(input.type(), input.span());
        }
        for( var directive : d.directives() )
            transformArgs(directive.args());
        if( !isSeveralOutputs(d.output()) )
            resolveOutputTypes(outputs(d.output()));
        resolveBlockTypes(d.prompt().body());
    }

    private void resolveProcessTypes(Decl.Process d, boolean typing) {
        if( d.body() == null )
            return;
        if( typing ) {
            if( d.input() instanceof Section.Input s ) {
                for( var input : flatInputs(s.inputs()) )
                    resolveType(input.type(), input.span());
            }
            for( var directive : d.directives() )
                transformArgs(directive.args());
            if( d.stage() != null ) {
                for( var call : d.stage().calls() )
                    transformArgs(callArgs(call));
            }
            resolveOutputTypes(outputs(d.output()));
            if( d.topic() != null ) {
                for( var topic : d.topic().topics() )
                    transform(topic);
            }
        }
        else {
            for( var directive : d.directives() )
                transformArgs(directive.args());
            if( d.input() instanceof Section.LegacyInput s ) {
                for( var input : s.inputs() )
                    transformArgs(input.args());
            }
            if( d.output() instanceof Section.OutputLegacy s ) {
                for( var output : s.outputs() )
                    transformArgs(output.args());
            }
        }
        if( d.when() != null )
            transform(d.when().condition());
        resolveBlockTypes(d.body().body());
        if( d.stub() != null )
            resolveBlockTypes(d.stub().body());
    }

    /**
     * Resolve the types of named outputs ({@code name: Type}), then the
     * output values.
     */
    private void resolveOutputTypes(List<? extends Node> outputs) {
        for( var output : outputs ) {
            if( output instanceof Param p && p.type() != null )
                resolveType(p.type(), outputTargetSpan(p));
        }
        for( var output : outputs )
            resolveOutputValue(output);
    }

    private void resolveOutputValue(Node output) {
        if( output instanceof Param p ) {
            if( !isNamedOutputWithoutValue(p) )
                transform(p.value());
        }
        else if( !(output instanceof Expr.Ident) ) {
            transform((Expr) output);
        }
    }

    private void resolveBlockTypes(Block block) {
        for( var stmt : block.stmts() )
            resolveStmtTypes(stmt);
    }

    private void resolveStmtTypes(Stmt stmt) {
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
                if( !name.legacyType() && name.type() != null )
                    resolveType(name.type(), declaredVariableSpan(name));
            }
            if( s.init() != null )
                transform(s.init());
        }
        else if( stmt instanceof Stmt.If s ) {
            transform(s.cond());
            resolveBlockTypes(s.then());
            if( s.orElse() instanceof Stmt.If elseIf )
                resolveStmtTypes(elseIf);
            else if( s.orElse() instanceof Block b )
                resolveBlockTypes(b);
        }
        else if( stmt instanceof Stmt.Try s ) {
            resolveBlockTypes(s.body());
            for( var clause : s.catches() ) {
                if( clause.types().isEmpty() ) {
                    resolveBlockTypes(clause.body());
                    continue;
                }
                // each type of a multi-catch is a catch clause of its own
                for( var type : clause.types() ) {
                    resolveType(type, clause.span());
                    resolveBlockTypes(clause.body());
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
            resolveStmtTypes(s.stmt());
        }
    }

    private void transformArgs(List<Arg> args) {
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
    private boolean transform(Expr expr) {
        // TODO(java21): pattern switch
        if( expr instanceof Expr.Ident e ) {
            if( !dynamic.get(e.id()) )
                return false;
            var symbol = lookupTypeName(e.name());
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
            transformArgs(callArgs(e));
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
            resolveBlockTypes(e.body());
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
            if( !packages.stream().allMatch(ScriptResolver::isPackageName) )
                return null;
        }
        else {
            if( segments.size() < 2 || Character.isUpperCase(second.charAt(0)) || isNamespaceMember(rootSymbol, second) )
                return null;
        }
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
    private TypeDecl resolveType(TypeRef type, Span span) {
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
            if( decl == null && !isJdkPackage(name) )
                decl = TypeDecl.opaque(name);
        }
        else {
            decl = typeDeclOf(lookupTypeName(name));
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

    private static TypeDecl typeDeclOf(Symbol symbol) {
        if( symbol instanceof Symbol.TopLevel tl )
            return tl.type();
        if( symbol instanceof Symbol.PipelinePart pp )
            return pp.type();
        if( symbol instanceof Symbol.Builtin b )
            return b.type();
        return null;
    }

    /**
     * Find a type by its simple name: a type of the module, a standard type,
     * a default import or included type, a class of a package that Groovy
     * imports by default, or a class of {@code lib/}.
     */
    private Symbol lookupTypeName(String name) {
        for( var symbol : resolver.exports(module).types() ) {
            if( symbol.name().equals(name) )
                return symbol;
        }
        // the class of the script itself, which Groovy names after the file
        if( name.equals(scriptClassName()) )
            return Symbol.Builtin.type(TypeDecl.opaque(name));
        var decl = stdlib.standardType(name);
        if( decl != null )
            return Symbol.Builtin.type(decl);
        decl = stdlib.scriptImport(name);
        if( decl != null )
            return Symbol.Builtin.type(decl);
        for( var symbol : includedTypes ) {
            var type = typeDeclOf(symbol);
            if( type != null && type.name().equals(name) )
                return symbol;
        }
        decl = stdlib.defaultImport(name);
        if( decl != null )
            return Symbol.Builtin.type(decl);
        var groovy = GroovyImports.qualifiedName(name);
        if( groovy != null )
            return Symbol.Builtin.type(TypeDecl.opaque(groovy));
        if( resolver.lib().contains(name) )
            return Symbol.Builtin.type(TypeDecl.opaque(name));
        return null;
    }

    private String scriptClassName() {
        var fileName = module.path().getFileName().toString();
        var dot = fileName.lastIndexOf('.');
        return dot > 0 ? fileName.substring(0, dot) : fileName;
    }

    // -- agent outputs

    /**
     * A typed agent output ({@code name: Type}) is answered by the model under
     * a JSON schema, so it must declare a supported type.
     */
    private void checkAgentOutputs() {
        for( var decl : root.decls() ) {
            if( !(decl instanceof Decl.Agent agent) || agent.prompt() == null || isSeveralOutputs(agent.output()) )
                continue;
            for( var output : outputs(agent.output()) ) {
                if( output instanceof Expr.Ident ident ) {
                    agentOutputWithoutType(ident.name(), ident.span());
                    continue;
                }
                if( !(output instanceof Param p) || !isNamedOutputWithoutValue(p) )
                    continue;
                var name = p.name().text();
                var span = outputTargetSpan(p);
                if( p.type() == null ) {
                    agentOutputWithoutType(name, span);
                    continue;
                }
                var unsupported = unsupportedAgentOutputType(this, p.type(), new HashSet<>());
                if( unsupported != null )
                    report(Diagnostic.of(ErrorCode.E0233, "Agent output `" + name + "` has unsupported " + unsupported, source, span, null)
                        .withHint("supported types are Boolean, Float, Integer, List<E>, Path, String, or a record type"));
            }
        }
    }

    private void agentOutputWithoutType(String name, Span span) {
        report(Diagnostic.of(ErrorCode.E0232, "Agent output `" + name + "` should declare a type", source, span, null)
            .withHint("typed outputs are answered by the model"));
    }

    /**
     * A description of the unsupported part of an agent output type, or null
     * if the type is supported.
     */
    private String unsupportedAgentOutputType(ScriptResolver owner, TypeRef type, Set<TypeDecl> visited) {
        if( !(type instanceof TypeRef.Named named) )
            return "type Object";
        var decl = owner.typeDecls.get(named);
        if( decl != null && "java.util.List".equals(decl.qualifiedName()) ) {
            if( named.args().size() != 1 )
                return "type " + typeName(owner, named);
            var result = unsupportedAgentOutputType(owner, named.args().get(0), visited);
            return result == null || result.startsWith("field ") ? result : "type " + typeName(owner, named);
        }
        if( decl != null && decl.kind() == TypeDecl.Kind.RECORD && decl.node() != null ) {
            if( !visited.add(decl) )
                return null;
            var fields = decl.node() instanceof Decl.RecordType rt ? rt.fields() : ((Decl.Params) decl.node()).params();
            var fieldOwner = owner.resolverOf(decl);
            for( var field : fields ) {
                var result = fieldOwner != null ? unsupportedAgentOutputType(fieldOwner, field.type(), visited) : null;
                if( result != null )
                    return result.startsWith("field ") ? result : "field `" + field.name().text() + "` with " + result;
            }
            return null;
        }
        return decl != null && AGENT_OUTPUT_TYPES.contains(decl.qualifiedName()) && !PRIMITIVE_TYPES.contains(named.name().text())
            ? null
            : "type " + typeName(owner, named);
    }

    /** The resolver of the module that declares a script type. */
    private ScriptResolver resolverOf(TypeDecl decl) {
        for( var m : resolver.graph().modules() ) {
            if( !m.isWellFormed() )
                continue;
            var exports = resolver.exports(m);
            for( var symbol : exports.types() ) {
                if( symbol.type() == decl )
                    return resolver.resolver(m);
            }
            if( decl.node() instanceof Decl.Params && m.root().decls().contains(decl.node()) )
                return resolver.resolver(m);
        }
        return null;
    }

    /** The name of a type as declared, since the display name of e.g. Double is Float. */
    private static String typeName(ScriptResolver owner, TypeRef type) {
        if( !(type instanceof TypeRef.Named named) )
            return "Object";
        var name = named.name().text();
        var decl = owner.typeDecls.get(named);
        var simple = PRIMITIVE_TYPES.contains(name) ? name
            : decl != null ? decl.name()
            : name.substring(name.lastIndexOf('.') + 1);
        if( named.args().isEmpty() )
            return simple;
        var args = named.args().stream().map(arg -> typeName(owner, arg)).collect(Collectors.joining(", "));
        return simple + "<" + args + ">";
    }

    // -- diagnostics

    private int line(Span span) {
        return source.line(span.start());
    }

    /** The span of a token at an offset, as a warning of the former visitors had. */
    private Span tokenSpan(int start, String text) {
        return new Span(start, Math.min(start + text.length(), source.text().length()));
    }

    private void report(Diagnostic d) {
        diagnostics.add(d);
    }

    private void error(ErrorCode code, String message, Span span) {
        report(Diagnostic.of(code, message, source, span, null));
    }

    private void warning(ErrorCode code, String message, Span span) {
        report(Diagnostic.of(code, message, source, span, null));
    }

    private void warning(ErrorCode code, String message, Span span, String hint) {
        report(Diagnostic.of(code, message, source, span, null).withHint(hint));
    }

    private void hint(ErrorCode code, String message, Span span) {
        report(Diagnostic.of(code, message, source, span, null));
    }
}
