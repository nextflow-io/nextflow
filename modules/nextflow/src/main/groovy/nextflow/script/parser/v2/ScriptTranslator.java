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

package nextflow.script.parser.v2;

import java.lang.reflect.Modifier;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashSet;
import java.util.IdentityHashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.function.Function;
import java.util.stream.Collectors;

import nextflow.ast.OpCriteriaVisitor;
import nextflow.ast.TaskCmdXformVisitor;
import nextflow.lang.analysis.ScriptAnalysis;
import nextflow.lang.ast.Arg;
import nextflow.lang.ast.Block;
import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Directive;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Name;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.Section;
import nextflow.lang.ast.TypeRef;
import nextflow.lang.resolve.Module;
import nextflow.lang.resolve.Symbol;
import nextflow.lang.source.Span;
import nextflow.lang.types.Type;
import nextflow.lang.types.TypeDecl;
import nextflow.script.dsl.Nullable;
import nextflow.script.dsl.PipelineParams;
import nextflow.script.types.Record;
import nextflow.script.types.Tuple;
import org.codehaus.groovy.antlr.EnumHelper;
import org.codehaus.groovy.ast.AnnotationNode;
import org.codehaus.groovy.ast.ClassHelper;
import org.codehaus.groovy.ast.ClassNode;
import org.codehaus.groovy.ast.CodeVisitorSupport;
import org.codehaus.groovy.ast.FieldNode;
import org.codehaus.groovy.ast.MethodNode;
import org.codehaus.groovy.ast.ModuleNode;
import org.codehaus.groovy.ast.Parameter;
import org.codehaus.groovy.ast.VariableScope;
import org.codehaus.groovy.ast.expr.ArgumentListExpression;
import org.codehaus.groovy.ast.expr.BinaryExpression;
import org.codehaus.groovy.ast.expr.ClosureExpression;
import org.codehaus.groovy.ast.expr.ConstantExpression;
import org.codehaus.groovy.ast.expr.Expression;
import org.codehaus.groovy.ast.expr.MapEntryExpression;
import org.codehaus.groovy.ast.expr.MapExpression;
import org.codehaus.groovy.ast.expr.MethodCallExpression;
import org.codehaus.groovy.ast.expr.NamedArgumentListExpression;
import org.codehaus.groovy.ast.expr.PropertyExpression;
import org.codehaus.groovy.ast.expr.TupleExpression;
import org.codehaus.groovy.ast.expr.UnaryMinusExpression;
import org.codehaus.groovy.ast.expr.VariableExpression;
import org.codehaus.groovy.ast.stmt.BlockStatement;
import org.codehaus.groovy.ast.stmt.EmptyStatement;
import org.codehaus.groovy.ast.stmt.ExpressionStatement;
import org.codehaus.groovy.ast.stmt.Statement;
import org.codehaus.groovy.control.SourceUnit;
import org.codehaus.groovy.syntax.SyntaxException;
import org.codehaus.groovy.syntax.Token;
import org.codehaus.groovy.syntax.Types;

import static org.codehaus.groovy.ast.expr.VariableExpression.THIS_EXPRESSION;
import static org.codehaus.groovy.ast.tools.GeneralUtils.*;

/**
 * Translate a script, analyzed by nf-lang, into the Groovy AST of a script
 * class that runs on {@link nextflow.script.BaseScript}.
 *
 * <p>Each declaration becomes a statement of the script that defines it at
 * runtime, e.g.:
 *
 * <pre>
 * process FOO { ... }    ->  process('FOO') { ... }        (processV2 if typed)
 * workflow BAR { ... }   ->  workflow('BAR') { ... }
 * workflow { ... }       ->  workflow { ... }
 * include { A } from 'x' ->  include(new IncludeDef(...)).from('x').load0(params)
 * def f(x) { ... }       ->  a method of the script class
 * record R { ... }       ->  a class, and declareType(R)
 * </pre>
 *
 * <p>A process directive whose value references a variable is made lazy
 * (wrapped in a closure), process outputs are split into unstaging
 * directives and values, and the declared types of typed processes,
 * workflows and agents are kept at runtime in hidden classes. Types that
 * only the type checker knows (channels, records, tuples) are stripped
 * ({@link StripTypesVisitor}), and the closures of {@code branch} and
 * {@code multiMap} are rewritten ({@link OpCriteriaVisitor}).
 *
 * <p>Name resolution and the inferred types come from the analysis
 * ({@link Program}): resolved class names, whether a name references a
 * variable, and the inferred type of an unnamed process output.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class ScriptTranslator extends GroovyTranslator {

    private static final List<ClassNode> DEFAULT_IMPORTS = List.of(
        ClassHelper.makeCached(java.nio.file.Path.class),
        ClassHelper.makeCached(nextflow.script.types.Value.class),
        ClassHelper.makeWithoutCaching("nextflow.util.Duration"),
        ClassHelper.makeWithoutCaching("nextflow.util.MemoryUnit"),
        ClassHelper.makeWithoutCaching("nextflow.util.VersionNumber")
    );

    private static final Set<String> RESERVED_NAMES = Set.of("main", "run", "runScript");

    private static final ClassNode NULLABLE = ClassHelper.makeCached(Nullable.class);

    private static final ClassNode PIPELINE_PARAMS = ClassHelper.makeCached(PipelineParams.class);

    private static final ClassNode PARAMS_HELPER = ClassHelper.makeWithoutCaching("nextflow.script.ParamsHelper");

    // process directives that cannot be dynamic
    private static final List<String> NON_DYNAMIC_DIRECTIVES = List.of(
        "executor",
        "label",
        "maxForks",
        "module",
        "pod",
        "publishDir",
        "secret"
    );

    private static final List<String> EMIT_AND_TOPIC = List.of("emit", "topic");

    private final Program program;

    private final Module module;

    private final SourceUnit sourceUnit;

    private final ModuleNode moduleNode;

    private final boolean typed;

    // the classes of type annotations that are nullable
    private final Set<ClassNode> nullableTypes = Collections.newSetFromMap(new IdentityHashMap<>());

    // the variable expressions of names that reference a variable
    private final Set<VariableExpression> variableRefs = Collections.newSetFromMap(new IdentityHashMap<>());

    // the classes of the params blocks of included pipelines, by name
    private final Map<String,RecordNode> includedParams = new LinkedHashMap<>();

    // the declarations after a feature flag that enables static typing
    private final Set<Decl> typedDecls = Collections.newSetFromMap(new IdentityHashMap<>());

    private String packageName;

    private ScriptTranslator(Program program, Module module, SourceUnit sourceUnit) {
        super(module.source(), module.tokens(), program.analysis.resolution(module), program.classResolver);
        this.program = program;
        this.module = module;
        this.sourceUnit = sourceUnit;
        this.moduleNode = new ModuleNode(sourceUnit);
        this.typed = module.root().typed();
        var typing = false;
        for( var decl : module.root().decls() ) {
            if( decl instanceof Decl.FeatureFlag d && "nextflow.enable.types".equals(d.name().text()) && d.value() instanceof Expr.BoolLit b && b.value() )
                typing = true;
            if( typing )
                typedDecls.add(decl);
        }
    }

    /**
     * The scripts of a program, analyzed, and the classes of their record
     * and enum types, which scripts share through includes.
     */
    public static class Program {

        private final ScriptAnalysis analysis;

        private final Function<String,ClassNode> classResolver;

        private final Map<Module,ScriptTranslator> translators = new LinkedHashMap<>();

        // the class of each record and enum type declaration
        private final Map<Node,ClassNode> types = new IdentityHashMap<>();

        /**
         * @param analysis the analysis of the scripts, without errors
         * @param classResolver find a class of the runtime by its qualified name
         */
        public Program(ScriptAnalysis analysis, Function<String,ClassNode> classResolver) {
            this.analysis = analysis;
            this.classResolver = classResolver;
        }

        /**
         * Add a script, which is compiled from the given source unit.
         *
         * @param module
         * @param sourceUnit
         */
        public ScriptTranslator add(Module module, SourceUnit sourceUnit) {
            var result = new ScriptTranslator(this, module, sourceUnit);
            translators.put(module, result);
            return result;
        }

        /**
         * Create the classes of the record and enum types of every script,
         * so that the scripts can be translated in any order.
         */
        public void declareTypes() {
            for( var translator : translators.values() )
                translator.declareTypes();
            for( var translator : translators.values() )
                translator.declareTypeMembers();
        }

        public Collection<ScriptTranslator> translators() {
            return translators.values();
        }
    }

    public ModuleNode moduleNode() {
        return moduleNode;
    }

    public SourceUnit sourceUnit() {
        return sourceUnit;
    }

    /// TYPES

    private void declareTypes() {
        for( var decl : module.root().decls() ) {
            if( decl instanceof Decl.RecordType d )
                program.types.put(d, ast( new RecordNode(d.name().text()), d.span() ));
            else if( decl instanceof Decl.EnumType d )
                program.types.put(d, ast( EnumHelper.makeEnumNode(d.name().text(), Modifier.PUBLIC, ClassNode.EMPTY_ARRAY, null), d.span() ));
        }
    }

    private void declareTypeMembers() {
        for( var decl : module.root().decls() ) {
            if( decl instanceof Decl.RecordType d ) {
                var cn = program.types.get(d);
                for( var field : d.fields() ) {
                    var fn = ast( new FieldNode(field.name().text(), Modifier.PUBLIC, type(field.type()), cn, null), field.span() );
                    cn.addField(fn);
                }
            }
            else if( decl instanceof Decl.EnumType d ) {
                var cn = program.types.get(d);
                for( var constant : d.constants() )
                    ast( EnumHelper.addEnumConstant(cn, constant.name().text(), null), constant.span() );
            }
            else if( decl instanceof Decl.Include d ) {
                for( var entry : d.names() ) {
                    if( resolution.refs().get(entry) instanceof Symbol.PipelinePart p && p.decl() instanceof Decl.Params params )
                        includedParams.put(p.name(), includedParamsType(p, params));
                }
            }
        }
    }

    /**
     * The params block of an included pipeline is a record type, whose
     * fields have the declared types of the params. It is partial, so each
     * field is nullable.
     */
    private RecordNode includedParamsType(Symbol.PipelinePart part, Decl.Params params) {
        var included = program.translators.get(part.module());
        var cn = new RecordNode(part.name());
        cn.addAnnotation(new AnnotationNode(PIPELINE_PARAMS));
        for( var param : params.params() ) {
            var type = included.type(param.type());
            if( !isNullable(param.type()) ) {
                var generics = type.getGenericsTypes();
                type = type.getPlainNodeReference();
                type.setGenericsTypes(generics);
            }
            var fn = new FieldNode(param.name().text(), Modifier.PUBLIC, type, cn, null);
            fn.addAnnotation(NULLABLE);
            cn.addField(fn);
        }
        return cn;
    }

    @Override
    protected ClassNode classNode(TypeDecl decl) {
        var node = decl.node();
        if( node instanceof Decl.RecordType || node instanceof Decl.EnumType )
            return program.types.get(node);
        if( node instanceof Decl.Params )
            return includedParams.get(decl.name());
        // a channel is a queue channel or a value channel in an untyped script
        if( decl.javaClass() == nextflow.script.types.Channel.class && !typed )
            return super.classNode(TypeDecl.opaque("nextflow.Channel"));
        return super.classNode(decl);
    }

    @Override
    protected ClassNode type(TypeRef type) {
        return type(type, true);
    }

    @Override
    protected ClassNode classType(TypeRef type) {
        return type(type, false);
    }

    /**
     * A type annotation, positioned at the whole type, including its
     * type arguments and {@code ?}.
     */
    private ClassNode type(TypeRef type, boolean allowProxy) {
        if( type == null )
            return ClassHelper.dynamicType();
        var named = (TypeRef.Named) type;
        var name = named.name().text();
        if( isPrimitive(name) && named.args().isEmpty() && !named.nullable() )
            return ast( ClassHelper.make(name).getPlainNodeReference(false), named.name().span() );
        var result = qualifiedClassName(named, allowProxy);
        if( !named.args().isEmpty() )
            result.setGenericsTypes( typeArguments(named.args()) );
        if( named.nullable() )
            nullableTypes.add(result);
        return ast( result, named.span() );
    }

    @Override
    protected ClassNode parameterType(Param p) {
        if( p.type() == null || p.legacyType() )
            return ClassHelper.dynamicType();
        return type(p.type());
    }

    private boolean isNullable(ClassNode type) {
        return nullableTypes.contains(type);
    }

    private static boolean isNullable(TypeRef type) {
        return type instanceof TypeRef.Named n && n.nullable();
    }

    /// EXPRESSIONS

    @Override
    protected Expression assignment(Expression target, Token op, Expression value) {
        return op != null ? binX(target, op, value) : assignX(target, value);
    }

    /**
     * A name that references a variable is recorded, so that a process
     * directive whose value references a variable is made lazy.
     */
    @Override
    protected Expression expression(Expr expr) {
        var result = super.expression(expr);
        if( expr instanceof Expr.Ident i && result instanceof VariableExpression ve && isVariable(resolution.refs().get(i)) )
            variableRefs.add(ve);
        return result;
    }

    private static boolean isVariable(Symbol symbol) {
        if( symbol == null )
            return false;
        if( symbol instanceof Symbol.Builtin b )
            return b.type() == null;
        if( symbol instanceof Symbol.TopLevel t )
            return t.type() == null;
        return true;
    }

    /// SCRIPT

    /**
     * Translate the script into its module.
     */
    public void translate() {
        var root = module.root();
        for( var decl : root.decls() ) {
            if( decl instanceof Decl.RecordType || decl instanceof Decl.EnumType )
                moduleNode.addClass(program.types.get(decl));
        }
        // required to produce a valid script class
        moduleNode.addStatement(EmptyStatement.INSTANCE);
        moduleNode.setDescription(sourceUnit.getName());
        var scriptClass = moduleNode.getClasses().get(0);
        packageName = scriptClass.getNameWithoutPackage();

        for( var type : DEFAULT_IMPORTS )
            moduleNode.addImport(type.getNameWithoutPackage(), type);
        moduleNode.addStaticStarImport(null, ClassHelper.makeWithoutCaching("nextflow.Nextflow"));
        var channelNamespace = typed
            ? ClassHelper.makeWithoutCaching("nextflow.dataflow.ChannelNamespace")
            : ClassHelper.makeWithoutCaching("nextflow.Channel");
        moduleNode.addImport("channel", channelNamespace);

        if( typed )
            moduleNode.addStatement(stmt(callThisX("enableTyping", new ArgumentListExpression())));

        for( var decl : declarations() )
            declaration(decl);

        new StripTypesVisitor(sourceUnit, moduleNode).visitClass(scriptClass);
        new OpCriteriaVisitor(sourceUnit).visitClass(scriptClass);
    }

    /**
     * The declarations of the script in the order of their lines. Two
     * declarations on the same line are in the order: feature flags,
     * includes, params, entry workflow, output block, workflows, processes,
     * agents, functions, types. The statements of a script without
     * declarations are its entry workflow, which comes first.
     */
    private List<Decl> declarations() {
        var decls = module.root().decls();
        var hasDeclarations = decls.stream().anyMatch(d -> !(d instanceof Decl.Snippet || d instanceof Decl.Error));
        var result = new ArrayList<Decl>();
        for( var rank = 0; rank < 11; rank++ ) {
            for( var decl : decls ) {
                if( declarationRank(decl, hasDeclarations) == rank )
                    result.add(decl);
            }
        }
        result.sort(Comparator.comparingInt(decl -> decl instanceof Decl.Snippet ? -1 : line(decl.span().start())));
        return result;
    }

    private int declarationRank(Decl decl, boolean hasDeclarations) {
        // TODO(java21): pattern switch
        if( decl instanceof Decl.FeatureFlag ) return 0;
        if( decl instanceof Decl.Include ) return 1;
        if( decl instanceof Decl.Params ) return 2;
        // a legacy param in a typed script is reported and dropped
        if( decl instanceof Decl.LegacyParam ) return typedDecls.contains(decl) ? -1 : 3;
        if( decl instanceof Decl.UnnamedWorkflow ) return 4;
        if( decl instanceof Decl.Snippet ) return hasDeclarations ? -1 : 4;
        if( decl instanceof Decl.Output ) return 5;
        if( decl instanceof Decl.Workflow ) return 6;
        if( decl instanceof Decl.Process ) return 7;
        if( decl instanceof Decl.Agent ) return 8;
        if( decl instanceof Decl.Function ) return 9;
        if( decl instanceof Decl.RecordType || decl instanceof Decl.EnumType ) return 10;
        return -1;
    }

    private void declaration(Decl decl) {
        // TODO(java21): pattern switch
        if( decl instanceof Decl.FeatureFlag d )
            featureFlag(d);
        else if( decl instanceof Decl.Include d )
            include(d);
        else if( decl instanceof Decl.Params d )
            params(d);
        else if( decl instanceof Decl.LegacyParam d )
            moduleNode.addStatement(stmt(assignX(expression(d.target()), expression(d.value()))));
        else if( decl instanceof Decl.UnnamedWorkflow d )
            moduleNode.addStatement(entryWorkflow(d));
        else if( decl instanceof Decl.Snippet d )
            moduleNode.addStatement(snippet(d));
        else if( decl instanceof Decl.Output d )
            outputs(d);
        else if( decl instanceof Decl.Workflow d )
            moduleNode.addStatement(workflow(d));
        else if( decl instanceof Decl.Process d )
            moduleNode.addStatement(process(d));
        else if( decl instanceof Decl.Agent d )
            moduleNode.addStatement(agent(d));
        else if( decl instanceof Decl.Function d )
            function(d);
        else if( decl instanceof Decl.RecordType d )
            record(d);
        else if( decl instanceof Decl.EnumType d )
            moduleNode.addStatement(stmt(callThisX("declareType", args(classX(program.types.get(d))))));
    }

    private void checkReservedName(String name, Span span, String typeLabel) {
        if( RESERVED_NAMES.contains(name) )
            syntaxError("`" + name + "` is not allowed as a " + typeLabel + " name because it is reserved for internal use", span);
    }

    private void syntaxError(String message, Span span) {
        sourceUnit.addError(new SyntaxException(message, line(span.start()), column(span.start()), line(span.end()), column(span.end())));
    }

    /// FEATURE FLAGS, INCLUDES, PARAMS

    /**
     * A feature flag is an assignment, e.g. {@code nextflow.enable.strict = true}.
     * Static typing is enabled per script instead ({@code enableTyping()}).
     */
    private void featureFlag(Decl.FeatureFlag d) {
        var name = d.name().text();
        var value = expression(d.value());
        if( "nextflow.enable.types".equals(name) )
            return;
        var names = name.split("\\.");
        Expression target = varX(names[0]);
        for( int i = 1; i < names.length; i++ )
            target = propX(target, names[i]);
        moduleNode.addStatement(stmt(assignX(target, value)));
    }

    /**
     * An included params block is only a type: it is added to this script
     * so that it is compiled, and it is not included at runtime. The type
     * is qualified by the including script, so that two scripts can include
     * the same block.
     */
    private void include(Decl.Include d) {
        var source = ast( string(d.source().span()), d.source().span() );
        var entries = new ArrayList<Expression>();
        for( var entry : d.names() ) {
            if( resolution.refs().get(entry) instanceof Symbol.PipelinePart p && p.decl() instanceof Decl.Params ) {
                var cn = includedParams.get(p.name());
                cn.setName(packageName + "." + cn.getName());
                moduleNode.addClass(cn);
                continue;
            }
            var name = constX(entry.name().text());
            entries.add(entry.alias() != null
                ? ctorX(ClassHelper.makeWithoutCaching("nextflow.script.IncludeDef.Module"), args(name, constX(entry.alias().text())))
                : ctorX(ClassHelper.makeWithoutCaching("nextflow.script.IncludeDef.Module"), args(name)));
        }
        if( entries.isEmpty() )
            return;
        var include = callThisX("include", args(ctorX(ClassHelper.makeWithoutCaching("nextflow.script.IncludeDef"), args(listX(entries)))));
        var from = callX(include, "from", args(source));
        moduleNode.addStatement(stmt(callX(from, "load0", args(varX("params")))));
    }

    /**
     * The params block declares each param at runtime. Its types are kept
     * in a hidden record class, whose field initializers are the default
     * values as written (without the rewrites of comparisons and GStrings).
     */
    private void params(Decl.Params d) {
        var paramsType = new RecordNode(packageName + ".__Params");
        var statements = new ArrayList<Statement>();
        for( var p : d.params() ) {
            var name = p.name().text();
            var type = type(p.type());
            var initial = p.value() != null ? expressionWithoutRewrites(p.value()) : null;
            paramsType.addField(new FieldNode(name, Modifier.PUBLIC, type, paramsType, initial));
            var optional = isNullable(type);
            var arguments = initial != null
                ? args(constX(name), constX(optional), expression(p.value()))
                : args(constX(name), constX(optional));
            statements.add(stmt(callThisX("declare", arguments)));
        }
        moduleNode.addClass(paramsType);
        var closure = closureX(block(new VariableScope(), statements));
        moduleNode.addStatement(stmt(callThisX("params", args(classX(paramsType), closure))));
    }

    /// WORKFLOWS

    private Statement workflow(Decl.Workflow d) {
        var name = d.name().text();
        checkReservedName(name, d.span(), "workflow");
        var takes = new ArrayList<Take>();
        if( d.take() != null ) {
            for( var p : d.take().params() )
                takes.add(new Take(p.name().text(), type(p.type())));
        }
        var main = mainBlock(d.main());
        Statement emits = EmptyStatement.INSTANCE;
        if( d.emit() != null )
            emits = emits(d.emit(), main);
        return workflowDef(name, takes, main, emits);
    }

    private Statement entryWorkflow(Decl.UnnamedWorkflow d) {
        var main = mainBlock(d.main());
        if( d.publish() != null ) {
            for( var p : d.publish().outputs() ) {
                // a publish statement is a named output with a value
                var target = ast( varX(p.name().text(), type(p.type())), outputTargetSpan(p) );
                var value = expression(p.value());
                ast( assignment(target, null, value), p.span() );
                var es = (ExpressionStatement) ast( stmt(callThisX("_publish_", args(constX(target.getName()), value))), p.span() );
                main.addStatement(es);
            }
        }
        if( d.onComplete() != null )
            workflowHandler(sectionBlock(d.onComplete().body()), "setOnComplete", main);
        if( d.onError() != null )
            workflowHandler(sectionBlock(d.onError().body()), "setOnError", main);
        var takes = new ArrayList<Take>();
        if( hasParamsBlock() ) {
            // the entry workflow of a pipeline takes the params, so that
            // the pipeline can be called like a named workflow
            takes.add(new Take("params", ClassHelper.dynamicType()));
            var params = varX("params");
            var stmt = assignS(params, callX(PARAMS_HELPER, "resolveArguments", args(varX("this"), params)));
            main.getStatements().add(0, stmt);
        }
        return workflowDef(null, takes, main, EmptyStatement.INSTANCE);
    }

    private boolean hasParamsBlock() {
        return module.root().decls().stream().anyMatch(d -> d instanceof Decl.Params);
    }

    private Statement snippet(Decl.Snippet d) {
        var stmts = d.body().stmts();
        var statements = stmts.stream().map(this::statement).collect(Collectors.toCollection(ArrayList::new));
        var main = ast( block(new VariableScope(), statements), statements.get(0), statements.get(statements.size() - 1) );
        return workflowDef(null, List.of(), main, EmptyStatement.INSTANCE);
    }

    private record Take(String name, ClassNode type) {}

    private BlockStatement mainBlock(Section.Main main) {
        if( main.body().stmts().isEmpty() )
            return new BlockStatement();
        return sectionBlock(main.body());
    }

    /**
     * The emits of a workflow. An emit with a value is assigned in the
     * main block, then emitted there and again after the workflow body.
     */
    private Statement emits(Section.Emit emit, BlockStatement main) {
        // TODO(java21): pattern switch
        if( emit instanceof Section.EmitValue s ) {
            var value = s.value();
            ExpressionStatement es;
            if( value instanceof Expr.Ident i ) {
                es = (ExpressionStatement) ast( stmt(variable(i.name(), i.span())), i.span() );
                var optional = isNullable(bareOutputType(i, ClassHelper.dynamicType()));
                es.setExpression(callThisX("_emit_", args(constX(i.name()), constX(optional))));
            }
            else {
                es = (ExpressionStatement) ast( stmt(expressionStatement(value)), value.span() );
                var target = varX("$out");
                main.addStatement(assignS(target, es.getExpression()));
                es.setExpression(callThisX("_emit_", args(constX(target.getName()))));
                main.addStatement(es);
            }
            return ast( block(null, List.of(es)), value.span() );
        }
        var outputs = ((Section.EmitNamed) emit).outputs();
        if( outputs.isEmpty() )
            return ast( block(null, List.of()), emit.span() );
        var statements = new ArrayList<Statement>();
        for( var p : outputs ) {
            var target = ast( varX(p.name().text(), type(p.type())), outputTargetSpan(p) );
            var optional = isNullable(target.getType());
            ExpressionStatement es;
            if( isBareOutput(p) ) {
                optional = isNullable(bareOutputType((Expr.Ident) p.value(), target.getType()));
                es = (ExpressionStatement) ast( stmt(target), p.span() );
            }
            else {
                var assign = ast( assignment(target, null, expression(p.value())), p.span() );
                es = (ExpressionStatement) ast( stmt(assign), p.span() );
                main.addStatement(assignS(target, assign));
                main.addStatement(es);
            }
            es.setExpression(callThisX("_emit_", args(constX(target.getName()), constX(optional))));
            statements.add(es);
        }
        var span = new Span(outputs.get(0).span().start(), outputs.get(outputs.size() - 1).span().end());
        return ast( block(null, statements), span );
    }

    private void workflowHandler(BlockStatement code, String name, BlockStatement main) {
        main.addStatement(stmt(callX(varX("workflow"), name, args(closureX(null, code)))));
    }

    private Statement workflowDef(String name, List<Take> takes, BlockStatement main, Statement emits) {
        var bodyDef = stmt(ctorX(
            ClassHelper.makeWithoutCaching("nextflow.script.BodyDef"),
            args(
                closureX(null, main),
                constX(null),
                constX("workflow")
            )
        ));
        var closure = closureX(null, block(new VariableScope(), List.of(
            workflowTakes(takes, name),
            emits,
            bodyDef
        )));
        var arguments = name == null
            ? args(closure)
            : args(constX(name), closure);
        return stmt(callThisX("workflow", arguments));
    }

    /**
     * The declared type of each workflow take is kept at runtime in a field
     * of a hidden class, so that e.g. the element type of a
     * {@code Channel<Sample>} input is available (see also {@link StripTypesVisitor}).
     */
    private Statement workflowTakes(List<Take> takes, String workflowName) {
        if( takes.isEmpty() )
            return block(null, List.of());
        var takesType = new RecordNode(packageName + "." + "__Takes" + (workflowName != null ? "_" + workflowName : ""));
        for( var take : takes )
            takesType.addField(new FieldNode(take.name(), Modifier.PUBLIC, take.type(), takesType, null));
        moduleNode.addClass(takesType);
        var statements = takes.stream()
            .map(take -> (Statement) stmt(callThisX("_take_", args(constX(take.name()), classX(takesType), constX(isNullable(take.type()))))))
            .toList();
        return block(null, statements);
    }

    /// OUTPUT BLOCK

    private void outputs(Decl.Output d) {
        var statements = new ArrayList<Statement>();
        for( var output : d.outputs() ) {
            var body = blockStatements(output.body());
            new PublishDslVisitor().visit(body);
            statements.add(stmt(callThisX("declare", args(constX(output.name().text()), closureX(null, body)))));
        }
        var closure = closureX(null, block(new VariableScope(), statements));
        moduleNode.addStatement(stmt(callThisX("output", args(closure))));
    }

    /**
     * Rewrite the publish statements in the dynamic path of a workflow
     * output, e.g. {@code sample.foo >> 'foo/'} becomes
     * {@code publish(sample.foo, 'foo/')}.
     */
    private class PublishDslVisitor extends CodeVisitorSupport {

        private boolean hasPublishStatements;

        private boolean hasNonPublishStatements;

        @Override
        public void visitMethodCallExpression(MethodCallExpression node) {
            if( "path".equals(node.getMethodAsString()) )
                visitPathDirective(node);
        }

        private void visitPathDirective(MethodCallExpression node) {
            var code = asDslBlock(node, 1);
            if( code == null )
                return;
            for( var stmt : code.getStatements() ) {
                if( visitPublishStatement(stmt) )
                    hasPublishStatements = true;
                else
                    hasNonPublishStatements = true;
            }
            if( hasPublishStatements && hasNonPublishStatements )
                sourceUnit.addError(new SyntaxException("Publish statements cannot be mixed with other statements in a dynamic publish path", node));
        }

        private boolean visitPublishStatement(Statement node) {
            if( !(node instanceof ExpressionStatement es) )
                return false;
            if( !(es.getExpression() instanceof BinaryExpression be) )
                return false;
            if( be.getOperation().getType() != Types.RIGHT_SHIFT )
                return false;
            es.setExpression(callThisX("publish", args(be.getLeftExpression(), be.getRightExpression())));
            return true;
        }
    }

    /// PROCESSES

    private Statement process(Decl.Process d) {
        // a process without a body is reported by the parser
        if( d.body() == null )
            throw new IllegalStateException("Missing process script body");
        var name = d.name().text();
        checkReservedName(name, d.span(), "process");
        // a process is typed if static typing is enabled before it
        return typedDecls.contains(d)
            ? processV2(name, d)
            : processV1(name, d, d.body());
    }

    private Statement processV1(String name, Decl.Process d, Section.Body body) {
        var directives = directives(d.directives());
        for( var call : asDirectives(directives) ) {
            // directives that can't be dynamic, with several arguments or
            // with a closure are not made lazy
            if( NON_DYNAMIC_DIRECTIVES.contains(call.getMethodAsString()) )
                continue;
            var arguments = asMethodCallArguments(call);
            if( arguments.size() != 1 || arguments.get(0) instanceof ClosureExpression )
                continue;
            arguments.set(0, transformToLazy(arguments.get(0)));
        }

        Statement inputs = EmptyStatement.INSTANCE;
        if( d.input() instanceof Section.LegacyInput s ) {
            inputs = ast( block(null, s.inputs().stream().map(this::directive).toList()), s.span() );
            for( var call : asDirectives(inputs) ) {
                var qualifier = call.getMethodAsString();
                varToConstX(call.getArguments(), "tuple".equals(qualifier), "each".equals(qualifier));
                call.setMethod(constX("_in_" + qualifier));
            }
        }

        Statement outputs = EmptyStatement.INSTANCE;
        if( d.output() instanceof Section.OutputLegacy s ) {
            outputs = ast( block(null, s.outputs().stream().map(this::directive).toList()), s.span() );
            for( var call : asDirectives(outputs) ) {
                var qualifier = call.getMethodAsString();
                varToConstX(call.getArguments(), "tuple".equals(qualifier), false);
                call.setMethod(constX("_out_" + qualifier));
                outputEmitAndTopic(call);
            }
        }

        var when = whenCondition(d);
        var type = bodyType(body);
        Statement exec = sectionBlock(body.body());
        var stub = stubBlock(d);
        if( "script".equals(type) )
            exec.visit(new TaskCmdXformVisitor(sourceUnit));
        stub.visit(new TaskCmdXformVisitor(sourceUnit));

        var closure = closureX(null, block(new VariableScope(), List.of(
            directives,
            inputs,
            outputs,
            processWhen(when),
            processStub(stub),
            stmt(ctorX(
                ClassHelper.makeWithoutCaching("nextflow.script.BodyDef"),
                args(
                    closureX(null, exec),
                    constX(getSourceText(exec)),
                    constX(type),
                    getVariableRefs(exec)
                )
            ))
        )));
        return stmt(callThisX("process", args(constX(name), closure)));
    }

    private void outputEmitAndTopic(MethodCallExpression output) {
        var namedArgs = asNamedArgs(output);
        for( int i = 0; i < namedArgs.size(); i++ ) {
            var entry = namedArgs.get(i);
            if( entry.getKeyExpression() instanceof ConstantExpression key
                    && entry.getValueExpression() instanceof VariableExpression value
                    && EMIT_AND_TOPIC.contains(key.getText()) )
                namedArgs.set(i, entryX(key, constX(value.getText())));
        }
    }

    private Expression varToConstX(Expression node, boolean withinTuple, boolean withinEach) {
        if( node instanceof TupleExpression te ) {
            var arguments = te.getExpressions();
            for( int i = 0; i < arguments.size(); i++ )
                arguments.set(i, varToConstX(arguments.get(i), withinTuple, withinEach));
            return te;
        }

        if( node instanceof VariableExpression ve ) {
            var name = ve.getName();
            if( "stdin".equals(name) && withinTuple )
                return createX("nextflow.script.TokenStdinCall");
            if( "stdout".equals(name) && withinTuple )
                return createX("nextflow.script.TokenStdoutCall");
            return createX("nextflow.script.TokenVar", constX(name));
        }

        if( node instanceof MethodCallExpression mce ) {
            var name = mce.getMethodAsString();
            var arguments = mce.getArguments();
            if( "env".equals(name) && withinTuple )
                return createX("nextflow.script.TokenEnvCall", (TupleExpression) varToStrX(arguments));
            if( "eval".equals(name) && withinTuple )
                return createX("nextflow.script.TokenEvalCall", (TupleExpression) varToStrX(arguments));
            if( "file".equals(name) && (withinTuple || withinEach) )
                return createX("nextflow.script.TokenFileCall", (TupleExpression) varToConstX(arguments, withinTuple, withinEach));
            if( "path".equals(name) && (withinTuple || withinEach) )
                return createX("nextflow.script.TokenPathCall", (TupleExpression) varToConstX(arguments, withinTuple, withinEach));
            if( "val".equals(name) && withinTuple )
                return createX("nextflow.script.TokenValCall", (TupleExpression) varToStrX(arguments));
        }

        return transformToLazy(node);
    }

    private Expression varToStrX(Expression node) {
        if( node instanceof TupleExpression te ) {
            var arguments = te.getExpressions();
            for( int i = 0; i < arguments.size(); i++ )
                arguments.set(i, varToStrX(arguments.get(i)));
            return te;
        }
        if( node instanceof VariableExpression ve )
            return createX("nextflow.script.TokenVar", constX(ve.getName()));
        return transformToLazy(node);
    }

    private Statement processV2(String name, Decl.Process d) {
        var directives = directives(d.directives());
        for( var call : asDirectives(directives) ) {
            var arguments = asMethodCallArguments(call);
            if( arguments.size() != 1 || arguments.get(0) instanceof ClosureExpression )
                continue;
            arguments.set(0, transformToLazy(arguments.get(0)));
        }

        var inputs = d.input() instanceof Section.Input s ? processInputs(s.inputs()) : List.<ProcessInput>of();

        Statement stagerBlock = d.stage() != null
            ? ast( block(null, d.stage().calls().stream().map(this::directive).toList()), d.stage().span() )
            : EmptyStatement.INSTANCE;
        for( var call : asDirectives(stagerBlock) ) {
            var arguments = asMethodCallArguments(call).stream()
                .map(this::transformToLazy)
                .toList();
            call.setArguments(args(arguments));
        }
        var stagers = stagerBlock instanceof BlockStatement block ? block : new BlockStatement();
        for( var input : flatInputs(inputs) )
            ImplicitStagers.visitInputType(input.type(), varX(input.name()), stagers);

        var outputs = processOutputs(d.output());
        var topics = new ArrayList<BinaryExpression>();
        if( d.topic() != null ) {
            for( var t : d.topic().topics() )
                topics.add((BinaryExpression) expression(t));
        }
        var unstagers = new BlockStatement();
        var unstageVisitor = new ProcessUnstageVisitor(unstagers, false);
        for( var output : outputs )
            output.value().visit(unstageVisitor);
        for( var topic : topics )
            topic.visit(unstageVisitor);

        var when = whenCondition(d);
        var body = d.body();
        var type = bodyType(body);
        Statement exec = sectionBlock(body.body());
        var stub = stubBlock(d);
        if( "script".equals(type) )
            exec.visit(new TaskCmdXformVisitor(sourceUnit));
        stub.visit(new TaskCmdXformVisitor(sourceUnit));

        var topicStatements = topics.stream()
            .map(be -> (Statement) stmt(callThisX("_topic_", args(closureX(stmt(be.getLeftExpression())), be.getRightExpression()))))
            .toList();

        var closure = closureX(block(new VariableScope(), List.of(
            directives,
            stagers,
            unstagers,
            processInputStatements(inputs),
            processOutputStatements(outputs),
            block(null, topicStatements),
            processWhen(when),
            processStub(stub),
            stmt(ctorX(
                ClassHelper.makeWithoutCaching("nextflow.script.BodyDef"),
                args(
                    closureX(exec),
                    constX(getSourceText(exec)),
                    constX(type),
                    getVariableRefs(exec)
                )
            ))
        )));
        return stmt(callThisX("processV2", args(constX(name), closure)));
    }

    private static String bodyType(Section.Body body) {
        return body instanceof Section.Exec ? "exec" : body instanceof Section.Shell ? "shell" : "script";
    }

    /**
     * A typed input: a name with a type, or a destructured record or
     * tuple (whose type is {@code Record} or {@code Tuple}).
     */
    private record ProcessInput(String name, ClassNode type, List<ProcessInput> components) {}

    private List<ProcessInput> processInputs(List<Section.InputDecl> inputs) {
        var result = new ArrayList<ProcessInput>();
        for( var input : inputs ) {
            if( input instanceof Section.Destructure d ) {
                var components = d.fields().stream()
                    .map(f -> new ProcessInput(f.name().text(), type(f.type()), null))
                    .toList();
                var type = d.kind() == Section.DestructureKind.RECORD ? Record.class : Tuple.class;
                result.add(new ProcessInput("", new ClassNode(type), components));
            }
            else {
                var p = (Param) input;
                result.add(new ProcessInput(p.name().text(), type(p.type()), null));
            }
        }
        return result;
    }

    private static List<ProcessInput> flatInputs(List<ProcessInput> inputs) {
        var result = new ArrayList<ProcessInput>();
        for( var input : inputs ) {
            if( input.components() != null )
                result.addAll(input.components());
            else
                result.add(input);
        }
        return result;
    }

    private Statement processInputStatements(List<ProcessInput> inputs) {
        var statements = inputs.stream()
            .map(input -> {
                if( input.components() != null ) {
                    var components = input.components().stream()
                        .map(this::processInputCtor)
                        .toList();
                    return (Statement) stmt(callThisX("_input_", args(listX(components), classX(input.type()))));
                }
                return (Statement) stmt(callThisX("_input_", args(constX(input.name()), classX(input.type()), constX(isNullable(input.type())))));
            })
            .toList();
        return block(null, statements);
    }

    private Expression processInputCtor(ProcessInput input) {
        return createX(
            "nextflow.script.params.v2.ProcessInput",
            constX(input.name()),
            classX(input.type()),
            constX(isNullable(input.type()))
        );
    }

    /**
     * A typed output: a name with a type and a value, or a value without
     * a name, whose type is inferred.
     *
     * @param name the name, or null
     * @param type the declared type of a named output
     * @param value the value
     * @param bare whether the output is a bare name, whose value is the name
     * @param source the value as written, for an output without a name
     */
    private record ProcessOutput(String name, ClassNode type, Expression value, boolean bare, Expr source) {}

    private List<ProcessOutput> processOutputs(Section.Output output) {
        var result = new ArrayList<ProcessOutput>();
        // TODO(java21): pattern switch
        if( output instanceof Section.OutputValue s ) {
            result.add(outputValue(s.value()));
        }
        else if( output instanceof Section.OutputNamed s ) {
            for( var p : s.outputs() )
                result.add(namedOutput(p));
        }
        return result;
    }

    /**
     * An output that is a bare name, or an expression.
     */
    private ProcessOutput outputValue(Expr value) {
        if( value instanceof Expr.Ident i ) {
            var target = variable(i.name(), i.span());
            return new ProcessOutput(i.name(), bareOutputType(i, target.getType()), target, true, null);
        }
        return new ProcessOutput(null, null, expressionStatement(value), false, value);
    }

    /**
     * A named output: {@code name: Type = value}, or a bare name (whose
     * value is the name itself).
     */
    private ProcessOutput namedOutput(Param p) {
        var target = ast( varX(p.name().text(), type(p.type())), outputTargetSpan(p) );
        if( isBareOutput(p) )
            return new ProcessOutput(target.getName(), bareOutputType((Expr.Ident) p.value(), target.getType()), target, true, null);
        var value = expression(p.value());
        ast( assignment(target, null, value), p.span() );
        return new ProcessOutput(target.getName(), target.getType(), value, false, null);
    }

    /**
     * The type of an output that is a bare name: its declared type, or else
     * the declared type of the variable that it names.
     */
    private ClassNode bareOutputType(Expr.Ident ident, ClassNode declared) {
        if( !ClassHelper.isDynamicTyped(declared) )
            return declared;
        if( resolution.refs().get(ident) instanceof Symbol.Local l && l.binder() instanceof Param p && p.type() != null && !p.legacyType() )
            return type(p.type());
        return declared;
    }

    private static Span outputTargetSpan(Param p) {
        return p.type() != null ? new Span(p.span().start(), p.type().span().end()) : p.name().span();
    }

    private static boolean isBareOutput(Param p) {
        return p.value() instanceof Expr.Ident i && i.span().equals(p.name().span());
    }

    private Statement processOutputStatements(List<ProcessOutput> outputs) {
        var statements = outputs.stream()
            .map(output -> {
                if( output.name() != null )
                    return (Statement) stmt(callThisX("_output_", args(constX(output.name()), classX(output.type()), closureX(stmt(output.value())))));
                return (Statement) stmt(callThisX("_output_", args(constX("$out"), classX(outputType(output.source())), closureX(stmt(output.value())))));
            })
            .toList();
        return block(null, statements);
    }

    /**
     * The type of an output without a name, such as a bare {@code stdout()}.
     * It has no type annotation, so the type inferred by the type checker is
     * kept at runtime, or the dynamic type if none can be inferred.
     */
    private ClassNode outputType(Expr output) {
        var type = program.analysis.typeOf(module, output);
        var result = runtimeClass(type);
        return result != null ? result.getPlainNodeReference() : ClassHelper.dynamicType();
    }

    /**
     * The runtime class of an inferred type, or null.
     */
    private ClassNode runtimeClass(Type type) {
        // TODO(java21): pattern switch
        if( type instanceof Type.ClassType ct ) {
            var decl = ct.decl();
            var c = decl.javaClass();
            if( c != null && STANDARD_CLASSES.containsKey(c) )
                return ClassHelper.make(STANDARD_CLASSES.get(c));
            return classNode(decl);
        }
        if( type instanceof Type.RecordType )
            return ClassHelper.make(Record.class);
        if( type instanceof Type.TupleType )
            return ClassHelper.make(Tuple.class);
        if( type instanceof Type.FunctionType )
            return ClassHelper.CLOSURE_TYPE;
        return null;
    }

    // the classes that the standard types of the type checker stand for
    private static final Map<Class<?>,Class<?>> STANDARD_CLASSES = Map.ofEntries(
        Map.entry(nextflow.script.types.shim.Bag.class, nextflow.script.types.Bag.class),
        Map.entry(nextflow.script.types.shim.Duration.class, nextflow.script.types.Duration.class),
        Map.entry(nextflow.script.types.shim.Float.class, Float.class),
        Map.entry(nextflow.script.types.shim.Integer.class, Integer.class),
        Map.entry(nextflow.script.types.shim.Iterable.class, Iterable.class),
        Map.entry(nextflow.script.types.shim.List.class, List.class),
        Map.entry(nextflow.script.types.shim.Map.class, Map.class),
        Map.entry(nextflow.script.types.shim.Map.Entry.class, Map.Entry.class),
        Map.entry(nextflow.script.types.shim.MemoryUnit.class, nextflow.script.types.MemoryUnit.class),
        Map.entry(nextflow.script.types.shim.Path.class, java.nio.file.Path.class),
        Map.entry(nextflow.script.types.shim.Set.class, Set.class),
        Map.entry(nextflow.script.types.shim.String.class, String.class)
    );

    /**
     * Lower the unstaging directives in an output: {@code env(name)},
     * {@code eval(cmd)}, {@code file(pattern)} and {@code files(pattern)}
     * are collected from the task environment after the task script. An
     * agent output means what a process output means, but an agent has no
     * task script, so only files are lowered for it.
     */
    private static class ProcessUnstageVisitor extends CodeVisitorSupport {

        private int evalCount = 0;

        private int pathCount = 0;

        private final BlockStatement unstagers;

        private final boolean filesOnly;

        ProcessUnstageVisitor(BlockStatement unstagers, boolean filesOnly) {
            this.unstagers = unstagers;
            this.filesOnly = filesOnly;
        }

        @Override
        public void visitMethodCallExpression(MethodCallExpression node) {
            extractUnstageDirective(node);
            super.visitMethodCallExpression(node);
        }

        private void extractUnstageDirective(MethodCallExpression node) {
            if( !node.isImplicitThis() )
                return;

            var name = node.getMethodAsString();
            var arguments = asMethodCallArguments(node);

            // env(<name>)
            // emit: _unstage_env(<name>)
            if( !filesOnly && "env".equals(name) && arguments.size() == 1 ) {
                var key = arguments.get(0);
                unstagers.addStatement(stmt(callThisX("_unstage_env", args(key))));
                // rename to _env() to prevent dispatch to equivalent ScriptDsl function
                node.setMethod(constX("_" + name));
            }

            // eval(<cmd>) -> eval(<key>)
            // emit: _unstage_eval(<key>, { <cmd> })
            if( !filesOnly && "eval".equals(name) && arguments.size() == 1 ) {
                var key = constX("nxf_out_eval_" + (evalCount++));
                var cmd = arguments.get(0);
                unstagers.addStatement(stmt(callThisX("_unstage_eval", args(key, closureX(stmt(cmd))))));
                node.setArguments(args(key));
            }

            // file(<opts>, <pattern>) -> file(<opts>, <key>)
            // files(<opts>, <pattern>) -> files(<opts>, <key>)
            // emit: _unstage_files(<key>, { <pattern> })
            if( "file".equals(name) || "files".equals(name) ) {
                Expression opts;
                Expression pattern;
                if( arguments.size() == 1 ) {
                    opts = new MapExpression();
                    pattern = arguments.get(0);
                }
                else if( arguments.size() == 2 ) {
                    opts = arguments.get(0);
                    pattern = arguments.get(1);
                }
                else {
                    return;
                }
                var key = constX("$path" + (pathCount++));
                unstagers.addStatement(stmt(callThisX("_unstage_files", args(key, closureX(stmt(pattern))))));
                // rename to _file() or _files() to prevent dispatch to equivalent ScriptDsl functions
                node.setMethod(constX("_" + name));
                node.setArguments(args(opts, key));
            }
        }
    }

    private Expression whenCondition(Decl.Process d) {
        if( d.when() == null )
            return null;
        return ast( expression(d.when().condition()), d.when().span() );
    }

    private Statement processWhen(Expression when) {
        if( when == null )
            return EmptyStatement.INSTANCE;
        return stmt(callThisX("when", createX(
            "nextflow.script.TaskClosure",
            closureX(null, block(stmt(when))),
            constX(getSourceText(when))
        )));
    }

    /**
     * The stub spans from its label to the end of its block.
     */
    private Statement stubBlock(Decl.Process d) {
        if( d.stub() == null )
            return EmptyStatement.INSTANCE;
        return ast( sectionBlock(d.stub().body()), new Span(d.stub().span().start(), sectionEnd(d.stub().body())) );
    }

    private Statement processStub(Statement stub) {
        if( stub instanceof EmptyStatement )
            return EmptyStatement.INSTANCE;
        return stmt(callThisX("stub", createX(
            "nextflow.script.TaskClosure",
            closureX(null, stub),
            constX(getSourceText(stub))
        )));
    }

    /// AGENTS

    private Statement agent(Decl.Agent d) {
        // an agent without a prompt is reported by the parser
        if( d.prompt() == null )
            throw new IllegalStateException("Missing agent prompt");
        var name = d.name().text();
        checkReservedName(name, d.span(), "agent");
        var directives = directives(d.directives());
        var inputs = d.input() != null ? processInputs(d.input().inputs()) : List.<ProcessInput>of();
        var outputs = processOutputs(d.output());
        // the prompt is anchored to its block, which is part of the resume key of the agent
        var prompt = sectionBlock(d.prompt().body());
        return agentDef(name, inputs, directives, outputs, prompt);
    }

    private Statement agentDef(String name, List<ProcessInput> inputs, Statement directives, List<ProcessOutput> outputs, Statement prompt) {
        // the implicit stagers and the output unstagers of an agent are those of a process
        var stagers = new BlockStatement();
        for( var input : flatInputs(inputs) )
            ImplicitStagers.visitInputType(input.type(), varX(input.name()), stagers);

        var unstagers = new BlockStatement();
        // one visitor for the whole agent, so the `$path<n>` keys are unique across outputs
        var unstageVisitor = new ProcessUnstageVisitor(unstagers, true);
        var stdoutVisitor = new AgentStdoutVisitor();
        var outputTypes = new ArrayList<ClassNode>();
        for( var output : outputs ) {
            output.value().visit(unstageVisitor);
            // infer the output type before `stdout()` is rewritten
            outputTypes.add(output.name() == null ? outputType(output.source()) : null);
            output.value().visit(stdoutVisitor);
        }

        var outputStatements = new ArrayList<Statement>();
        for( int i = 0; i < outputs.size(); i++ )
            outputStatements.add(agentOutput(name, outputs.get(i), outputTypes.get(i)));

        var statements = new ArrayList<Statement>();
        statements.add(directives);
        // the stagers/unstagers must precede the prompt: BaseScript.agent takes the
        // closure's return value as the PromptDef, so the prompt statement stays last
        statements.add(stagers);
        statements.add(unstagers);
        statements.add(processInputStatements(inputs));
        statements.add(block(null, outputStatements));
        statements.add(agentPrompt(prompt));
        var body = closureX(block(new VariableScope(), statements));
        return stmt(callThisX("agent", args(constX(name), body)));
    }

    /**
     * An agent output: a bare name is answered by the model; an explicit
     * value or an expression is the value of the output, as for a process.
     */
    private Statement agentOutput(String agentName, ProcessOutput output, ClassNode inferredType) {
        if( output.name() == null )
            return stmt(callThisX("_output_", args(constX("$out"), classX(inferredType), closureX(stmt(output.value())))));
        var arguments = agentOutputType(agentName, output.name(), output.type());
        if( !output.bare() )
            arguments.addExpression(closureX(stmt(output.value())));
        return stmt(callThisX("_output_", arguments));
    }

    /**
     * A parameterized output type (e.g. {@code List<Integer>}) is kept at
     * runtime in a field of a hidden class (see also {@link StripTypesVisitor}).
     */
    private ArgumentListExpression agentOutputType(String agentName, String name, ClassNode type) {
        if( type.getGenericsTypes() == null )
            return args(constX(name), classX(type));
        var outputType = new RecordNode(packageName + "." + "__Output_" + agentName);
        outputType.addField(new FieldNode(name, Modifier.PUBLIC, type, outputType, null));
        moduleNode.addClass(outputType);
        return args(constX(name), classX(outputType), constX(name));
    }

    /**
     * Rewrite {@code stdout()} to {@code AgentOutputPlan.answer(stdout())},
     * since the task stdout holds the terminal result frame rather than the
     * answer itself.
     */
    private static class AgentStdoutVisitor extends CodeVisitorSupport {

        @Override
        public void visitMethodCallExpression(MethodCallExpression node) {
            if( node.isImplicitThis() && "stdout".equals(node.getMethodAsString()) && asMethodCallArguments(node).isEmpty() ) {
                node.setObjectExpression(classX(ClassHelper.make("nextflow.agent.AgentOutputPlan")));
                node.setMethod(constX("answer"));
                node.setArguments(args(callThisX("stdout")));
                node.setImplicitThis(false);
                return;
            }
            super.visitMethodCallExpression(node);
        }
    }

    /**
     * The prompt is a block, like a process body: the value of the closure is
     * its last expression. Its references to params and task ext properties
     * are part of the resume key of the agent.
     */
    private Statement agentPrompt(Statement prompt) {
        return stmt(createX(
            "nextflow.script.PromptDef",
            closureX(prompt),
            constX(getSourceText(prompt)),
            getVariableRefs(prompt)
        ));
    }

    /// FUNCTIONS AND TYPES

    private void function(Decl.Function d) {
        var name = d.name().text();
        var params = d.params().stream().map(this::parameter).toArray(Parameter[]::new);
        var returnType = d.returnType() != null && !d.legacyReturnType()
            ? type(d.returnType())
            : ClassHelper.dynamicType();
        var code = blockStatements(d.body());
        var result = ast( new MethodNode(name, Modifier.PUBLIC, returnType, params, ClassNode.EMPTY_ARRAY, code), d.span() );
        checkReservedName(name, d.span(), "function");
        moduleNode.getScriptClassDummy().addMethod(result);
    }

    private void record(Decl.RecordType d) {
        var cn = program.types.get(d);
        for( int i = 0; i < d.fields().size(); i++ ) {
            if( isNullable(d.fields().get(i).type()) )
                cn.getFields().get(i).addAnnotation(NULLABLE);
        }
        moduleNode.addStatement(stmt(callThisX("declareType", args(classX(cn)))));
    }

    /// DIRECTIVES

    private Statement directives(List<Directive> directives) {
        if( directives.isEmpty() )
            return EmptyStatement.INSTANCE;
        var statements = directives.stream().map(this::directive).toList();
        var span = new Span(directives.get(0).span().start(), directives.get(directives.size() - 1).span().end());
        return ast( block(null, statements), span );
    }

    private Statement directive(Directive d) {
        return directive(d.span(), d.name(), d.args());
    }

    private Statement directive(Expr.Call call) {
        var args = new ArrayList<>(call.args());
        if( call.trailing() != null )
            args.add(call.trailing());
        return directive(call.span(), call.name(), args);
    }

    /**
     * A directive is translated like a call statement, except for a bare
     * name, which is a call without arguments, and {@code name - value},
     * which is a call with a negative value.
     */
    private Statement directive(Span span, Name name, List<Arg> args) {
        if( args.isEmpty() ) {
            var method = ast( constX(name.text()), name.span() );
            return ast( stmt(ast( callX(THIS_EXPRESSION, method, new ArgumentListExpression()), span )), span );
        }
        if( args.size() == 1 && args.get(0) instanceof Expr.Unary u && u.op() == Expr.UnaryOp.NEG && u.span().equals(u.operand().span()) ) {
            var method = ast( constX(name.text()), name.span() );
            var value = (Expression) ast( new UnaryMinusExpression(expression(u.operand())), u.span() );
            var arguments = ast( args(value), value );
            return ast( stmt(ast( callX(THIS_EXPRESSION, method, arguments), span )), span );
        }
        // the trailing closure is the last argument after the parentheses or the name
        Expr.Closure trailing = null;
        var callArgs = args;
        if( args.get(args.size() - 1) instanceof Expr.Closure c ) {
            var before = previousNonTrivia(c.span().start());
            if( before == name.span().end() || text.charAt(before - 1) == ')' ) {
                trailing = c;
                callArgs = args.subList(0, args.size() - 1);
            }
        }
        var call = new Expr.Call(-1, span, null, Expr.Access.DOT, name, callArgs, trailing);
        return ast( stmt(expressionStatement(call)), span );
    }

    /// SECTIONS

    /**
     * The statements of a section, which span from the first statement
     * to the separators after the last one: all of them before the
     * closing brace, or all but the last before the next section label,
     * as in the ANTLR grammar.
     */
    private BlockStatement sectionBlock(Block body) {
        var stmts = body.stmts();
        if( stmts.isEmpty() )
            return block(new VariableScope(), List.of());
        var statements = stmts.stream().map(this::statement).collect(Collectors.toCollection(ArrayList::new));
        var start = stmts.get(0).span().start();
        return ast( block(new VariableScope(), statements), new Span(start, sectionEnd(body)) );
    }

    private int sectionEnd(Block body) {
        var stmts = body.stmts();
        var lastEnd = stmts.get(stmts.size() - 1).span().end();
        var seps = separators(lastEnd);
        if( seps.isEmpty() )
            return lastEnd;
        var next = skipTrivia(seps.get(seps.size() - 1), false);
        if( next < text.length() && text.charAt(next) == '}' )
            return seps.get(seps.size() - 1);
        return seps.size() > 1 ? seps.get(seps.size() - 2) : lastEnd;
    }

    /**
     * The offsets after each separator (newline, semicolon, or comment)
     * from the given offset to the next token.
     */
    private List<Integer> separators(int offset) {
        var result = new ArrayList<Integer>();
        var i = offset;
        var n = text.length();
        while( i < n ) {
            var c = text.charAt(i);
            if( c == ' ' || c == '\t' ) {
                i++;
            }
            else if( c == '\\' && i + 1 < n && (text.charAt(i + 1) == '\n' || text.charAt(i + 1) == '\r') ) {
                i += text.startsWith("\r\n", i + 1) ? 3 : 2;
            }
            else if( c == '\n' || c == ';' ) {
                result.add(++i);
            }
            else if( c == '\r' ) {
                i += text.startsWith("\r\n", i) ? 2 : 1;
                result.add(i);
            }
            else if( text.startsWith("//", i) ) {
                while( i < n && text.charAt(i) != '\n' && text.charAt(i) != '\r' )
                    i++;
                result.add(i);
            }
            else if( text.startsWith("/*", i) ) {
                var end = text.indexOf("*/", i + 2);
                i = end < 0 ? n : end + 2;
                result.add(i);
            }
            else {
                break;
            }
        }
        return result;
    }

    /// CODEGEN HELPERS

    /**
     * Make an expression lazy by wrapping it in a closure, if it references
     * a variable (outside of a closure).
     */
    private Expression transformToLazy(Expression node) {
        if( node instanceof ClosureExpression )
            return node;
        var collector = new VariableCollector();
        node.visit(collector);
        return collector.found ? closureX(stmt(node)) : node;
    }

    private class VariableCollector extends CodeVisitorSupport {

        boolean found;

        @Override
        public void visitClosureExpression(ClosureExpression node) {
        }

        @Override
        public void visitVariableExpression(VariableExpression node) {
            if( variableRefs.contains(node) )
                found = true;
        }
    }

    /**
     * The task ext properties (e.g. {@code task.ext.args}) and params
     * (e.g. {@code params.x}) that a process body references, which are
     * used like inputs, so they are included in the task hash.
     */
    private static Expression getVariableRefs(Statement node) {
        var refs = new VariableRefCollector().collect(node).stream()
            .map(name -> createX("nextflow.script.TokenValRef", constX(name)))
            .toList();
        return listX(refs);
    }

    private static class VariableRefCollector extends CodeVisitorSupport {

        private Set<String> variableRefs;

        Set<String> collect(Statement node) {
            variableRefs = new HashSet<>();
            node.visit(this);
            return variableRefs;
        }

        @Override
        public void visitPropertyExpression(PropertyExpression node) {
            if( !isPropertyChain(node) ) {
                super.visitPropertyExpression(node);
                return;
            }
            var name = asPropertyChain(node);
            if( name.startsWith("task.ext.") || name.startsWith("params.") )
                variableRefs.add(name);
        }

        private static boolean isPropertyChain(PropertyExpression node) {
            var target = node.getObjectExpression();
            while( target instanceof PropertyExpression pe )
                target = pe.getObjectExpression();
            return target instanceof VariableExpression;
        }

        private static String asPropertyChain(PropertyExpression node) {
            var list = new ArrayList<String>();
            list.add(node.getPropertyAsString());
            var target = node.getObjectExpression();
            while( target instanceof PropertyExpression pe ) {
                list.add(pe.getPropertyAsString());
                target = pe.getObjectExpression();
            }
            list.add(target.getText());
            Collections.reverse(list);
            return String.join(".", list);
        }
    }

    /**
     * The source text of a statement, with the indent of its first line.
     */
    private String getSourceText(Statement node) {
        return sourceText(node.getLineNumber(), node.getColumnNumber(), node.getLastLineNumber(), node.getLastColumnNumber());
    }

    /**
     * The source text of an expression, which is the original expression
     * if it was rewritten.
     */
    private String getSourceText(Expression node) {
        var positioned = positioned(node);
        return sourceText(positioned.getLineNumber(), positioned.getColumnNumber(), positioned.getLastLineNumber(), positioned.getLastColumnNumber());
    }

    private String sourceText(int first, int colx, int last, int colz) {
        var builder = new StringBuilder();
        for( int i = first; i <= last; i++ ) {
            var line = source.lineText(i);
            // prepend first-line indent
            if( i == first ) {
                int k = 0;
                while( k < line.length() && line.charAt(k) == ' ' )
                    k++;
                builder.append(line, 0, k);
            }
            // determine range of current line
            var begin = (i == first) ? colx - 1 : 0;
            var end = (i == last) ? colz - 1 : line.length();
            // skip trailing newline (e.g. for block statements)
            if( i == last && begin == end )
                continue;
            builder.append(line, begin, end).append('\n');
        }
        return builder.toString();
    }

    private static Expression createX(String name, Expression... expressions) {
        return ctorX(ClassHelper.makeWithoutCaching(name), args(expressions));
    }

    private static Expression createX(String name, TupleExpression args) {
        return ctorX(ClassHelper.makeWithoutCaching(name), args);
    }

    private static List<Statement> asBlockStatements(Statement statement) {
        return statement instanceof BlockStatement block
            ? block.getStatements()
            : Collections.emptyList();
    }

    private static List<MethodCallExpression> asDirectives(Statement statement) {
        var result = new ArrayList<MethodCallExpression>();
        for( var stmt : asBlockStatements(statement) ) {
            if( stmt instanceof ExpressionStatement es && es.getExpression() instanceof MethodCallExpression mce )
                result.add(mce);
        }
        return result;
    }

    private static List<Expression> asMethodCallArguments(MethodCallExpression call) {
        return ((TupleExpression) call.getArguments()).getExpressions();
    }

    private static List<MapEntryExpression> asNamedArgs(MethodCallExpression call) {
        var args = asMethodCallArguments(call);
        return args.size() > 0 && args.get(0) instanceof NamedArgumentListExpression nale
            ? nale.getMapEntryExpressions()
            : Collections.emptyList();
    }

    private static BlockStatement asDslBlock(MethodCallExpression call, int argsCount) {
        var args = asMethodCallArguments(call);
        if( args.size() != argsCount )
            return null;
        if( !(args.get(args.size() - 1) instanceof ClosureExpression closure) )
            return null;
        return (BlockStatement) closure.getCode();
    }

}
