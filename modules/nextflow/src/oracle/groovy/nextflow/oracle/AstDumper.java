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

package nextflow.oracle;

import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.function.Consumer;
import java.util.regex.Pattern;

import groovy.lang.groovydoc.Groovydoc;
import nextflow.config.ast.ConfigApplyBlockNode;
import nextflow.config.ast.ConfigAssignNode;
import nextflow.config.ast.ConfigBlockNode;
import nextflow.config.ast.ConfigIncludeNode;
import nextflow.config.ast.ConfigIncompleteNode;
import nextflow.config.ast.ConfigNode;
import nextflow.config.ast.ConfigStatement;
import nextflow.script.ast.ASTNodeMarker;
import nextflow.script.ast.AgentNode;
import nextflow.script.ast.FeatureFlagNode;
import nextflow.script.ast.IncludeEntryNode;
import nextflow.script.ast.IncludeNode;
import nextflow.script.ast.IncompleteNode;
import nextflow.script.ast.OutputBlockNode;
import nextflow.script.ast.OutputNode;
import nextflow.script.ast.ParamBlockNode;
import nextflow.script.ast.ParamNodeV1;
import nextflow.script.ast.ProcessNodeV1;
import nextflow.script.ast.ProcessNodeV2;
import nextflow.script.ast.ScriptNode;
import nextflow.script.ast.TupleParameter;
import nextflow.script.ast.WorkflowNode;
import nextflow.lang.format.Comments;
import nextflow.lang.format.Comments.Comment;
import org.codehaus.groovy.ast.ASTNode;
import org.codehaus.groovy.ast.AnnotatedNode;
import org.codehaus.groovy.ast.AnnotationNode;
import org.codehaus.groovy.ast.ClassNode;
import org.codehaus.groovy.ast.FieldNode;
import org.codehaus.groovy.ast.GenericsType;
import org.codehaus.groovy.ast.ImportNode;
import org.codehaus.groovy.ast.MethodNode;
import org.codehaus.groovy.ast.ModuleNode;
import org.codehaus.groovy.ast.Parameter;
import org.codehaus.groovy.ast.PropertyNode;
import org.codehaus.groovy.ast.Variable;
import org.codehaus.groovy.ast.expr.*;
import org.codehaus.groovy.ast.stmt.*;

/**
 * Render a Groovy-based AST (including the Nextflow script and
 * config nodes) as deterministic indented text.
 *
 * Each node is rendered as one line with its type, attributes,
 * source range and node metadata, followed by its children.
 * Identity hashes and machine-specific names are never rendered.
 */
public class AstDumper {

    private static final Pattern SCRIPT_CLASS_NAME = Pattern.compile("_nf_(script|config)_[0-9a-f]+");

    // singleton nodes whose position and metadata may be set by unrelated code
    private static final Set<ASTNode> SHARED_NODES = Collections.newSetFromMap(new IdentityHashMap<>());

    static {
        SHARED_NODES.addAll(List.of(
            VariableExpression.THIS_EXPRESSION,
            VariableExpression.SUPER_EXPRESSION,
            ConstantExpression.NULL,
            ConstantExpression.TRUE,
            ConstantExpression.FALSE,
            ConstantExpression.EMPTY_STRING,
            ConstantExpression.PRIM_TRUE,
            ConstantExpression.PRIM_FALSE,
            ConstantExpression.VOID,
            ConstantExpression.EMPTY_EXPRESSION,
            EmptyExpression.INSTANCE,
            ArgumentListExpression.EMPTY_ARGUMENTS,
            (ASTNode) MethodCallExpression.NO_ARGUMENTS,
            EmptyStatement.INSTANCE
        ));
    }

    private final StringBuilder sb = new StringBuilder();

    private final String mainClassName;

    private int depth;

    private AstDumper(String mainClassName) {
        this.mainClassName = mainClassName;
    }

    /**
     * Dump the AST as produced by the AST builder, i.e. the
     * Nextflow declarations of a script or config file.
     */
    public static String dumpNextflow(ModuleNode module) {
        // resolve the script class so that its name can be normalized
        module.getClasses();
        var dumper = new AstDumper(module.getMainClassName());
        dumper.nextflowModule(module);
        return dumper.sb.toString();
    }

    /**
     * Dump the AST as Groovy classes, i.e. after code generation.
     */
    public static String dumpGroovy(ModuleNode module) {
        var classes = module.getClasses();
        var dumper = new AstDumper(module.getMainClassName());
        dumper.groovyModule(module, classes);
        return dumper.sb.toString();
    }

    // -- modules

    private void nextflowModule(ModuleNode module) {
        open(null, module, "");
        if( module instanceof ScriptNode sn ) {
            attr("shebang", sn.getShebang());
            list("featureFlags", sn.getFeatureFlags(), this::featureFlag);
            list("includes", sn.getIncludes(), this::include);
            if( sn.getParams() != null )
                paramBlock(sn.getParams());
            list("paramsV1", sn.getParamsV1(), this::paramV1);
            list("workflows", sn.getWorkflows(), mn -> method(null, mn));
            list("processes", sn.getProcesses(), mn -> method(null, mn));
            list("agents", sn.getAgents(), mn -> method(null, mn));
            list("functions", sn.getFunctions(), mn -> method(null, mn));
            if( sn.getOutputs() != null )
                outputBlock(sn.getOutputs());
        }
        if( module instanceof ConfigNode cn )
            list("statements", cn.getConfigStatements(), s -> stmt(null, s));
        imports(module);
        stmt("block", module.getStatementBlock());
        list("methods", module.getMethods(), mn -> method(null, mn));
        var types = module.getClasses().stream().filter(cn -> !cn.isScript()).toList();
        list("classes", types, cn -> classNode(null, cn));
        comments(module);
        close();
    }

    private void groovyModule(ModuleNode module, List<ClassNode> classes) {
        open(null, module, "");
        imports(module);
        list("classes", classes, cn -> classNode(null, cn));
        close();
    }

    private void imports(ModuleNode module) {
        list("imports", module.getImports(), this::importNode);
        list("starImports", module.getStarImports(), this::importNode);
        list("staticImports", new ArrayList<>(module.getStaticImports().values()), this::importNode);
        list("staticStarImports", new ArrayList<>(module.getStaticStarImports().values()), this::importNode);
    }

    private void importNode(ImportNode node) {
        var desc = new StringBuilder();
        if( node.getType() != null )
            desc.append(" type=").append(type(node.getType()));
        if( node.getPackageName() != null )
            desc.append(" package=").append(node.getPackageName());
        if( node.getFieldName() != null )
            desc.append(" field=").append(node.getFieldName());
        if( node.getAlias() != null )
            desc.append(" alias=").append(node.getAlias());
        open(null, node, desc.toString());
        close();
    }

    private void comments(ModuleNode module) {
        if( !(module.getNodeMetaData(ASTNodeMarker.COMMENTS) instanceof Comments comments) )
            return;
        list("comments", comments.comments(), this::comment);
    }

    private void comment(Comment c) {
        var lastIndex = c.text().lastIndexOf('\n');
        var lastColumn = lastIndex < 0 ? c.column() + c.text().length() : c.text().length() - lastIndex;
        line(null, "Comment " + c.line() + ":" + c.column() + "-" + c.lastLine() + ":" + lastColumn
            + (c.ownLine() ? " own-line " : " ") + quote(c.text()));
    }

    // -- script declarations

    private void featureFlag(FeatureFlagNode node) {
        open(null, node, " name=" + node.name);
        expr("value", node.value);
        close();
    }

    private void include(IncludeNode node) {
        open(null, node, "");
        expr("source", node.source);
        list("entries", node.entries, this::includeEntry);
        close();
    }

    private void includeEntry(IncludeEntryNode node) {
        open(null, node, " name=" + node.name + (node.alias != null ? " alias=" + node.alias : ""));
        close();
    }

    private void paramBlock(ParamBlockNode node) {
        open("params", node, "");
        for( var param : node.declarations )
            param(null, param);
        close();
    }

    private void paramV1(ParamNodeV1 node) {
        open(null, node, "");
        expr("target", node.target);
        expr("value", node.value);
        close();
    }

    private void outputBlock(OutputBlockNode node) {
        open("outputs", node, "");
        for( var output : node.declarations )
            param(null, output);
        close();
    }

    // -- classes and members

    private void classNode(String label, ClassNode node) {
        var desc = new StringBuilder();
        desc.append(" name=").append(className(node.getName()));
        desc.append(" mods=").append(node.getModifiers());
        if( node.isScript() )
            desc.append(" script");
        if( node.isEnum() )
            desc.append(" enum");
        desc.append(" super=").append(type(node.getUnresolvedSuperClass()));
        if( node.getInterfaces().length > 0 ) {
            desc.append(" interfaces=[");
            var first = true;
            for( var i : node.getInterfaces() ) {
                if( !first ) desc.append(", ");
                desc.append(type(i));
                first = false;
            }
            desc.append("]");
        }
        open(label, node, desc.toString());
        annotations(node);
        list("fields", node.getFields(), this::field);
        list("properties", node.getProperties(), this::property);
        list("constructors", node.getDeclaredConstructors(), mn -> method(null, mn));
        list("methods", node.getMethods(), mn -> method(null, mn));
        list("objectInitializers", node.getObjectInitializerStatements(), s -> stmt(null, s));
        close();
    }

    private void annotations(AnnotatedNode node) {
        list("annotations", node.getAnnotations(), this::annotation);
    }

    private void annotation(AnnotationNode node) {
        open(null, node, " type=" + type(node.getClassNode()));
        for( var entry : node.getMembers().entrySet() )
            expr(entry.getKey(), entry.getValue());
        close();
    }

    private void field(FieldNode node) {
        open(null, node, " name=" + node.getName() + " mods=" + node.getModifiers() + " type=" + type(node.getType()) + originType(node.getType(), node.getOriginType()) + (node.isDynamicTyped() ? " dynamic" : ""));
        annotations(node);
        expr("init", node.getInitialExpression());
        close();
    }

    private void property(PropertyNode node) {
        open(null, node, " name=" + node.getName() + " mods=" + node.getModifiers() + " type=" + type(node.getType()));
        annotations(node);
        stmt("getter", node.getGetterBlock());
        stmt("setter", node.getSetterBlock());
        close();
    }

    private void method(String label, MethodNode node) {
        var desc = " name=" + node.getName()
            + " mods=" + node.getModifiers()
            + " returns=" + type(node.getReturnType())
            + (node.isDynamicReturnType() ? " dynamic" : "")
            + (node instanceof WorkflowNode wn && wn.isEntry() ? " entry" : "");
        open(label, node, desc);
        annotations(node);
        if( node.getParameters() != null ) {
            for( var param : node.getParameters() )
                param("param", param);
        }
        if( node instanceof WorkflowNode wn ) {
            stmt("main", wn.main);
            stmt("emits", wn.emits);
            stmt("publishers", wn.publishers);
            stmt("onComplete", wn.onComplete);
            stmt("onError", wn.onError);
        }
        else if( node instanceof ProcessNodeV2 pn ) {
            stmt("directives", pn.directives);
            stmt("stagers", pn.stagers);
            stmt("outputs", pn.outputs);
            stmt("topics", pn.topics);
            expr("when", pn.when);
            attr("type", pn.type);
            stmt("exec", pn.exec);
            stmt("stub", pn.stub);
        }
        else if( node instanceof ProcessNodeV1 pn ) {
            stmt("directives", pn.directives);
            stmt("inputs", pn.inputs);
            stmt("outputs", pn.outputs);
            expr("when", pn.when);
            attr("type", pn.type);
            stmt("exec", pn.exec);
            stmt("stub", pn.stub);
        }
        else if( node instanceof AgentNode an ) {
            stmt("directives", an.directives);
            stmt("outputs", an.outputs);
            stmt("prompt", an.prompt);
        }
        if( !(node.getCode() instanceof EmptyStatement) || node.getCode().getLineNumber() != -1 )
            stmt("code", node.getCode());
        close();
    }

    private void param(String label, Parameter node) {
        var desc = (node.getName() != null && !node.getName().isEmpty() ? " name=" + node.getName() : "")
            + " type=" + type(node.getType())
            + originType(node.getType(), node.getOriginType())
            + (node.isDynamicTyped() ? " dynamic" : "")
            + (node.getModifiers() != 0 ? " mods=" + node.getModifiers() : "");
        open(label, node, desc);
        annotations(node);
        if( node instanceof TupleParameter tp ) {
            for( var component : tp.components )
                param("component", component);
        }
        if( node instanceof OutputNode on )
            stmt("body", on.body);
        if( node.hasInitialExpression() )
            expr("default", node.getInitialExpression());
        close();
    }

    // -- statements

    private void stmt(String label, Statement node) {
        if( node == null )
            return;
        var labels = node.getStatementLabels();
        var desc = labels != null && !labels.isEmpty() ? " labels=" + labels : "";

        if( node instanceof BlockStatement bs ) {
            open(label, node, desc);
            for( var s : bs.getStatements() )
                stmt(null, s);
            close();
        }
        else if( node instanceof IncompleteNode in ) {
            open(label, node, desc + (in.text != null ? " text=" + quote(in.text) : ""));
            expr("expr", in.getExpression());
            close();
        }
        else if( node instanceof ExpressionStatement es ) {
            open(label, node, desc);
            expr(null, es.getExpression());
            close();
        }
        else if( node instanceof ReturnStatement rs ) {
            open(label, node, desc);
            expr(null, rs.getExpression());
            close();
        }
        else if( node instanceof IfStatement is ) {
            open(label, node, desc);
            expr("cond", is.getBooleanExpression());
            stmt("then", is.getIfBlock());
            stmt("else", is.getElseBlock());
            close();
        }
        else if( node instanceof ForStatement fs ) {
            open(label, node, desc);
            if( fs.getVariable() != ForStatement.FOR_LOOP_DUMMY )
                param("var", fs.getVariable());
            expr("collection", fs.getCollectionExpression());
            stmt("body", fs.getLoopBlock());
            close();
        }
        else if( node instanceof WhileStatement ws ) {
            open(label, node, desc);
            expr("cond", ws.getBooleanExpression());
            stmt("body", ws.getLoopBlock());
            close();
        }
        else if( node instanceof DoWhileStatement ds ) {
            open(label, node, desc);
            stmt("body", ds.getLoopBlock());
            expr("cond", ds.getBooleanExpression());
            close();
        }
        else if( node instanceof TryCatchStatement ts ) {
            open(label, node, desc);
            list("resources", ts.getResourceStatements(), s -> stmt(null, s));
            stmt("try", ts.getTryStatement());
            list("catches", ts.getCatchStatements(), s -> stmt(null, s));
            stmt("finally", ts.getFinallyStatement());
            close();
        }
        else if( node instanceof CatchStatement cs ) {
            open(label, node, desc);
            param("var", cs.getVariable());
            stmt("body", cs.getCode());
            close();
        }
        else if( node instanceof ThrowStatement ts ) {
            open(label, node, desc);
            expr(null, ts.getExpression());
            close();
        }
        else if( node instanceof AssertStatement as ) {
            open(label, node, desc);
            expr("cond", as.getBooleanExpression());
            expr("message", as.getMessageExpression());
            close();
        }
        else if( node instanceof SwitchStatement ss ) {
            open(label, node, desc);
            expr("expr", ss.getExpression());
            list("cases", ss.getCaseStatements(), s -> stmt(null, s));
            stmt("default", ss.getDefaultStatement());
            close();
        }
        else if( node instanceof CaseStatement cs ) {
            open(label, node, desc);
            expr("expr", cs.getExpression());
            stmt("body", cs.getCode());
            close();
        }
        else if( node instanceof BreakStatement bs ) {
            open(label, node, desc + (bs.getLabel() != null ? " label=" + bs.getLabel() : ""));
            close();
        }
        else if( node instanceof ContinueStatement cs ) {
            open(label, node, desc + (cs.getLabel() != null ? " label=" + cs.getLabel() : ""));
            close();
        }
        else if( node instanceof SynchronizedStatement ss ) {
            open(label, node, desc);
            expr("expr", ss.getExpression());
            stmt("body", ss.getCode());
            close();
        }
        else if( node instanceof ConfigStatement cs ) {
            configStatement(label, cs, desc);
        }
        else {
            // EmptyStatement, InvalidDeclaration, and any statement not covered above
            open(label, node, desc);
            close();
        }
    }

    private void configStatement(String label, ConfigStatement node, String desc) {
        if( node instanceof ConfigAssignNode an ) {
            open(label, node, desc + " names=" + an.names);
            expr("value", an.value);
            close();
        }
        else if( node instanceof ConfigBlockNode bn ) {
            open(label, node, desc + (bn.kind != null ? " kind=" + bn.kind : "") + " name=" + quote(bn.name));
            for( var s : bn.statements )
                stmt(null, s);
            close();
        }
        else if( node instanceof ConfigApplyBlockNode bn ) {
            open(label, node, desc + " name=" + bn.name);
            for( var s : bn.statements )
                expr(null, s);
            close();
        }
        else if( node instanceof ConfigIncludeNode in ) {
            open(label, node, desc);
            expr("source", in.source);
            close();
        }
        else if( node instanceof ConfigIncompleteNode in ) {
            open(label, node, desc + " text=" + quote(in.text));
            close();
        }
        else {
            open(label, node, desc);
            close();
        }
    }

    // -- expressions

    private void expr(String label, Expression node) {
        if( node == null )
            return;
        var t = node.getType();
        var desc = t != null && !"java.lang.Object".equals(t.getName()) && !(node instanceof ClassExpression) && !(node instanceof ConstructorCallExpression) && !(node instanceof CastExpression)
            ? " type=" + type(t)
            : "";

        if( node instanceof BinaryExpression be ) {
            open(label, node, " op=" + quote(be.getOperation().getText()) + desc + flags("safe", be.isSafe()));
            expr("left", be.getLeftExpression());
            expr("right", be.getRightExpression());
            close();
        }
        else if( node instanceof BooleanExpression be ) {
            // includes NotExpression
            open(label, node, desc);
            expr(null, be.getExpression());
            close();
        }
        else if( node instanceof TernaryExpression te ) {
            // includes ElvisOperatorExpression
            open(label, node, desc);
            expr("cond", te.getBooleanExpression());
            expr("true", te.getTrueExpression());
            expr("false", te.getFalseExpression());
            close();
        }
        else if( node instanceof PropertyExpression pe ) {
            // includes AttributeExpression
            open(label, node, desc + flags("safe", pe.isSafe(), "spreadSafe", pe.isSpreadSafe(), "implicitThis", pe.isImplicitThis(), "static", pe.isStatic()));
            expr("object", pe.getObjectExpression());
            expr("property", pe.getProperty());
            close();
        }
        else if( node instanceof MethodCallExpression mce ) {
            open(label, node, desc + flags("safe", mce.isSafe(), "spreadSafe", mce.isSpreadSafe(), "implicitThis", mce.isImplicitThis()));
            expr("object", mce.getObjectExpression());
            expr("method", mce.getMethod());
            expr("args", mce.getArguments());
            close();
        }
        else if( node instanceof StaticMethodCallExpression smce ) {
            open(label, node, " owner=" + type(smce.getOwnerType()) + " method=" + smce.getMethod() + desc);
            expr("args", smce.getArguments());
            close();
        }
        else if( node instanceof ConstructorCallExpression cce ) {
            open(label, node, " type=" + type(cce.getType()) + flags("super", cce.isSuperCall(), "this", cce.isThisCall(), "anonymous", cce.isUsingAnonymousInnerClass()));
            expr("args", cce.getArguments());
            close();
        }
        else if( node instanceof MapExpression me ) {
            // includes NamedArgumentListExpression
            open(label, node, desc);
            for( var entry : me.getMapEntryExpressions() )
                expr(null, entry);
            close();
        }
        else if( node instanceof MapEntryExpression mee ) {
            open(label, node, desc);
            expr("key", mee.getKeyExpression());
            expr("value", mee.getValueExpression());
            close();
        }
        else if( node instanceof TupleExpression te ) {
            // includes ArgumentListExpression
            open(label, node, desc);
            for( var e : te.getExpressions() )
                expr(null, e);
            close();
        }
        else if( node instanceof ListExpression le ) {
            // includes ClosureListExpression
            open(label, node, desc);
            for( var e : le.getExpressions() )
                expr(null, e);
            close();
        }
        else if( node instanceof ClosureExpression ce ) {
            // includes LambdaExpression
            var params = ce.getParameters();
            // null is `{ -> ...}`, empty is an implicit `it` parameter (see Groovy's ClosureWriter)
            var arity = params == null ? "none" : params.length == 0 ? "it" : String.valueOf(params.length);
            open(label, node, desc + " params=" + arity);
            if( params != null ) {
                for( var param : params )
                    param("param", param);
            }
            stmt("code", ce.getCode());
            close();
        }
        else if( node instanceof GStringExpression gse ) {
            open(label, node, " verbatim=" + quote(gse.getText()) + desc);
            list("strings", gse.getStrings(), e -> expr(null, e));
            list("values", gse.getValues(), e -> expr(null, e));
            close();
        }
        else if( node instanceof ConstantExpression ce ) {
            // includes AnnotationConstantExpression
            open(label, node, " value=" + constant(ce.getValue()) + desc);
            close();
        }
        else if( node instanceof VariableExpression ve ) {
            var accessed = ve.getAccessedVariable();
            var target = accessed != null && accessed != ve ? " target=(" + value(accessed) + ")" : "";
            open(label, node, " name=" + ve.getName() + desc + originType(ve.getType(), ve.getOriginType()) + (ve.isDynamicTyped() ? " dynamic" : "") + (ve.getModifiers() != 0 ? " mods=" + ve.getModifiers() : "") + target);
            close();
        }
        else if( node instanceof ClassExpression ce ) {
            open(label, node, " type=" + type(ce.getType()));
            close();
        }
        else if( node instanceof CastExpression ce ) {
            open(label, node, " type=" + type(ce.getType()) + flags("coerce", ce.isCoerce(), "strict", ce.isStrict(), "ignoringAutoboxing", ce.isIgnoringAutoboxing()));
            expr(null, ce.getExpression());
            close();
        }
        else if( node instanceof PostfixExpression pe ) {
            open(label, node, " op=" + quote(pe.getOperation().getText()) + desc);
            expr(null, pe.getExpression());
            close();
        }
        else if( node instanceof PrefixExpression pe ) {
            open(label, node, " op=" + quote(pe.getOperation().getText()) + desc);
            expr(null, pe.getExpression());
            close();
        }
        else if( node instanceof UnaryMinusExpression ue ) {
            open(label, node, desc);
            expr(null, ue.getExpression());
            close();
        }
        else if( node instanceof UnaryPlusExpression ue ) {
            open(label, node, desc);
            expr(null, ue.getExpression());
            close();
        }
        else if( node instanceof BitwiseNegationExpression be ) {
            open(label, node, desc);
            expr(null, be.getExpression());
            close();
        }
        else if( node instanceof RangeExpression re ) {
            open(label, node, desc + flags("exclusiveLeft", re.isExclusiveLeft(), "exclusiveRight", re.isExclusiveRight()));
            expr("from", re.getFrom());
            expr("to", re.getTo());
            close();
        }
        else if( node instanceof SpreadExpression se ) {
            open(label, node, desc);
            expr(null, se.getExpression());
            close();
        }
        else if( node instanceof SpreadMapExpression se ) {
            open(label, node, desc);
            expr(null, se.getExpression());
            close();
        }
        else if( node instanceof MethodPointerExpression mpe ) {
            // includes MethodReferenceExpression
            open(label, node, desc);
            expr("object", mpe.getExpression());
            expr("method", mpe.getMethodName());
            close();
        }
        else if( node instanceof FieldExpression fe ) {
            open(label, node, " field=" + fe.getFieldName() + desc);
            close();
        }
        else if( node instanceof ArrayExpression ae ) {
            open(label, node, " elementType=" + type(ae.getElementType()) + desc);
            list("values", ae.getExpressions(), e -> expr(null, e));
            list("sizes", ae.getSizeExpression(), e -> expr(null, e));
            close();
        }
        else {
            // EmptyExpression, and any expression not covered above
            open(label, node, desc);
            close();
        }
    }

    // -- formatting

    private void open(String label, ASTNode node, String desc) {
        if( SHARED_NODES.contains(node) )
            line(label, typeName(node) + desc + " shared");
        else
            line(label, typeName(node) + desc + position(node) + metadata(node));
        depth++;
    }

    private static String typeName(Object node) {
        var c = node.getClass();
        while( c.isAnonymousClass() )
            c = c.getSuperclass();
        return c.getSimpleName();
    }

    private void close() {
        depth--;
    }

    private void line(String label, String text) {
        sb.append("  ".repeat(depth));
        if( label != null )
            sb.append(label).append(": ");
        sb.append(text).append('\n');
    }

    private void attr(String label, String value) {
        if( value != null )
            line(label, quote(value));
    }

    private <T> void list(String label, Collection<T> items, Consumer<T> action) {
        if( items == null || items.isEmpty() )
            return;
        line(label, "(" + items.size() + ")");
        depth++;
        for( var item : items )
            action.accept(item);
        depth--;
    }

    private static String flags(Object... pairs) {
        var result = new StringBuilder();
        for( int i = 0; i < pairs.length; i += 2 ) {
            if( Boolean.TRUE.equals(pairs[i + 1]) )
                result.append(' ').append(pairs[i]);
        }
        return result.toString();
    }

    private static String position(ASTNode node) {
        if( node.getLineNumber() < 0 && node.getLastLineNumber() < 0 )
            return "";
        return " @" + node.getLineNumber() + ":" + node.getColumnNumber() + "-" + node.getLastLineNumber() + ":" + node.getLastColumnNumber();
    }

    private String metadata(ASTNode node) {
        var map = node.getMetaDataMap();
        if( map == null || map.isEmpty() )
            return "";
        var entries = new ArrayList<String>();
        for( var entry : map.entrySet() ) {
            if( entry.getKey() == ASTNodeMarker.COMMENTS )
                continue;
            var key = entry.getKey();
            var name = key instanceof CharSequence || key instanceof Enum ? key.toString() : value(key);
            entries.add(name + "=" + value(entry.getValue()));
        }
        if( entries.isEmpty() )
            return "";
        entries.sort(null);
        return " {" + String.join(", ", entries) + "}";
    }

    private String value(Object value) {
        if( value == null )
            return "null";
        if( value instanceof CharSequence cs )
            return quote(cs.toString());
        if( value instanceof Number || value instanceof Boolean || value instanceof Character || value instanceof Enum )
            return value.toString();
        if( value instanceof Record )
            return value.toString();
        if( value instanceof Class<?> c )
            return c.getName();
        if( value instanceof ClassNode cn )
            return type(cn);
        if( value instanceof MethodNode mn )
            return methodRef(mn);
        if( value instanceof Variable v )
            return typeName(v) + " " + v.getName() + (v instanceof ASTNode n ? position(n) : "");
        if( value instanceof ASTNode n )
            return typeName(n) + position(n);
        if( value instanceof Groovydoc doc )
            return quote(doc.getContent());
        if( value instanceof Collection<?> c ) {
            var items = new ArrayList<String>();
            for( var item : c )
                items.add(value(item));
            if( value instanceof Set )
                items.sort(null);
            return items.toString();
        }
        if( value instanceof Map<?,?> m ) {
            var items = new ArrayList<String>();
            for( var entry : m.entrySet() )
                items.add(value(entry.getKey()) + "=" + value(entry.getValue()));
            items.sort(null);
            return "{" + String.join(", ", items) + "}";
        }
        var c = value.getClass();
        return c.isSynthetic() || c.getName().contains("$$") ? "<lambda>" : c.getSimpleName();
    }

    private String methodRef(MethodNode mn) {
        var owner = mn.getDeclaringClass() != null ? className(mn.getDeclaringClass().getName()) + "." : "";
        var params = new ArrayList<String>();
        if( mn.getParameters() != null ) {
            for( var param : mn.getParameters() )
                params.add(className(param.getType().getName()));
        }
        return typeName(mn) + " " + owner + mn.getName() + "(" + String.join(", ", params) + ")" + position(mn);
    }

    private String originType(ClassNode type, ClassNode originType) {
        if( originType == null || originType == type || (type != null && originType.getName().equals(type.getName())) )
            return "";
        return " originType=" + type(originType);
    }

    private String type(ClassNode cn) {
        if( cn == null )
            return "null";
        var result = new StringBuilder(className(cn.getName()));
        var generics = cn.getGenericsTypes();
        if( generics != null ) {
            result.append('<');
            for( int i = 0; i < generics.length; i++ ) {
                if( i > 0 ) result.append(", ");
                result.append(genericsType(generics[i]));
            }
            result.append('>');
        }
        // omit position and metadata of shared types (e.g. from ClassHelper)
        if( cn.getLineNumber() > 0 ) {
            result.append(position(cn));
            result.append(metadata(cn));
        }
        return result.toString();
    }

    private String genericsType(GenericsType gt) {
        if( gt.isWildcard() ) {
            var result = new StringBuilder("?");
            if( gt.getUpperBounds() != null ) {
                for( var b : gt.getUpperBounds() )
                    result.append(" extends ").append(type(b));
            }
            if( gt.getLowerBound() != null )
                result.append(" super ").append(type(gt.getLowerBound()));
            return result.toString();
        }
        if( gt.isPlaceholder() )
            return gt.getName();
        return type(gt.getType());
    }

    private String className(String name) {
        if( mainClassName != null && (name.equals(mainClassName) || name.startsWith(mainClassName + ".")) )
            name = "$SCRIPT" + name.substring(mainClassName.length());
        return normalizeClassNames(name);
    }

    static String normalizeClassNames(String s) {
        return SCRIPT_CLASS_NAME.matcher(s).replaceAll("_nf_$1_HASH");
    }

    private static String constant(Object value) {
        if( value == null )
            return "null";
        if( value instanceof String s )
            return quote(s);
        if( value instanceof Character )
            return "'" + escape(value.toString()) + "'";
        return value + ":" + value.getClass().getSimpleName();
    }

    static String quote(String s) {
        return s == null ? "null" : "\"" + escape(s) + "\"";
    }

    static String escape(String s) {
        var result = new StringBuilder(s.length());
        for( int i = 0; i < s.length(); i++ ) {
            var c = s.charAt(i);
            switch( c ) {
                case '\\' -> result.append("\\\\");
                case '"' -> result.append("\\\"");
                case '\n' -> result.append("\\n");
                case '\r' -> result.append("\\r");
                case '\t' -> result.append("\\t");
                default -> {
                    if( c < 0x20 || c == 0x7f )
                        result.append(String.format("\\u%04x", (int) c));
                    else
                        result.append(c);
                }
            }
        }
        return result.toString();
    }

}
