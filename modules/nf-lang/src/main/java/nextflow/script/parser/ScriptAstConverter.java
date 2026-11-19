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
package nextflow.script.parser;

import java.lang.reflect.Modifier;
import java.util.ArrayList;
import java.util.List;

import groovy.lang.groovydoc.Groovydoc;
import groovy.lang.groovydoc.GroovydocHolder;
import nextflow.lang.ast.Arg;
import nextflow.lang.ast.Block;
import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Directive;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Name;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.Section;
import nextflow.lang.ast.TypeRef;
import nextflow.lang.parse.Lexer;
import nextflow.lang.parse.Parser;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;
import nextflow.script.ast.ASTNodeMarker;
import nextflow.script.ast.AgentNode;
import nextflow.script.ast.AssignmentExpression;
import nextflow.script.ast.FeatureFlagNode;
import nextflow.script.ast.FunctionNode;
import nextflow.script.ast.IncludeEntryNode;
import nextflow.script.ast.IncludeNode;
import nextflow.script.ast.OutputBlockNode;
import nextflow.script.ast.OutputNode;
import nextflow.script.ast.ParamBlockNode;
import nextflow.script.ast.ParamNodeV1;
import nextflow.script.ast.ProcessNode;
import nextflow.script.ast.ProcessNodeV1;
import nextflow.script.ast.ProcessNodeV2;
import nextflow.script.ast.RecordNode;
import nextflow.script.ast.ScriptNode;
import nextflow.script.ast.TupleParameter;
import nextflow.script.ast.WorkflowNode;
import nextflow.script.formatter.Comments;
import nextflow.script.types.Record;
import nextflow.script.types.Tuple;
import org.codehaus.groovy.antlr.EnumHelper;
import org.codehaus.groovy.ast.ASTNode;
import org.codehaus.groovy.ast.ClassHelper;
import org.codehaus.groovy.ast.ClassNode;
import org.codehaus.groovy.ast.FieldNode;
import org.codehaus.groovy.ast.ModuleNode;
import org.codehaus.groovy.ast.Parameter;
import org.codehaus.groovy.ast.VariableScope;
import org.codehaus.groovy.ast.expr.ArgumentListExpression;
import org.codehaus.groovy.ast.expr.EmptyExpression;
import org.codehaus.groovy.ast.expr.Expression;
import org.codehaus.groovy.ast.expr.UnaryMinusExpression;
import org.codehaus.groovy.ast.stmt.BlockStatement;
import org.codehaus.groovy.ast.stmt.EmptyStatement;
import org.codehaus.groovy.ast.stmt.ExpressionStatement;
import org.codehaus.groovy.ast.stmt.Statement;
import org.codehaus.groovy.control.SourceUnit;
import org.codehaus.groovy.syntax.Token;

import static org.codehaus.groovy.ast.expr.VariableExpression.THIS_EXPRESSION;
import static org.codehaus.groovy.ast.tools.GeneralUtils.*;

/**
 * Parse a script with the hand-written parser, and convert the result
 * to the Groovy-based script AST.
 *
 * The Groovy AST is the same as the one built by the former ANTLR-based
 * AST builder, including node positions and metadata.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class ScriptAstConverter extends AstConverter {

    private final boolean groovydocEnabled;

    private ScriptNode moduleNode;

    private boolean typingEnabled;

    public ScriptAstConverter(SourceUnit sourceUnit) {
        super(sourceUnit);
        this.groovydocEnabled = sourceUnit.getConfiguration().isGroovydocEnabled();
    }

    /**
     * Parse the source unit and build its script AST. Errors are added
     * to the error collector of the source unit (see {@link #report}).
     *
     * @param sourceText
     */
    public ModuleNode buildAST(String sourceText) {
        source = new SourceFile(sourceUnit.getName(), sourceText);
        text = sourceText;
        tokens = Lexer.lex(source, true);
        var result = Parser.parseScript(tokens);
        report(result);

        moduleNode = new ScriptNode(sourceUnit);
        var decls = result.root().decls();
        var hasDeclarations = decls.stream().anyMatch(d -> !(d instanceof Decl.Snippet || d instanceof Decl.Error));
        WorkflowNode snippet = null;
        for( var decl : decls ) {
            if( decl instanceof Decl.Snippet s )
                snippet = codeSnippet(s);
            else
                declaration(decl);
        }
        if( snippet != null ) {
            moduleNode.addWorkflow(snippet);
            if( !hasDeclarations )
                moduleNode.setEntry(snippet);
        }

        // NOTE: required to produce a valid script class
        moduleNode.addStatement(EmptyStatement.INSTANCE);

        if( commentsEnabled ) {
            var comments = Comments.collect(tokens);
            moduleNode.putNodeMetaData(ASTNodeMarker.COMMENTS, comments);
            if( comments.getShebang() != null )
                moduleNode.setShebang(comments.getShebang());
        }

        return moduleNode;
    }

    /// SCRIPT DECLARATIONS

    private void declaration(Decl decl) {
        // TODO(java21): pattern switch
        if( decl instanceof Decl.FeatureFlag d ) {
            moduleNode.addFeatureFlag(ast( new FeatureFlagNode(d.name().text(), expression(d.value())), d.span() ));
            typingEnabled = moduleNode.isTypingEnabled();
        }
        else if( decl instanceof Decl.Include d ) {
            moduleNode.addInclude(include(d));
        }
        else if( decl instanceof Decl.Params d ) {
            var params = d.params().stream().map(this::paramDeclaration).toArray(Parameter[]::new);
            moduleNode.setParams(ast( new ParamBlockNode(params), d.span() ));
        }
        else if( decl instanceof Decl.LegacyParam d ) {
            // a legacy param is reported and dropped in a typed script
            if( !typingEnabled )
                moduleNode.addParamV1(ast( new ParamNodeV1(expression(d.target()), expression(d.value())), d.span() ));
        }
        else if( decl instanceof Decl.RecordType d ) {
            moduleNode.addClass(recordDef(d));
        }
        else if( decl instanceof Decl.EnumType d ) {
            moduleNode.addClass(enumDef(d));
        }
        else if( decl instanceof Decl.Agent d ) {
            moduleNode.addAgent(agentDef(d));
        }
        else if( decl instanceof Decl.Process d ) {
            moduleNode.addProcess(processDef(d));
        }
        else if( decl instanceof Decl.Workflow d ) {
            moduleNode.addWorkflow(workflowDef(d));
        }
        else if( decl instanceof Decl.UnnamedWorkflow d ) {
            var node = entryWorkflowDef(d);
            moduleNode.setEntry(node);
            moduleNode.addWorkflow(node);
        }
        else if( decl instanceof Decl.Output d ) {
            var outputs = d.outputs().stream().map(this::outputDeclaration).toList();
            moduleNode.setOutputs(ast( new OutputBlockNode(outputs), d.span() ));
        }
        else if( decl instanceof Decl.Function d ) {
            moduleNode.addFunction(functionDef(d));
        }
        else if( !(decl instanceof Decl.Error) ) {
            throw new IllegalStateException("Invalid script declaration: " + decl);
        }
        // an Error declaration is an `import`, which is reported and dropped
    }

    private IncludeNode include(Decl.Include d) {
        var source = ast( string(d.source().span()), d.source().span() );
        var entries = d.names().stream()
            .map(it -> {
                var result = new IncludeEntryNode(it.name().text(), it.alias() != null ? it.alias().text() : null);
                result.putNodeMetaData("_START_NAME", tokenPosition(it.name().span().start()));
                if( it.alias() != null )
                    result.putNodeMetaData("_START_ALIAS", tokenPosition(it.alias().span().start()));
                return ast( result, it.span() );
            })
            .toList();
        return ast( new IncludeNode(source, entries), d.span() );
    }

    private Parameter paramDeclaration(Param p) {
        var defaultValue = p.value() != null ? expression(p.value()) : null;
        var result = ast( param(type(p.type()), p.name().text(), defaultValue), p.span() );
        groovydoc(result, p.span());
        return result;
    }

    private RecordNode recordDef(Decl.RecordType d) {
        var result = ast( new RecordNode(d.name().text()), d.span() );
        for( var field : d.fields() ) {
            var fn = ast( new FieldNode(field.name().text(), Modifier.PUBLIC, type(field.type()), result, null), field.span() );
            groovydoc(fn, field.span());
            result.addField(fn);
        }
        groovydoc(result, d.span());
        return result;
    }

    private ClassNode enumDef(Decl.EnumType d) {
        var result = ast( EnumHelper.makeEnumNode(d.name().text(), Modifier.PUBLIC, ClassNode.EMPTY_ARRAY, null), d.span() );
        for( var constant : d.constants() ) {
            var fn = ast( EnumHelper.addEnumConstant(result, constant.name().text(), null), constant.span() );
            groovydoc(fn, constant.span());
        }
        groovydoc(result, d.span());
        return result;
    }

    private ProcessNode processDef(Decl.Process d) {
        if( d.body() == null ) {
            var empty = EmptyStatement.INSTANCE;
            return ast( new ProcessNodeV1("", empty, empty, empty, EmptyExpression.INSTANCE, null, empty, empty), d.span() );
        }

        var name = d.name().text();
        var directives = directives(d.directives());
        var when = d.when() != null
            ? ast( expression(d.when().condition()), d.when().span() )
            : EmptyExpression.INSTANCE;
        var type = d.body() instanceof Section.Exec ? "exec" : d.body() instanceof Section.Shell ? "shell" : "script";
        var exec = sectionBlock(d.body().body());
        // the stub spans from its label to the end of its block
        var stub = d.stub() != null
            ? ast( sectionBlock(d.stub().body()), new Span(d.stub().span().start(), sectionEnd(d.stub().body())) )
            : EmptyStatement.INSTANCE;

        ProcessNode result;
        if( typingEnabled ) {
            var inputs = d.input() instanceof Section.Input s ? processInputs(s.inputs()) : Parameter.EMPTY_ARRAY;
            var stagers = d.stage() != null
                ? ast( block(null, d.stage().calls().stream().map(this::directive).toList()), d.stage().span() )
                : EmptyStatement.INSTANCE;
            var outputs = processOutputs(d.output());
            var topics = d.topic() != null
                ? ast( block(null, d.topic().topics().stream().map(t -> (Statement) ast( stmt(expression(t)), t.span() )).toList()), d.topic().span() )
                : EmptyStatement.INSTANCE;
            result = new ProcessNodeV2(name, directives, inputs, stagers, outputs, topics, when, type, exec, stub);
        }
        else {
            var inputs = d.input() instanceof Section.LegacyInput s
                ? ast( block(null, s.inputs().stream().map(this::directive).toList()), s.span() )
                : EmptyStatement.INSTANCE;
            var outputs = d.output() instanceof Section.OutputLegacy s
                ? ast( block(null, s.outputs().stream().map(this::directive).toList()), s.span() )
                : EmptyStatement.INSTANCE;
            result = new ProcessNodeV1(name, directives, inputs, outputs, when, type, exec, stub);
        }
        ast(result, d.span());
        groovydoc(result, d.span());
        return result;
    }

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
     * A directive is converted like a call statement, except for a bare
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

    private Parameter[] processInputs(List<Section.InputDecl> inputs) {
        return inputs.stream()
            .map(this::processInput)
            .toArray(Parameter[]::new);
    }

    private Parameter processInput(Section.InputDecl input) {
        if( input instanceof Section.Destructure d ) {
            var components = d.fields().stream()
                .map(f -> ast( param(type(f.type()), f.name().text()), f.span() ))
                .toArray(Parameter[]::new);
            var type = d.kind() == Section.DestructureKind.RECORD ? Record.class : Tuple.class;
            return ast( new TupleParameter(new ClassNode(type), components), d.span() );
        }
        var p = (Param) input;
        return ast( param(type(p.type()), p.name().text()), p.span() );
    }

    private Statement processOutputs(Section.Output output) {
        if( output == null )
            return EmptyStatement.INSTANCE;
        return ast( block(null, outputStatements(output)), output.span() );
    }

    private List<Statement> outputStatements(Section.Output output) {
        // TODO(java21): pattern switch
        if( output instanceof Section.OutputValue s )
            return List.of(outputValue(s.value()));
        if( output instanceof Section.OutputNamed s )
            return s.outputs().stream().map(this::namedOutput).toList();
        throw new IllegalStateException("Invalid output section: " + output);
    }

    /**
     * An output that is an expression, or a bare name.
     */
    private Statement outputValue(Expr value) {
        if( value instanceof Expr.Ident i )
            return ast( stmt(variable(i.name(), i.span())), i.span() );
        return ast( stmt(expressionStatement(value)), value.span() );
    }

    /**
     * A named output: {@code name: Type = value}, or a bare name
     * (whose value is the name itself).
     */
    private Statement namedOutput(Param p) {
        var targetSpan = p.type() != null ? new Span(p.span().start(), p.type().span().end()) : p.name().span();
        var target = ast( varX(p.name().text(), type(p.type())), targetSpan );
        if( p.value() instanceof Expr.Ident i && i.span().equals(p.name().span()) )
            return ast( stmt(target), p.span() );
        return ast( stmt(ast( new AssignmentExpression(target, expression(p.value())), p.span() )), p.span() );
    }

    private AgentNode agentDef(Decl.Agent d) {
        if( d.prompt() == null ) {
            var empty = EmptyStatement.INSTANCE;
            return ast( new AgentNode("", empty, Parameter.EMPTY_ARRAY, empty, empty), d.span() );
        }
        var directives = directives(d.directives());
        var inputs = d.input() != null ? processInputs(d.input().inputs()) : Parameter.EMPTY_ARRAY;
        Statement outputs;
        if( d.output() == null )
            outputs = EmptyStatement.INSTANCE;
        else if( d.output() instanceof Section.OutputNamed s && s.outputs().size() > 1 )
            // several outputs are reported and dropped
            outputs = null;
        else
            outputs = ast( block(null, outputStatements(d.output())), d.output().span() );
        // the prompt is anchored to its block, which is part of the resume key of the agent
        var prompt = sectionBlock(d.prompt().body());
        return ast( new AgentNode(d.name().text(), directives, inputs, outputs, prompt), d.span() );
    }

    private WorkflowNode workflowDef(Decl.Workflow d) {
        var takes = d.take() != null
            ? d.take().params().stream().map(p -> ast( param(type(p.type()), p.name().text()), p.span() )).toArray(Parameter[]::new)
            : Parameter.EMPTY_ARRAY;
        var main = mainBlock(d.main());
        var emits = d.emit() != null ? emits(d.emit()) : EmptyStatement.INSTANCE;
        var empty = EmptyStatement.INSTANCE;
        var result = ast( new WorkflowNode(d.name().text(), takes, main, emits, empty, empty, empty), d.span() );
        groovydoc(result, d.span());
        return result;
    }

    private WorkflowNode entryWorkflowDef(Decl.UnnamedWorkflow d) {
        var main = mainBlock(d.main());
        var publishers = d.publish() != null ? publishers(d.publish()) : EmptyStatement.INSTANCE;
        var onComplete = d.onComplete() != null ? sectionBlock(d.onComplete().body()) : EmptyStatement.INSTANCE;
        var onError = d.onError() != null ? sectionBlock(d.onError().body()) : EmptyStatement.INSTANCE;
        var result = ast( new WorkflowNode(null, Parameter.EMPTY_ARRAY, main, EmptyStatement.INSTANCE, publishers, onComplete, onError), d.span() );
        groovydoc(result, d.span());
        return result;
    }

    private Statement mainBlock(Section.Main main) {
        if( main.body().stmts().isEmpty() )
            return EmptyStatement.INSTANCE;
        return sectionBlock(main.body());
    }

    private Statement emits(Section.Emit emit) {
        List<Statement> statements;
        Span span;
        // TODO(java21): pattern switch
        if( emit instanceof Section.EmitValue s ) {
            statements = List.of(outputValue(s.value()));
            span = s.value().span();
        }
        else {
            var outputs = ((Section.EmitNamed) emit).outputs();
            if( outputs.isEmpty() )
                return ast( block(null, List.of()), emit.span() );
            statements = outputs.stream().map(this::namedOutput).toList();
            span = new Span(outputs.get(0).span().start(), outputs.get(outputs.size() - 1).span().end());
        }
        return ast( block(null, statements), span );
    }

    private Statement publishers(Section.Publish publish) {
        var outputs = publish.outputs();
        if( outputs.isEmpty() )
            return ast( block(null, List.of()), publish.span() );
        var statements = outputs.stream().map(this::namedOutput).toList();
        var span = new Span(outputs.get(0).span().start(), outputs.get(outputs.size() - 1).span().end());
        return ast( block(null, statements), span );
    }

    private WorkflowNode codeSnippet(Decl.Snippet s) {
        var stmts = s.body().stmts();
        var statements = stmts.stream().map(this::statement).toList();
        var main = ast( block(new VariableScope(), statements), statements.get(0), statements.get(statements.size() - 1) );
        return new WorkflowNode(null, main);
    }

    private OutputNode outputDeclaration(Decl.WorkflowOutput d) {
        var body = blockStatements(d.body());
        return ast( new OutputNode(d.name().text(), type(d.type()), body), d.span() );
    }

    private FunctionNode functionDef(Decl.Function d) {
        var params = d.params().stream().map(this::parameter).toArray(Parameter[]::new);
        var returnType = d.returnType() != null && !d.legacyReturnType()
            ? type(d.returnType())
            : legacyType(d.returnType());
        var code = blockStatements(d.body());
        var result = ast( new FunctionNode(d.name().text(), returnType, params, code), d.span() );
        groovydoc(result, d.span());
        return result;
    }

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
        var statements = stmts.stream().map(this::statement).toList();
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

    /// STATEMENTS AND TYPES

    @Override
    protected Expression assignment(Expression target, Token op, Expression value) {
        return op != null ? new AssignmentExpression(target, op, value) : new AssignmentExpression(target, value);
    }

    @Override
    protected ClassNode parameterType(Param p) {
        if( p.type() == null )
            return ClassHelper.dynamicType();
        return p.legacyType() ? legacyType(p.type()) : type(p.type());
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
            result.putNodeMetaData(ASTNodeMarker.NULLABLE, Boolean.TRUE);
        return ast( result, named.span() );
    }

    /// HELPERS

    private TokenPosition tokenPosition(int offset) {
        return new TokenPosition(line(offset) - 1, column(offset) - 1);
    }

    /**
     * Attach the doc comment ({@code /** ... *}{@code /}) right before a
     * declaration, if Groovydoc is enabled.
     */
    private void groovydoc(ASTNode node, Span span) {
        if( !groovydocEnabled || !(node instanceof GroovydocHolder holder) )
            return;
        var comments = tokens.comments();
        int lo = 0, hi = comments.size();
        while( lo < hi ) {
            var mid = (lo + hi) >>> 1;
            if( comments.get(mid).span().end() <= span.start() )
                lo = mid + 1;
            else
                hi = mid;
        }
        if( lo == 0 )
            return;
        var comment = comments.get(lo - 1).span();
        for( int i = comment.end(); i < span.start(); i++ ) {
            var c = text.charAt(i);
            if( c != ' ' && c != '\t' && c != '\n' && c != '\r' && c != ';' && c != ',' )
                return;
        }
        var docText = text(comment);
        if( docText.startsWith("/**") )
            node.putNodeMetaData(GroovydocHolder.DOC_COMMENT, new Groovydoc(docText, holder));
    }

}
