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
package nextflow.config.parser;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.concurrent.atomic.AtomicInteger;

import nextflow.config.ast.ConfigApplyBlockNode;
import nextflow.config.ast.ConfigApplyNode;
import nextflow.config.ast.ConfigAssignNode;
import nextflow.config.ast.ConfigBlockNode;
import nextflow.config.ast.ConfigIncludeNode;
import nextflow.config.ast.ConfigNode;
import nextflow.config.ast.ConfigStatement;
import nextflow.lang.ast.Arg;
import nextflow.lang.ast.Block;
import nextflow.lang.ast.ConfigFile;
import nextflow.lang.ast.ConfigStmt;
import nextflow.lang.ast.Directive;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Name;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.Stmt;
import nextflow.lang.ast.TypeRef;
import nextflow.lang.parse.Lexer;
import nextflow.lang.parse.Parser;
import nextflow.lang.parse.TokenKind;
import nextflow.lang.parse.Tokens;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;
import nextflow.script.ast.ASTNodeMarker;
import nextflow.script.formatter.Comment;
import nextflow.script.formatter.Comments;
import nextflow.script.parser.TokenPosition;
import org.apache.groovy.parser.antlr4.util.StringUtils;
import org.codehaus.groovy.ast.ASTNode;
import org.codehaus.groovy.ast.ClassHelper;
import org.codehaus.groovy.ast.ClassNode;
import org.codehaus.groovy.ast.GenericsType;
import org.codehaus.groovy.ast.ModuleNode;
import org.codehaus.groovy.ast.NodeMetaDataHandler;
import org.codehaus.groovy.ast.Parameter;
import org.codehaus.groovy.ast.VariableScope;
import org.codehaus.groovy.ast.expr.ArgumentListExpression;
import org.codehaus.groovy.ast.expr.BitwiseNegationExpression;
import org.codehaus.groovy.ast.expr.ClassExpression;
import org.codehaus.groovy.ast.expr.ConstantExpression;
import org.codehaus.groovy.ast.expr.EmptyExpression;
import org.codehaus.groovy.ast.expr.Expression;
import org.codehaus.groovy.ast.expr.GStringExpression;
import org.codehaus.groovy.ast.expr.MapEntryExpression;
import org.codehaus.groovy.ast.expr.MapExpression;
import org.codehaus.groovy.ast.expr.MethodCallExpression;
import org.codehaus.groovy.ast.expr.NamedArgumentListExpression;
import org.codehaus.groovy.ast.expr.NotExpression;
import org.codehaus.groovy.ast.expr.PropertyExpression;
import org.codehaus.groovy.ast.expr.RangeExpression;
import org.codehaus.groovy.ast.expr.TupleExpression;
import org.codehaus.groovy.ast.expr.UnaryMinusExpression;
import org.codehaus.groovy.ast.expr.UnaryPlusExpression;
import org.codehaus.groovy.ast.expr.VariableExpression;
import org.codehaus.groovy.ast.stmt.AssertStatement;
import org.codehaus.groovy.ast.stmt.BlockStatement;
import org.codehaus.groovy.ast.stmt.CatchStatement;
import org.codehaus.groovy.ast.stmt.EmptyStatement;
import org.codehaus.groovy.ast.stmt.Statement;
import org.codehaus.groovy.control.MultipleCompilationErrorsException;
import org.codehaus.groovy.control.SourceUnit;
import org.codehaus.groovy.control.messages.SyntaxErrorMessage;
import org.codehaus.groovy.syntax.Numbers;
import org.codehaus.groovy.syntax.SyntaxException;
import org.codehaus.groovy.syntax.Types;

import static org.codehaus.groovy.ast.expr.VariableExpression.THIS_EXPRESSION;
import static org.codehaus.groovy.ast.tools.GeneralUtils.*;

/**
 * Parse a config file with the hand-written parser, and convert the
 * result to the Groovy-based config AST.
 *
 * The Groovy AST is the same as the one built by the former ANTLR-based
 * AST builder, including node positions and metadata.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class ConfigAstConverter {

    public static final String COMMENTS_OPTION = "nextflow.comments";

    private final SourceUnit sourceUnit;

    private final boolean commentsEnabled;

    private SourceFile source;

    private String text;

    private Tokens tokens;

    public ConfigAstConverter(SourceUnit sourceUnit) {
        this.sourceUnit = sourceUnit;
        this.commentsEnabled = Boolean.TRUE.equals(
            sourceUnit.getConfiguration().getOptimizationOptions().get(COMMENTS_OPTION));
    }

    /**
     * Parse the source unit and build its config AST. Syntax errors are
     * added to the error collector of the source unit, which then fails
     * the compilation.
     *
     * @param sourceText
     */
    public ModuleNode buildAST(String sourceText) {
        source = new SourceFile(sourceUnit.getName(), sourceText);
        text = sourceText;
        try {
            return buildAST();
        }
        catch( StackOverflowError e ) {
            var errors = sourceUnit.getErrorCollector();
            errors.addErrorAndContinue(new SyntaxErrorMessage(new SyntaxException("file is nested too deeply", 1, 1), sourceUnit));
            throw new MultipleCompilationErrorsException(errors);
        }
    }

    private ModuleNode buildAST() {
        tokens = Lexer.lex(source, false);
        var result = Parser.parseConfig(tokens);

        var errors = sourceUnit.getErrorCollector();
        var errorCount = 0;
        for( var d : result.diagnostics() ) {
            if( !d.isError() )
                continue;
            errorCount++;
            var span = d.span();
            var message = d.hint() != null ? d.message() + " -- " + d.hint() : d.message();
            var se = new SyntaxException(message, line(span.start()), column(span.start()), line(span.end()), column(span.end()));
            errors.addErrorAndContinue(new SyntaxErrorMessage(se, sourceUnit));
        }
        if( errorCount > 0 )
            throw new MultipleCompilationErrorsException(errors);

        var moduleNode = new ConfigNode(sourceUnit);
        for( var stmt : result.root().stmts() )
            moduleNode.addConfigStatement(configStatement(stmt));

        // NOTE: required to produce a valid script class
        moduleNode.addStatement(EmptyStatement.INSTANCE);

        if( commentsEnabled )
            moduleNode.putNodeMetaData(ASTNodeMarker.COMMENTS, Comments.collect(tokens));

        return moduleNode;
    }

    /// CONFIG STATEMENTS

    private ConfigStatement configStatement(ConfigStmt stmt) {
        // TODO(java21): pattern switch
        if( stmt instanceof ConfigStmt.Include s )
            return ast( new ConfigIncludeNode(expression(s.path())), s.span() );

        if( stmt instanceof ConfigStmt.Assign s ) {
            var names = s.path().stream().map(this::configName).toList();
            return ast( new ConfigAssignNode(names, expression(s.value())), s.span() );
        }

        if( stmt instanceof ConfigStmt.Scope s )
            return ast( new ConfigBlockNode(configName(s.name()), configStatements(s.body())), s.span() );

        if( stmt instanceof ConfigStmt.Selector s )
            return ast( new ConfigBlockNode(s.kind().text(), configName(s.pattern()), configStatements(s.body())), s.span() );

        if( stmt instanceof ConfigStmt.Plugins s ) {
            var statements = s.body().stream().map(this::configApply).toList();
            return ast( new ConfigApplyBlockNode(s.name().text(), statements), s.span() );
        }

        throw new IllegalStateException("Invalid config statement: " + stmt);
    }

    private List<ConfigStatement> configStatements(List<ConfigStmt> stmts) {
        return stmts.stream().map(this::configStatement).toList();
    }

    private ConfigApplyNode configApply(Directive directive) {
        var method = ast( constX(directive.name().text()), directive.name().span() );
        var arguments = arguments(directive.args());
        return ast( new ConfigApplyNode(method, arguments), directive.span() );
    }

    /**
     * A config name is an identifier, keyword, or plain string.
     */
    private String configName(Name name) {
        return isQuoted(name.span())
            ? stringLiteral(text(name.span()))
            : name.text();
    }

    /// STATEMENTS

    private Statement statement(Stmt stmt) {
        // TODO(java21): pattern switch
        if( stmt instanceof Stmt.ExprStmt s )
            return ast( stmt(expressionStatement(s.expr())), s.span() );

        if( stmt instanceof Stmt.Assign s )
            return ast( stmt(ast( binX(expression(s.target()), token(s.op().text, s.target().span().end()), expression(s.value())), s.span() )), s.span() );

        if( stmt instanceof Stmt.VarDecl s )
            return ast( stmt(variableDeclaration(s)), s.span() );

        if( stmt instanceof Stmt.MultiAssign s ) {
            var vars = s.targets().stream().map(t -> (Expression) variable(t.name(), t.span())).toList();
            var tupleSpan = new Span(s.span().start(), closeParen(s.targets().get(s.targets().size() - 1).span().end()));
            var target = ast( new TupleExpression(vars), tupleSpan );
            return ast( stmt(ast( assignX(target, expression(s.value())), s.span() )), s.span() );
        }

        if( stmt instanceof Stmt.If s )
            return ast( ifElseStatement(s), s.span() );

        if( stmt instanceof Stmt.Try s )
            return ast( tryCatchStatement(s), s.span() );

        if( stmt instanceof Stmt.Return s )
            return ast( returnS(s.value() != null ? expression(s.value()) : ConstantExpression.EMPTY_EXPRESSION), s.span() );

        if( stmt instanceof Stmt.Throw s )
            return ast( throwS(expression(s.value())), s.span() );

        if( stmt instanceof Stmt.Assert s ) {
            var condition = ast( boolX(expression(s.cond())), s.cond().span() );
            var result = s.message() != null
                ? new AssertStatement(condition, expression(s.message()))
                : new AssertStatement(condition);
            return ast( result, s.span() );
        }

        throw new IllegalStateException("Invalid statement: " + stmt);
    }

    /**
     * A call without parentheses is converted like a call with
     * parentheses, except for its position.
     */
    private Expression expressionStatement(Expr expr) {
        if( expr instanceof Expr.Call call && isCommand(call) ) {
            var callee = call.receiver() != null
                ? property(call.receiver(), call.access(), call.name(), new Span(call.span().start(), call.name().span().end()))
                : variable(call.name().text(), call.name().span());
            return methodCall(callee, arguments(call.args()));
        }
        return expression(expr);
    }

    /**
     * Whether a call is a command, i.e. a call without parentheses.
     */
    private boolean isCommand(Expr.Call call) {
        if( call.trailing() != null || call.args().isEmpty() )
            return false;
        var i = skipTrivia(call.name().span().end(), false);
        return i < text.length() && text.charAt(i) != '(';
    }

    private Expression variableDeclaration(Stmt.VarDecl s) {
        if( s.tuple() ) {
            var variables = s.names().stream()
                .map(p -> (Expression) variable(p.name().text(), p.name().span()))
                .toList();
            var target = new ArgumentListExpression(variables);
            return ast( declX(target, expression(s.init())), s.span() );
        }
        var name = s.names().get(0).name();
        var target = variable(name.text(), name.span());
        var initializer = s.init() != null
            ? expression(s.init())
            : EmptyExpression.INSTANCE;
        return ast( declX(target, initializer), s.span() );
    }

    private Statement ifElseStatement(Stmt.If s) {
        var condSpan = new Span(openParen(s.span().start() + 2), closeParen(s.cond().span().end()));
        var expression = ast( parenthesized(expression(s.cond())), condSpan );
        var condition = ast( boolX(expression), expression );
        var thenStmt = statementOrBlock(s.then());
        var elseStmt = s.orElse() != null
            ? s.orElse() instanceof Stmt.If elseIf ? ast( ifElseStatement(elseIf), elseIf.span() ) : statementOrBlock((Block) s.orElse())
            : EmptyStatement.INSTANCE;
        var result = ifElseS(condition, thenStmt, elseStmt);
        if( s.orElse() != null ) {
            // the `else` keyword is the only thing between the two branches,
            // and it is needed to tell which branch a comment there belongs to
            var elseOffset = skipTrivia(s.then().span().end(), true);
            result.putNodeMetaData(ASTNodeMarker.ELSE_POSITION, Comment.position(line(elseOffset), column(elseOffset)));
        }
        return result;
    }

    /**
     * A braced block is converted to a block statement. A single
     * statement without braces is converted as is.
     */
    private Statement statementOrBlock(Block block) {
        if( isBraced(block) )
            return blockStatements(block);
        return statement(block.stmts().get(0));
    }

    private boolean isBraced(Block block) {
        return block.span().length() > 0 && text.charAt(block.span().start()) == '{';
    }

    /**
     * Convert the statements of a braced block or closure. The block
     * spans from its first statement to the last separator before the
     * closing brace, as in the ANTLR grammar.
     */
    private BlockStatement blockStatements(Block block) {
        var stmts = block.stmts();
        if( stmts.isEmpty() )
            return block(new VariableScope(), Collections.emptyList());
        var statements = stmts.stream().map(this::statement).toList();
        var start = stmts.get(0).span().start();
        var lastEnd = stmts.get(stmts.size() - 1).span().end();
        var close = isBraced(block) ? block.span().end() - 1 : lastEnd;
        return ast( block(new VariableScope(), statements), new Span(start, separatorsEnd(lastEnd, close)) );
    }

    private Statement tryCatchStatement(Stmt.Try s) {
        var result = tryCatchS(statementOrBlock(s.body()));
        for( var clause : s.catches() ) {
            var types = clause.types().isEmpty()
                ? List.of(ClassHelper.dynamicType())
                : clause.types().stream().map(t -> qualifiedClassName((TypeRef.Named) t, true)).toList();
            for( var type : types ) {
                var variable = ast( param(type, clause.variable().name().text()), clause.variable().name().span() );
                var code = statementOrBlock(clause.body());
                result.addCatch(ast( new CatchStatement(variable, code), clause.span() ));
            }
        }
        return result;
    }

    /// EXPRESSIONS

    private Expression expression(Expr expr) {
        // TODO(java21): pattern switch
        if( expr instanceof Expr.Paren e ) {
            var result = parenthesized(expression(e.expr()));
            return ast( result, e.span() );
        }

        if( expr instanceof Expr.Binary e )
            return ast( binary(e), e.span() );

        if( expr instanceof Expr.Ternary e ) {
            var condition = ast( boolX(expression(e.cond())), e.cond().span() );
            return ast( ternaryX(condition, expression(e.then()), expression(e.orElse())), e.span() );
        }

        if( expr instanceof Expr.Unary e )
            return ast( unary(e), e.span() );

        if( expr instanceof Expr.Cast e )
            return ast( asX(type(e.type(), true), expression(e.expr())), e.span() );

        if( expr instanceof Expr.InstanceOf e ) {
            var right = ast( new ClassExpression(type(e.type(), false)), e.type().span() );
            var op = e.negated() ? "!instanceof" : "instanceof";
            return ast( binX(expression(e.expr()), token(op, e.expr().span().end()), right), e.span() );
        }

        if( expr instanceof Expr.Property e )
            return property(e.receiver(), e.access(), e.name(), e.span());

        if( expr instanceof Expr.Call e )
            return call(e);

        if( expr instanceof Expr.Invoke e ) {
            var caller = expression(e.target());
            var arguments = arguments(e.args());
            // e.g. "m"()
            var result = e.target() instanceof Expr.StrLit
                ? thisMethodCall(caller, arguments)
                : callMethodCall(caller, arguments);
            return ast( result, e.span() );
        }

        if( expr instanceof Expr.Index e ) {
            var lbracket = skipTrivia(e.receiver().span().end(), false);
            var index = ast( expression(e.index()), new Span(lbracket, e.span().end()) );
            return ast( indexX(expression(e.receiver()), index), e.span() );
        }

        if( expr instanceof Expr.Ident e )
            return variable(e.name(), e.span());

        if( expr instanceof Expr.IntLit e )
            return ast( number(Numbers.parseInteger(text(e.span())), e.span()), e.span() );

        if( expr instanceof Expr.FloatLit e )
            return ast( number(Numbers.parseDecimal(text(e.span())), e.span()), e.span() );

        if( expr instanceof Expr.StrLit e )
            return ast( string(e.span()), e.span() );

        if( expr instanceof Expr.InterpStr e )
            return ast( gstring(e), e.span() );

        if( expr instanceof Expr.BoolLit e )
            return ast( constX(e.value()), e.span() );

        if( expr instanceof Expr.NullLit e )
            return ast( constX(null), e.span() );

        if( expr instanceof Expr.ListLit e ) {
            var result = listX(e.elements().stream().map(this::expression).toList());
            if( !e.elements().isEmpty() && hasTrailingComma(e.elements().get(e.elements().size() - 1).span().end()) )
                result.putNodeMetaData(ASTNodeMarker.TRAILING_COMMA, Boolean.TRUE);
            return ast( result, e.span() );
        }

        if( expr instanceof Expr.MapLit e )
            return ast( map(e), e.span() );

        if( expr instanceof Expr.Closure e )
            return ast( closure(e), e.span() );

        if( expr instanceof Expr.New e ) {
            var arguments = arguments(e.args());
            var result = ctorX(type(e.type(), true), arguments);
            return ast( result, e.span() );
        }

        throw new IllegalStateException("Invalid expression: " + expr);
    }

    private Expression parenthesized(Expression expression) {
        expression.getNodeMetaData(ASTNodeMarker.INSIDE_PARENTHESES_LEVEL, k -> new AtomicInteger()).getAndAdd(1);
        return expression;
    }

    private Expression binary(Expr.Binary e) {
        var left = expression(e.left());
        var right = expression(e.right());
        if( e.op() == Expr.BinaryOp.RANGE )
            return new RangeExpression(left, right, true);
        if( e.op() == Expr.BinaryOp.RANGE_EXCLUSIVE )
            return new RangeExpression(left, right, false, true);
        if( e.op() == Expr.BinaryOp.ELVIS )
            return elvisX(left, right);
        return binX(left, token(e.op().text, e.left().span().end()), right);
    }

    private Expression unary(Expr.Unary e) {
        var operand = expression(e.operand());
        return switch( e.op() ) {
            case NOT -> new NotExpression(operand);
            case BIT_NOT -> new BitwiseNegationExpression(operand);
            case NEG -> new UnaryMinusExpression(operand);
            case POS -> new UnaryPlusExpression(operand);
        };
    }

    private Expression variable(String name, Span span) {
        return ast( varX(name), span );
    }

    private Expression property(Expr receiver, Expr.Access access, Name name, Span span) {
        var property = memberName(name);
        var safe = access == Expr.Access.SAFE || access == Expr.Access.SPREAD;
        var result = new PropertyExpression(expression(receiver), property, safe);
        if( access == Expr.Access.SPREAD )
            result.setSpreadSafe(true);
        return ast( result, span );
    }

    private Expression memberName(Name name) {
        if( isQuoted(name.span()) )
            return ast( string(name.span()), name.span() );
        return ast( constX(name.text()), name.span() );
    }

    private Expression call(Expr.Call e) {
        Expression callee;
        int calleeEnd;
        if( e.receiver() != null ) {
            var span = new Span(e.span().start(), e.name().span().end());
            callee = property(e.receiver(), e.access(), e.name(), span);
        }
        else {
            callee = variable(e.name().text(), e.name().span());
        }
        calleeEnd = e.name().span().end();

        Expression result = callee;
        var hasParens = text.charAt(skipTrivia(calleeEnd, false)) == '(';
        if( hasParens ) {
            var arguments = arguments(e.args());
            var argsEnd = e.trailing() != null
                ? previousNonTrivia(e.trailing().span().start())
                : e.span().end();
            result = ast( methodCall(callee, arguments), new Span(e.span().start(), argsEnd) );
        }
        if( e.trailing() != null ) {
            var closure = expression(e.trailing());
            result = ast( closureCall(result, closure), new Span(e.span().start(), e.span().end()) );
        }
        return result;
    }

    private Expression closureCall(Expression expression, Expression closure) {
        if( expression instanceof MethodCallExpression mce ) {
            // normal arguments, e.g. 1, 2
            var arguments = (ArgumentListExpression) mce.getArguments();
            arguments.addExpression(closure);
            return mce;
        }

        var arguments = ast( args(closure), closure );

        // e.g. obj.m { }
        if( expression instanceof PropertyExpression pe )
            return propMethodCall(pe, arguments);

        // e.g. m { }
        return thisMethodCall(expression, arguments);
    }

    private Expression methodCall(Expression caller, Expression arguments) {
        // e.g. obj.a(1, 2)
        if( caller instanceof PropertyExpression pe )
            return propMethodCall(pe, arguments);

        // e.g. m()
        return thisMethodCall(caller, arguments);
    }

    private Expression propMethodCall(PropertyExpression caller, Expression arguments) {
        var result = callX(caller.getObjectExpression(), caller.getProperty(), arguments);
        result.setImplicitThis(false);
        result.setSafe(caller.isSafe());
        result.setSpreadSafe(caller.isSpreadSafe());

        // method call obj*.m() -> safe=false and spreadSafe=true
        // property access obj*.p -> safe=true and spreadSafe=true
        if( caller.isSpreadSafe() )
            result.setSafe(false);

        return ast( result, caller, arguments );
    }

    private Expression thisMethodCall(Expression caller, Expression arguments) {
        var object = THIS_EXPRESSION;
        object.setColumnNumber(caller.getColumnNumber());
        object.setLineNumber(caller.getLineNumber());

        var name = caller instanceof VariableExpression ve
            ? ast( constX(ve.getText()), ve )
            : caller;

        return ast( callX(object, name, arguments), caller, arguments );
    }

    private Expression callMethodCall(Expression caller, Expression arguments) {
        var call = callX(caller, "call", arguments);
        call.setImplicitThis(false);
        return ast( call, caller, arguments );
    }

    /**
     * Convert call arguments. Named arguments are collected into a
     * named argument list, which is the first argument.
     */
    private Expression arguments(List<Arg> args) {
        if( args.isEmpty() )
            return new ArgumentListExpression();

        var arguments = new ArrayList<Expression>();
        var namedArgs = new ArrayList<MapEntryExpression>();

        for( var arg : args ) {
            if( arg instanceof Expr.NamedArg na ) {
                var key = memberName(na.name());
                namedArgs.add(ast( new MapEntryExpression(key, expression(na.value())), na.span() ));
            }
            else {
                arguments.add(expression((Expr) arg));
            }
        }

        if( !namedArgs.isEmpty() )
            arguments.add(0, new NamedArgumentListExpression(namedArgs));

        var span = new Span(args.get(0).span().start(), args.get(args.size() - 1).span().end());
        var result = ast( args(arguments), span );
        if( hasTrailingComma(span.end()) )
            result.putNodeMetaData(ASTNodeMarker.TRAILING_COMMA, Boolean.TRUE);
        return result;
    }

    private Expression map(Expr.MapLit e) {
        if( e.entries().isEmpty() )
            return new MapExpression();

        var entries = e.entries().stream()
            .map(entry -> ast( entryX(mapKey(entry.key()), expression(entry.value())), entry.span() ))
            .toList();
        var result = mapX(entries);
        if( hasTrailingComma(e.entries().get(e.entries().size() - 1).span().end()) )
            result.putNodeMetaData(ASTNodeMarker.TRAILING_COMMA, Boolean.TRUE);
        return result;
    }

    /**
     * A map key is a name, a keyword, a literal, or a parenthesized
     * expression. A name or keyword becomes a string constant.
     */
    private Expression mapKey(Expr key) {
        if( key instanceof Expr.StrLit sl && !isQuoted(sl.span()) )
            return ast( constX(sl.value()), sl.span() );
        return expression(key);
    }

    private Expression closure(Expr.Closure e) {
        var params = e.params().isEmpty()
            ? Parameter.EMPTY_ARRAY
            : e.params().stream().map(this::parameter).toArray(Parameter[]::new);
        var body = e.body();
        var code = body.stmts().isEmpty()
            ? block(new VariableScope(), Collections.emptyList())
            : ast( block(new VariableScope(), body.stmts().stream().map(this::statement).toList()),
                new Span(body.span().start(), separatorsEnd(body.span().end(), e.span().end() - 1)) );
        return closureX(params, code);
    }

    private Parameter parameter(Param p) {
        var name = p.name().text();
        var defaultValue = p.value() != null
            ? expression(p.value())
            : null;
        var result = ast( param(ClassHelper.dynamicType(), name, defaultValue), p.span() );
        var start = p.name().span().start();
        result.putNodeMetaData("_START_NAME", new TokenPosition(line(start) - 1, column(start) - 1));
        return result;
    }

    /// LITERALS

    private ConstantExpression number(Number value, Span span) {
        var result = constX(value, true);
        result.putNodeMetaData(ASTNodeMarker.VERBATIM_TEXT, text(span));
        return result;
    }

    private ConstantExpression string(Span span) {
        var verbatim = text(span);
        var result = constX(stringLiteral(verbatim));
        result.putNodeMetaData(ASTNodeMarker.VERBATIM_TEXT, verbatim);
        return result;
    }

    private static String stringLiteral(String text) {
        var startsWithSlash = text.startsWith(SLASH_STR);

        if( text.startsWith(TSQ_STR) || text.startsWith(TDQ_STR) ) {
            text = StringUtils.removeCR(text);
            text = StringUtils.trimQuotations(text, 3);
        }
        else if( text.startsWith(SQ_STR) || text.startsWith(DQ_STR) || startsWithSlash ) {
            // the slashy string can span rows, so we have to remove CR for it
            if( startsWithSlash )
                text = StringUtils.removeCR(text);
            text = StringUtils.trimQuotations(text, 1);
        }

        var slashyType = startsWithSlash
            ? StringUtils.SLASHY
            : StringUtils.NONE_SLASHY;

        return StringUtils.replaceEscapes(text, slashyType);
    }

    private Expression gstring(Expr.InterpStr e) {
        var beginQuotation = text.startsWith(TDQ_STR, e.span().start()) ? TDQ_STR : DQ_STR;
        var verbatimText = stringLiteral(tokenText(e.span()));
        var strings = new ArrayList<ConstantExpression>();
        var values = new ArrayList<Expression>();
        var appendEmptyString = true;

        for( var part : e.parts() ) {
            if( part instanceof Expr.Text t ) {
                var raw = text(t.span());
                var string = constX(stringLiteral(beginQuotation + raw + beginQuotation));
                string.putNodeMetaData(ASTNodeMarker.VERBATIM_TEXT, raw);
                strings.add(ast( string, t.span() ));
                appendEmptyString = false;
            }
            else if( part instanceof Expr.Interp i ) {
                // insert empty strings so that there are n+1 strings for n values
                if( appendEmptyString )
                    strings.add(constX(""));
                var value = expression(i.expr());
                // a `$name` path spans the `$`
                if( !text.startsWith("${", i.span().start()) )
                    ast( value, i.span() );
                values.add(value);
                appendEmptyString = true;
            }
        }

        var result = new GStringExpression(verbatimText, strings, values);
        result.putNodeMetaData(ASTNodeMarker.QUOTE_CHAR, beginQuotation);
        return result;
    }

    /// TYPES

    private ClassNode type(TypeRef type, boolean allowProxy) {
        var named = (TypeRef.Named) type;
        var name = named.name().text();
        if( isPrimitive(name) && named.args().isEmpty() ) {
            var classNode = ClassHelper.make(name).getPlainNodeReference(false);
            return ast( classNode, named.name().span() );
        }
        var classNode = qualifiedClassName(named, allowProxy);
        if( !named.args().isEmpty() )
            classNode.setGenericsTypes( typeArguments(named.args()) );
        return classNode;
    }

    private ClassNode qualifiedClassName(TypeRef.Named type, boolean allowProxy) {
        var name = type.name().text();
        var classNode = ClassHelper.make(name);
        if( name.contains(".") )
            classNode.putNodeMetaData(ASTNodeMarker.FULLY_QUALIFIED, true);

        if( classNode.isUsingGenerics() && allowProxy ) {
            var proxy = ClassHelper.makeWithoutCaching(classNode.getName());
            proxy.setRedirect(classNode);
            return proxy;
        }

        return ast( classNode, type.name().span() );
    }

    private GenericsType[] typeArguments(List<TypeRef> args) {
        return args.stream()
            .map(t -> ast( new GenericsType(type(t, true)), t.span() ))
            .toArray(GenericsType[]::new);
    }

    private static boolean isPrimitive(String name) {
        return switch( name ) {
            case "boolean", "char", "byte", "short", "int", "long", "float", "double" -> true;
            default -> false;
        };
    }

    /// HELPERS

    private org.codehaus.groovy.syntax.Token token(String text, int searchFrom) {
        var offset = skipTrivia(searchFrom, true);
        if( !this.text.startsWith(text, offset) )
            offset = searchFrom;
        var type = Types.lookup(text, Types.ANY);
        return new org.codehaus.groovy.syntax.Token( type, text, line(offset), column(offset) );
    }

    /**
     * The text of a span as the concatenation of its ANTLR tokens, i.e.
     * without the whitespace between tokens.
     *
     * @param span
     */
    private String tokenText(Span span) {
        var sb = new StringBuilder();
        var i = firstToken(span.start());
        var prevEnd = span.start();
        while( i < tokens.count() && tokens.start(i) < span.end() ) {
            if( tokens.kind(i) != TokenKind.NL ) {
                appendGap(sb, prevEnd, tokens.start(i));
                sb.append(text, tokens.start(i), tokens.end(i));
                prevEnd = tokens.end(i);
            }
            i++;
        }
        return sb.toString();
    }

    /**
     * Append the newlines and comments between two tokens, which the
     * ANTLR lexer emitted as tokens, and skip the whitespace.
     */
    private void appendGap(StringBuilder sb, int start, int end) {
        var i = start;
        while( i < end ) {
            var c = text.charAt(i);
            if( c == ' ' || c == '\t' ) {
                i++;
            }
            else if( c == '\\' && i + 1 < end && (text.charAt(i + 1) == '\n' || text.charAt(i + 1) == '\r') ) {
                i += text.startsWith("\r\n", i + 1) ? 3 : 2;
            }
            else {
                sb.append(c);
                i++;
            }
        }
    }

    private int firstToken(int offset) {
        int lo = 0, hi = tokens.count() - 1;
        while( lo < hi ) {
            var mid = (lo + hi) >>> 1;
            if( tokens.start(mid) < offset )
                lo = mid + 1;
            else
                hi = mid;
        }
        return lo;
    }

    /**
     * The offset of the first character at or after {@code offset} that is
     * not whitespace or a comment, optionally skipping newlines.
     */
    private int skipTrivia(int offset, boolean newlines) {
        var i = offset;
        var n = text.length();
        while( i < n ) {
            var c = text.charAt(i);
            if( c == ' ' || c == '\t' || (newlines && (c == '\n' || c == '\r')) ) {
                i++;
            }
            else if( c == '\\' && i + 1 < n && (text.charAt(i + 1) == '\n' || text.charAt(i + 1) == '\r') ) {
                i += text.startsWith("\r\n", i + 1) ? 3 : 2;
            }
            else if( text.startsWith("//", i) && newlines ) {
                while( i < n && text.charAt(i) != '\n' )
                    i++;
            }
            else if( text.startsWith("/*", i) ) {
                var end = text.indexOf("*/", i + 2);
                i = end < 0 ? n : end + 2;
            }
            else {
                break;
            }
        }
        return i;
    }

    /**
     * The offset after the last character before {@code offset} that is
     * not whitespace.
     */
    private int previousNonTrivia(int offset) {
        var i = offset;
        while( i > 0 && (text.charAt(i - 1) == ' ' || text.charAt(i - 1) == '\t' || text.charAt(i - 1) == '\n' || text.charAt(i - 1) == '\r') )
            i--;
        return i;
    }

    /**
     * The end of the separators (newlines, semicolons, and comments)
     * between the end of the last statement of a block and the
     * closing brace.
     */
    private int separatorsEnd(int lastEnd, int close) {
        var i = close;
        while( i > lastEnd ) {
            var c = text.charAt(i - 1);
            if( c == ' ' || c == '\t' )
                i--;
            else if( c == '\n' && i - 2 >= lastEnd && text.charAt(i - 2) == '\\' )
                i -= 2;
            else if( c == '\n' && i - 3 >= lastEnd && text.charAt(i - 2) == '\r' && text.charAt(i - 3) == '\\' )
                i -= 3;
            else
                break;
        }
        return Math.max(i, lastEnd);
    }

    private int openParen(int offset) {
        return skipTrivia(offset, true);
    }

    private int closeParen(int offset) {
        var i = skipTrivia(offset, true);
        return i < text.length() && text.charAt(i) == ')' ? i + 1 : offset;
    }

    private boolean hasTrailingComma(int offset) {
        var i = skipTrivia(offset, true);
        return i < text.length() && text.charAt(i) == ',';
    }

    private boolean isQuoted(Span span) {
        if( span.length() == 0 )
            return false;
        var c = text.charAt(span.start());
        return c == '\'' || c == '"' || c == '/';
    }

    private String text(Span span) {
        return text.substring(span.start(), span.end());
    }

    private int line(int offset) {
        return source.line(offset);
    }

    private int column(int offset) {
        return source.column(offset);
    }

    private <T extends ASTNode> T ast(T node, Span span) {
        node.setLineNumber(line(span.start()));
        node.setColumnNumber(column(span.start()));
        node.setLastLineNumber(line(span.end()));
        node.setLastColumnNumber(column(span.end()));
        return node;
    }

    private static <T extends ASTNode> T ast(T node, ASTNode source) {
        node.setLineNumber(source.getLineNumber());
        node.setColumnNumber(source.getColumnNumber());
        node.setLastLineNumber(source.getLastLineNumber());
        node.setLastColumnNumber(source.getLastColumnNumber());
        return node;
    }

    private static <T extends ASTNode> T ast(T node, ASTNode start, ASTNode stop) {
        node.setLineNumber(start.getLineNumber());
        node.setColumnNumber(start.getColumnNumber());
        node.setLastLineNumber(stop.getLastLineNumber());
        node.setLastColumnNumber(stop.getLastColumnNumber());
        return node;
    }

    private static final String SLASH_STR = "/";
    private static final String TDQ_STR = "\"\"\"";
    private static final String TSQ_STR = "'''";
    private static final String SQ_STR = "'";
    private static final String DQ_STR = "\"";

}
