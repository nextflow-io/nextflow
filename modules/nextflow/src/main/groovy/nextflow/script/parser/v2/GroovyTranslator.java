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

import java.util.ArrayList;
import java.util.Collections;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.function.Function;
import java.util.stream.Collectors;

import nextflow.lang.ast.Arg;
import nextflow.lang.ast.Block;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Name;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.Stmt;
import nextflow.lang.ast.TypeRef;
import nextflow.lang.parse.TokenKind;
import nextflow.lang.parse.Tokens;
import nextflow.lang.resolve.Resolution;
import nextflow.lang.resolve.Symbol;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;
import nextflow.lang.types.TypeDecl;
import org.apache.groovy.parser.antlr4.util.StringUtils;
import org.codehaus.groovy.ast.ASTNode;
import org.codehaus.groovy.ast.ClassHelper;
import org.codehaus.groovy.ast.ClassNode;
import org.codehaus.groovy.ast.GenericsType;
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
import org.codehaus.groovy.syntax.Numbers;
import org.codehaus.groovy.syntax.Token;
import org.codehaus.groovy.syntax.Types;

import static org.codehaus.groovy.ast.expr.VariableExpression.THIS_EXPRESSION;
import static org.codehaus.groovy.ast.tools.GeneralUtils.*;

/**
 * Base class of the translators from the AST of the hand-written parser
 * and the results of its analysis to the Groovy AST that the runtime
 * compiles, which translate the statements and expressions that scripts
 * and config files share.
 *
 * <p>The result is plain Groovy: class names are resolved from the
 * analysis, comparisons are delegated to {@code nextflow.util.LangHelpers}
 * (so that paths compare correctly), and GStrings are converted to strings.
 * Subclasses translate the declarations and add their own rewrites (e.g.
 * {@link #rewrite}, {@link #expression} overrides).
 *
 * <p>Node positions follow the spans of the former ANTLR grammars, which
 * differ from the spans of the new AST in a few places, so they are
 * recovered from the source text. They are used for errors, stack traces,
 * and the source text of config closures. An expression that is rewritten
 * (e.g. a comparison) is positioned as the former AST transformations left
 * it: the rewritten node is not positioned, and positioning it positions
 * the expression before the rewrite instead (see {@link #rewrite}).
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public abstract class GroovyTranslator {

    // the runtime classes of stdlib declarations that are not the runtime class itself
    private static final Map<Class<?>,String> RUNTIME_CLASSES = Map.of(
        nextflow.script.types.Duration.class, "nextflow.util.Duration",
        nextflow.script.types.MemoryUnit.class, "nextflow.util.MemoryUnit",
        nextflow.script.types.VersionNumber.class, "nextflow.util.VersionNumber"
    );

    protected final SourceFile source;

    protected final String text;

    protected final Tokens tokens;

    protected final Resolution resolution;

    private final Function<String,ClassNode> classResolver;

    private final Map<ASTNode,ASTNode> rewrites = new IdentityHashMap<>();

    private int gstringDepth;

    // whether comparisons and GStrings are rewritten
    private boolean rewriting = true;

    /**
     * @param source
     * @param tokens
     * @param resolution
     * @param classResolver find a class of the runtime by its qualified name
     *     (e.g. a class of a dependency, which the analysis does not know), or null
     */
    protected GroovyTranslator(SourceFile source, Tokens tokens, Resolution resolution, Function<String,ClassNode> classResolver) {
        this.source = source;
        this.text = source.text();
        this.tokens = tokens;
        this.resolution = resolution;
        this.classResolver = classResolver;
    }

    /// STATEMENTS

    protected Statement statement(Stmt stmt) {
        // TODO(java21): pattern switch
        if( stmt instanceof Stmt.ExprStmt s )
            return ast( stmt(expressionStatement(s.expr())), s.span() );

        if( stmt instanceof Stmt.Assign s )
            return ast( stmt(assignment(s)), s.span() );

        if( stmt instanceof Stmt.VarDecl s )
            return ast( stmt(variableDeclaration(s)), s.span() );

        if( stmt instanceof Stmt.MultiAssign s ) {
            var vars = s.targets().stream().map(t -> (Expression) variable(t.name(), t.span())).collect(Collectors.toCollection(ArrayList::new));
            var tupleSpan = new Span(s.span().start(), closeParen(s.targets().get(s.targets().size() - 1).span().end()));
            var target = ast( new TupleExpression(vars), tupleSpan );
            return ast( stmt(ast( assignment(target, null, expression(s.value())), s.span() )), s.span() );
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

        if( stmt instanceof Stmt.Labeled s ) {
            var result = statement(s.stmt());
            result.addStatementLabel(s.label().text());
            return result;
        }

        throw new IllegalStateException("Invalid statement: " + stmt);
    }

    /**
     * A call without parentheses is translated like a call with
     * parentheses, except for its position.
     */
    protected Expression expressionStatement(Expr expr) {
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
    protected boolean isCommand(Expr.Call call) {
        if( call.trailing() != null || call.args().isEmpty() )
            return false;
        var i = skipTrivia(call.name().span().end(), false);
        return i < text.length() && text.charAt(i) != '(';
    }

    private Expression assignment(Stmt.Assign s) {
        var target = s.target();
        var op = token(s.op().text, s.target().span().end());
        // e.g. (a) = 1
        if( target instanceof Expr.Paren p && p.expr() instanceof Expr.Ident ) {
            var tuple = ast( new TupleExpression(expression(target)), target.span() );
            return ast( assignment(tuple, op, expression(s.value())), s.span() );
        }
        return ast( assignment(expression(target), op, expression(s.value())), s.span() );
    }

    /**
     * An assignment expression. {@code op} is null for the assignment of
     * a multiple assignment.
     */
    protected abstract Expression assignment(Expression target, Token op, Expression value);

    private Expression variableDeclaration(Stmt.VarDecl s) {
        if( s.tuple() ) {
            var variables = s.names().stream()
                .map(p -> (Expression) declaredVariable(p))
                .collect(Collectors.toCollection(ArrayList::new));
            var target = new ArgumentListExpression(variables);
            return ast( declX(target, expression(s.init())), s.span() );
        }
        var target = declaredVariable(s.names().get(0));
        var initializer = s.init() != null
            ? expression(s.init())
            : EmptyExpression.INSTANCE;
        return ast( declX(target, initializer), s.span() );
    }

    /**
     * A declared variable: {@code name: Type}, or the Groovy-style
     * {@code Type name}.
     */
    protected Expression declaredVariable(Param p) {
        var name = p.name().text();
        if( p.legacyType() ) {
            var result = ast( varX(name), p.name().span() );
            result.setType(ClassHelper.dynamicType());
            return result;
        }
        var span = p.type() != null ? new Span(p.span().start(), p.type().span().end()) : p.name().span();
        return ast( varX(name, type(p.type())), span );
    }

    private Statement ifElseStatement(Stmt.If s) {
        var condSpan = new Span(openParen(s.span().start() + 2), closeParen(s.cond().span().end()));
        var condition = ast( boolX(ast( expression(s.cond()), condSpan )), condSpan );
        var thenStmt = statementOrBlock(s.then());
        var elseStmt = s.orElse() != null
            ? s.orElse() instanceof Stmt.If elseIf ? ast( ifElseStatement(elseIf), elseIf.span() ) : statementOrBlock((Block) s.orElse())
            : EmptyStatement.INSTANCE;
        return ifElseS(condition, thenStmt, elseStmt);
    }

    /**
     * A braced block is translated to a block statement. A single
     * statement without braces is translated as is.
     */
    protected Statement statementOrBlock(Block block) {
        if( isBraced(block) )
            return blockStatements(block);
        return statement(block.stmts().get(0));
    }

    protected boolean isBraced(Block block) {
        return block.span().length() > 0 && text.charAt(block.span().start()) == '{';
    }

    /**
     * Translate the statements of a braced block or closure. The block
     * spans from its first statement to the last separator before the
     * closing brace, as in the ANTLR grammar.
     */
    protected BlockStatement blockStatements(Block block) {
        var stmts = block.stmts();
        if( stmts.isEmpty() )
            return block(new VariableScope(), Collections.emptyList());
        var statements = stmts.stream().map(this::statement).collect(Collectors.toCollection(ArrayList::new));
        var start = stmts.get(0).span().start();
        var lastEnd = stmts.get(stmts.size() - 1).span().end();
        var close = isBraced(block) ? block.span().end() - 1 : lastEnd;
        return ast( block(new VariableScope(), statements), new Span(start, separatorsEnd(lastEnd, close)) );
    }

    /**
     * A multi-catch is a catch clause per type. A catch without a type
     * catches any {@code Exception}.
     */
    private Statement tryCatchStatement(Stmt.Try s) {
        var result = tryCatchS(statementOrBlock(s.body()));
        for( var clause : s.catches() ) {
            var types = clause.types().isEmpty()
                ? List.of(ClassHelper.dynamicType())
                : clause.types().stream().map(t -> qualifiedClassName((TypeRef.Named) t, true)).collect(Collectors.toCollection(ArrayList::new));
            for( var type : types ) {
                var variable = ast( param(type, clause.variable().name().text()), clause.variable().name().span() );
                if( clause.types().isEmpty() )
                    variable.setType(ClassHelper.make(Exception.class));
                var code = statementOrBlock(clause.body());
                result.addCatch(ast( new CatchStatement(variable, code), clause.span() ));
            }
        }
        return result;
    }

    /// EXPRESSIONS

    protected Expression expression(Expr expr) {
        // TODO(java21): pattern switch
        if( expr instanceof Expr.Paren e )
            return ast( expression(e.expr()), e.span() );

        if( expr instanceof Expr.Binary e )
            return binary(e);

        if( expr instanceof Expr.Ternary e ) {
            var condition = ast( boolX(expression(e.cond())), e.cond().span() );
            return ast( ternaryX(condition, expression(e.then()), expression(e.orElse())), e.span() );
        }

        if( expr instanceof Expr.Unary e )
            return ast( unary(e), e.span() );

        if( expr instanceof Expr.Cast e )
            return ast( asX(type(e.type()), expression(e.expr())), e.span() );

        if( expr instanceof Expr.InstanceOf e ) {
            var right = ast( new ClassExpression(classType(e.type())), e.type().span() );
            var op = e.negated() ? "!instanceof" : "instanceof";
            return ast( binX(expression(e.expr()), token(op, e.expr().span().end()), right), e.span() );
        }

        if( expr instanceof Expr.Property e ) {
            var type = classRef(e);
            if( type != null )
                return ast( new ClassExpression(type), e.span() );
            return property(e.receiver(), e.access(), e.name(), e.span());
        }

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

        if( expr instanceof Expr.Ident e ) {
            var type = classRef(e);
            if( type != null )
                return ast( new ClassExpression(type), e.span() );
            return variable(e.name(), e.span());
        }

        if( expr instanceof Expr.IntLit e )
            return ast( constX(Numbers.parseInteger(text(e.span())), true), e.span() );

        if( expr instanceof Expr.FloatLit e )
            return ast( constX(Numbers.parseDecimal(text(e.span())), true), e.span() );

        if( expr instanceof Expr.StrLit e )
            return ast( string(e.span()), e.span() );

        if( expr instanceof Expr.InterpStr e )
            return gstringToString(ast( gstring(e), e.span() ));

        if( expr instanceof Expr.BoolLit e )
            return ast( constX(e.value()), e.span() );

        if( expr instanceof Expr.NullLit e )
            return ast( constX(null), e.span() );

        if( expr instanceof Expr.ListLit e )
            return ast( listX(e.elements().stream().map(this::expression).collect(Collectors.toCollection(ArrayList::new))), e.span() );

        if( expr instanceof Expr.MapLit e )
            return ast( map(e), e.span() );

        if( expr instanceof Expr.Closure e )
            return ast( closure(e), e.span() );

        if( expr instanceof Expr.New e ) {
            var arguments = arguments(e.args());
            var result = ctorX(createdName((TypeRef.Named) e.type()), arguments);
            return ast( result, e.span() );
        }

        throw new IllegalStateException("Invalid expression: " + expr);
    }

    /**
     * A comparison is delegated to {@code nextflow.util.LangHelpers}, which compares
     * paths correctly ({@code Path} is {@code Comparable}, so Groovy would
     * compare paths with {@code compareTo}).
     */
    private Expression binary(Expr.Binary e) {
        var left = expression(e.left());
        var right = expression(e.right());
        var helper = switch( e.op() ) {
            case EQ, NE -> "compareEqual";
            case LT -> "compareLessThan";
            case LE -> "compareLessThanEqual";
            case GT -> "compareGreaterThan";
            case GE -> "compareGreaterThanEqual";
            default -> null;
        };
        if( helper != null && rewriting ) {
            var original = ast( binX(left, token(e.op().text, e.left().span().end()), right), e.span() );
            Expression result = callX(classX(ClassHelper.makeWithoutCaching("nextflow.util.LangHelpers")), helper, args(left, right));
            if( e.op() == Expr.BinaryOp.NE )
                result = notX(result);
            return rewrite(result, original);
        }
        if( e.op() == Expr.BinaryOp.RANGE )
            return ast( new RangeExpression(left, right, true), e.span() );
        if( e.op() == Expr.BinaryOp.RANGE_EXCLUSIVE )
            return ast( new RangeExpression(left, right, false, true), e.span() );
        if( e.op() == Expr.BinaryOp.ELVIS )
            return ast( elvisX(left, right), e.span() );
        return ast( binX(left, token(e.op().text, e.left().span().end()), right), e.span() );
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

    protected VariableExpression variable(String name, Span span) {
        return ast( varX(name), span );
    }

    protected PropertyExpression property(Expr receiver, Expr.Access access, Name name, Span span) {
        var property = memberName(name);
        var safe = access == Expr.Access.SAFE || access == Expr.Access.SPREAD;
        var result = new PropertyExpression(expression(receiver), property, safe);
        if( access == Expr.Access.SPREAD )
            result.setSpreadSafe(true);
        return ast( result, span );
    }

    protected Expression memberName(Name name) {
        if( isQuoted(name.span()) )
            return ast( string(name.span()), name.span() );
        return ast( constX(name.text()), name.span() );
    }

    protected Expression call(Expr.Call e) {
        Expression callee;
        if( e.receiver() != null ) {
            var span = new Span(e.span().start(), e.name().span().end());
            callee = property(e.receiver(), e.access(), e.name(), span);
        }
        else {
            callee = variable(e.name().text(), e.name().span());
        }
        var calleeEnd = e.name().span().end();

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

    protected Expression methodCall(Expression caller, Expression arguments) {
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

    protected Expression thisMethodCall(Expression caller, Expression arguments) {
        var name = caller instanceof VariableExpression ve
            ? ast( constX(ve.getText()), ve )
            : caller;
        return ast( callX(THIS_EXPRESSION, name, arguments), caller, arguments );
    }

    private Expression callMethodCall(Expression caller, Expression arguments) {
        var call = callX(caller, "call", arguments);
        call.setImplicitThis(false);
        return ast( call, caller, arguments );
    }

    /**
     * Translate call arguments. Named arguments are collected into a
     * named argument list, which is the first argument.
     */
    protected Expression arguments(List<Arg> args) {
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
        return ast( args(arguments), span );
    }

    private Expression map(Expr.MapLit e) {
        if( e.entries().isEmpty() )
            return new MapExpression();

        var entries = e.entries().stream()
            .map(entry -> ast( entryX(mapKey(entry.key()), expression(entry.value())), entry.span() ))
            .collect(Collectors.toCollection(ArrayList::new));
        return mapX(entries);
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

    /**
     * A closure has an empty parameter array both with and without
     * {@code ->}, i.e. an implicit {@code it} parameter.
     */
    private Expression closure(Expr.Closure e) {
        var params = e.params().isEmpty()
            ? Parameter.EMPTY_ARRAY
            : e.params().stream().map(this::parameter).toArray(Parameter[]::new);
        var body = e.body();
        var code = body.stmts().isEmpty()
            ? block(new VariableScope(), Collections.emptyList())
            : ast( block(new VariableScope(), body.stmts().stream().map(this::statement).collect(Collectors.toCollection(ArrayList::new))),
                new Span(body.span().start(), separatorsEnd(body.span().end(), e.span().end() - 1)) );
        return closureX(params, code);
    }

    /**
     * A closure or function parameter.
     */
    protected Parameter parameter(Param p) {
        var name = p.name().text();
        var defaultValue = p.value() != null
            ? expression(p.value())
            : null;
        return ast( param(parameterType(p), name, defaultValue), p.span() );
    }

    /**
     * The type of a closure or function parameter.
     */
    protected ClassNode parameterType(Param p) {
        return ClassHelper.dynamicType();
    }

    /// LITERALS

    protected ConstantExpression string(Span span) {
        return constX(stringLiteral(text(span)));
    }

    protected static String stringLiteral(String text) {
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

    private GStringExpression gstring(Expr.InterpStr e) {
        var beginQuotation = text.startsWith(TDQ_STR, e.span().start()) ? TDQ_STR : DQ_STR;
        var verbatimText = stringLiteral(tokenText(e.span()));
        var strings = new ArrayList<ConstantExpression>();
        var values = new ArrayList<Expression>();
        var appendEmptyString = true;

        for( var part : e.parts() ) {
            if( part instanceof Expr.Text t ) {
                var raw = text(t.span());
                var string = constX(stringLiteral(beginQuotation + raw + beginQuotation));
                strings.add(ast( string, t.span() ));
                appendEmptyString = false;
            }
            else if( part instanceof Expr.Interp i ) {
                // insert empty strings so that there are n+1 strings for n values
                if( appendEmptyString )
                    strings.add(constX(""));
                gstringDepth++;
                var value = expression(i.expr());
                gstringDepth--;
                // a `$name` path spans the `$`
                if( !text.startsWith("${", i.span().start()) )
                    ast( value, i.span() );
                values.add(value);
                appendEmptyString = true;
            }
        }

        return new GStringExpression(verbatimText, strings, values);
    }

    /**
     * Convert a GString to a string, so that it is equal to a string with
     * the same text, e.g. {@code "${'hello'}" == 'hello'}. A GString inside
     * the value of another one is not converted, since it is converted
     * with the outer one.
     */
    protected Expression gstringToString(GStringExpression node) {
        if( gstringDepth > 0 || !rewriting )
            return node;
        return rewrite(callX(node, "toString", new ArgumentListExpression()), node);
    }

    /// TYPES

    /**
     * A type annotation, or the dynamic type if there is none.
     */
    protected abstract ClassNode type(TypeRef type);

    /**
     * The type of {@code instanceof}.
     */
    protected abstract ClassNode classType(TypeRef type);

    /**
     * The type of a constructor call.
     */
    protected ClassNode createdName(TypeRef.Named type) {
        var name = type.name().text();
        if( isPrimitive(name) && type.args().isEmpty() )
            return ast( ClassHelper.make(name).getPlainNodeReference(false), type.name().span() );
        var result = qualifiedClassName(type, true);
        if( !type.args().isEmpty() )
            result.setGenericsTypes( typeArguments(type.args()) );
        return result;
    }

    /**
     * A class named by a type annotation, resolved to the class of the
     * analysis.
     *
     * @param type
     * @param allowProxy whether a generic class of Groovy's cache is
     *     returned as an unpositioned proxy
     */
    protected ClassNode qualifiedClassName(TypeRef.Named type, boolean allowProxy) {
        var name = type.name().text();
        var cached = ClassHelper.make(name);
        if( cached.isUsingGenerics() && allowProxy ) {
            var proxy = ClassHelper.makeWithoutCaching(cached.getName());
            proxy.setRedirect(cached);
            return proxy;
        }
        // a class of Groovy's cache is shared, so it must not be positioned
        var result = cached;
        if( cached.isResolved() ) {
            result = cached.getPlainNodeReference();
            result.setGenericsTypes(cached.getGenericsTypes());
        }
        else {
            var resolved = resolvedClass(type);
            if( resolved != null )
                result.setRedirect(resolved);
        }
        return ast( result, type.name().span() );
    }

    protected GenericsType[] typeArguments(List<TypeRef> args) {
        return args.stream()
            .map(t -> ast( new GenericsType(t instanceof TypeRef.Wildcard ? ClassHelper.dynamicType() : type(t)), t.span() ))
            .toArray(GenericsType[]::new);
    }

    protected static boolean isPrimitive(String name) {
        return switch( name ) {
            case "boolean", "char", "byte", "short", "int", "long", "float", "double" -> true;
            default -> false;
        };
    }

    /**
     * The resolved class of a type annotation, or null if the analysis did
     * not resolve it.
     */
    private ClassNode resolvedClass(TypeRef.Named type) {
        var decl = resolution.typeDecls().get(type);
        return decl != null ? classNode(decl) : null;
    }

    /**
     * The class that a name or a qualified name in an expression refers
     * to, or null if it is not a class.
     *
     * <p>A qualified name that the analysis does not know (e.g. a class of
     * the runtime) is a class only if the runtime has it, otherwise it is a
     * property chain, e.g. {@code meta.id.Foo} in a dynamic process setting.
     */
    private ClassNode classRef(Expr expr) {
        var symbol = resolution.refs().get(expr);
        TypeDecl decl = null;
        if( symbol instanceof Symbol.Builtin b )
            decl = b.type();
        else if( symbol instanceof Symbol.TopLevel t )
            decl = t.type();
        if( decl == null )
            return null;
        var resolved = classNode(decl);
        if( resolved == null && expr instanceof Expr.Property )
            return null;
        var name = writtenName(expr);
        // a class of Groovy's cache is shared, but a class expression does not position it
        var cached = ClassHelper.make(name);
        if( cached.isResolved() )
            return cached;
        var result = ClassHelper.makeWithoutCaching(name);
        result.setRedirect(resolved != null ? resolved : ClassHelper.makeWithoutCaching(decl.qualifiedName()));
        return result;
    }

    /**
     * The name of a class as written: a name or a qualified name.
     */
    private static String writtenName(Expr expr) {
        while( expr instanceof Expr.Paren p )
            expr = p.expr();
        if( expr instanceof Expr.Property p )
            return writtenName(p.receiver()) + "." + p.name().text();
        return ((Expr.Ident) expr).name();
    }

    /**
     * The class of a type of the analysis, or null if the runtime does
     * not have it.
     */
    protected ClassNode classNode(TypeDecl decl) {
        var c = decl.javaClass();
        if( c != null && !RUNTIME_CLASSES.containsKey(c) )
            return ClassHelper.make(c);
        var name = c != null ? RUNTIME_CLASSES.get(c) : decl.qualifiedName();
        return classResolver != null ? classResolver.apply(name) : null;
    }

    /// HELPERS

    /**
     * Translate an expression without rewriting comparisons and GStrings.
     *
     * @param expr
     */
    protected Expression expressionWithoutRewrites(Expr expr) {
        var previous = rewriting;
        rewriting = false;
        try {
            return expression(expr);
        }
        finally {
            rewriting = previous;
        }
    }

    /**
     * Record that an expression replaces another one, which has the
     * position of the expression.
     *
     * @param result the rewritten expression, which is not positioned
     * @param original the expression before the rewrite
     */
    protected <T extends ASTNode> T rewrite(T result, ASTNode original) {
        rewrites.put(result, original);
        return result;
    }

    /**
     * The node that has the position of a node: the expression before
     * the rewrite, if the node was rewritten.
     */
    protected ASTNode positioned(ASTNode node) {
        var original = rewrites.get(node);
        return original != null ? positioned(original) : node;
    }

    protected Token token(String text, int searchFrom) {
        var offset = skipTrivia(searchFrom, true);
        if( !this.text.startsWith(text, offset) )
            offset = searchFrom;
        var type = Types.lookup(text, Types.ANY);
        return new Token( type, text, line(offset), column(offset) );
    }

    /**
     * The text of a span as the concatenation of its ANTLR tokens, i.e.
     * without the whitespace between tokens.
     *
     * @param span
     */
    protected String tokenText(Span span) {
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
    protected int skipTrivia(int offset, boolean newlines) {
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
    protected int previousNonTrivia(int offset) {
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
    protected int separatorsEnd(int lastEnd, int close) {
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

    protected int openParen(int offset) {
        return skipTrivia(offset, true);
    }

    protected int closeParen(int offset) {
        var i = skipTrivia(offset, true);
        return i < text.length() && text.charAt(i) == ')' ? i + 1 : offset;
    }

    protected boolean isQuoted(Span span) {
        if( span.length() == 0 )
            return false;
        var c = text.charAt(span.start());
        return c == '\'' || c == '"' || c == '/';
    }

    protected String text(Span span) {
        return text.substring(span.start(), span.end());
    }

    protected int line(int offset) {
        return source.line(offset);
    }

    protected int column(int offset) {
        return source.column(offset);
    }

    protected <T extends ASTNode> T ast(T node, Span span) {
        var target = positioned(node);
        target.setLineNumber(line(span.start()));
        target.setColumnNumber(column(span.start()));
        target.setLastLineNumber(line(span.end()));
        target.setLastColumnNumber(column(span.end()));
        return node;
    }

    protected <T extends ASTNode> T ast(T node, ASTNode source) {
        return ast(node, source, source);
    }

    protected <T extends ASTNode> T ast(T node, ASTNode start, ASTNode stop) {
        var target = positioned(node);
        start = positioned(start);
        stop = positioned(stop);
        target.setLineNumber(start.getLineNumber());
        target.setColumnNumber(start.getColumnNumber());
        target.setLastLineNumber(stop.getLastLineNumber());
        target.setLastColumnNumber(stop.getLastColumnNumber());
        return node;
    }

    private static final String SLASH_STR = "/";
    private static final String TDQ_STR = "\"\"\"";
    private static final String TSQ_STR = "'''";
    private static final String SQ_STR = "'";
    private static final String DQ_STR = "\"";

}
