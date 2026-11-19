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

package nextflow.config.parser.v2;

import java.util.ArrayList;
import java.util.List;
import java.util.function.Function;
import java.util.function.Supplier;
import java.util.stream.Collectors;

import nextflow.config.ConfigClosurePlaceholder;
import nextflow.lang.ast.ConfigStmt;
import nextflow.lang.ast.Directive;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Name;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.TypeRef;
import nextflow.lang.resolve.ConfigModule;
import nextflow.lang.resolve.Resolution;
import nextflow.script.parser.v2.GroovyTranslator;
import org.codehaus.groovy.ast.ClassHelper;
import org.codehaus.groovy.ast.ClassNode;
import org.codehaus.groovy.ast.ModuleNode;
import org.codehaus.groovy.ast.VariableScope;
import org.codehaus.groovy.ast.expr.ClosureExpression;
import org.codehaus.groovy.ast.expr.ConstantExpression;
import org.codehaus.groovy.ast.expr.Expression;
import org.codehaus.groovy.ast.expr.ListExpression;
import org.codehaus.groovy.ast.expr.MapExpression;
import org.codehaus.groovy.ast.expr.MethodCallExpression;
import org.codehaus.groovy.ast.expr.PropertyExpression;
import org.codehaus.groovy.ast.expr.VariableExpression;
import org.codehaus.groovy.ast.stmt.EmptyStatement;
import org.codehaus.groovy.ast.stmt.Statement;
import org.codehaus.groovy.syntax.Token;

import static org.codehaus.groovy.ast.expr.VariableExpression.THIS_EXPRESSION;
import static org.codehaus.groovy.ast.tools.GeneralUtils.*;

/**
 * Translate a config file into the statements of a Groovy script that
 * builds the config with {@link ConfigDsl}:
 *
 * <pre>
 * process.cpus = 2          ->  assign(['process', 'cpus'], 2)
 * process { ... }           ->  block('process') { ... }
 * withLabel: 'big' { ... }  ->  withLabel('big') { ... }
 * includeConfig 'x.config'  ->  includeConfig('x.config')
 * plugins { id 'x' }        ->  block('plugins') { id('x') }
 * </pre>
 *
 * <p>Optionally, references to secrets are replaced with their name (so
 * that printing the config does not disclose them), and closures assigned
 * to settings are replaced with their source text.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class ConfigTranslator extends GroovyTranslator {

    private final ConfigModule config;

    private final boolean stripSecrets;

    private final boolean renderClosureAsString;

    private boolean inInclude;

    /**
     * @param config a well-formed config file
     * @param resolution the resolution of the config file
     * @param classResolver find a class of the runtime by its qualified name, or null
     * @param stripSecrets replace references to secrets with their name
     * @param renderClosureAsString replace closures assigned to settings with their source text
     */
    public ConfigTranslator(ConfigModule config, Resolution resolution, Function<String,ClassNode> classResolver, boolean stripSecrets, boolean renderClosureAsString) {
        super(config.source(), config.tokens(), resolution, classResolver);
        this.config = config;
        this.stripSecrets = stripSecrets;
        this.renderClosureAsString = renderClosureAsString;
    }

    /**
     * Add the statements of the config file to the statement block of a
     * module.
     *
     * @param module
     */
    public void translate(ModuleNode module) {
        module.addStatement(EmptyStatement.INSTANCE);
        for( var stmt : config.root().stmts() )
            module.addStatement(configStatement(stmt));
    }

    /// CONFIG STATEMENTS

    private Statement configStatement(ConfigStmt stmt) {
        // TODO(java21): pattern switch
        if( stmt instanceof ConfigStmt.Include s )
            return stmt(callThisX("includeConfig", args(includeArgument(() -> expression(s.path())))));

        if( stmt instanceof ConfigStmt.Assign s ) {
            var names = s.path().stream().map(name -> (Expression) constX(configName(name))).collect(Collectors.toCollection(ArrayList::new));
            var value = expression(s.value());
            if( renderClosureAsString )
                value = closuresToString(value);
            return stmt(callThisX("assign", args(listX(names), value)));
        }

        if( stmt instanceof ConfigStmt.Scope s )
            return configBlock("block", configName(s.name()), nestedStatements(s.body()));

        if( stmt instanceof ConfigStmt.Selector s )
            return configBlock(s.kind().text(), configName(s.pattern()), nestedStatements(s.body()));

        if( stmt instanceof ConfigStmt.Plugins s )
            return configBlock("block", s.name().text(), s.body().stream().map(d -> (Statement) stmt(apply(d))).collect(Collectors.toCollection(ArrayList::new)));

        throw new IllegalStateException("Invalid config statement: " + stmt);
    }

    /**
     * The statements of a scope or selector. A plugins block is only
     * applied at the top level, so it is dropped here (e.g. in a profile).
     */
    private List<Statement> nestedStatements(List<ConfigStmt> stmts) {
        return stmts.stream()
            .filter(stmt -> !(stmt instanceof ConfigStmt.Plugins))
            .map(this::configStatement)
            .collect(Collectors.toCollection(ArrayList::new));
    }

    private Statement configBlock(String method, String name, List<Statement> statements) {
        var code = block(new VariableScope(), statements);
        return stmt(callThisX(method, args(constX(name), closureX(null, code))));
    }

    private Expression apply(Directive directive) {
        var method = ast( constX(directive.name().text()), directive.name().span() );
        return ast( new MethodCallExpression(THIS_EXPRESSION, method, arguments(directive.args())), directive.span() );
    }

    /**
     * A config name is an identifier, keyword, or plain string.
     */
    private String configName(Name name) {
        return isQuoted(name.span())
            ? stringLiteral(text(name.span()))
            : name.text();
    }

    /// SECRETS

    @Override
    protected Expression expressionStatement(Expr expr) {
        return isIncludeCall(expr) ? includeArgument(() -> super.expressionStatement(expr)) : super.expressionStatement(expr);
    }

    /**
     * Replace a reference to a secret with its name, except in the
     * argument of a config include, which needs the value and is not kept
     * in the config.
     */
    @Override
    protected Expression expression(Expr expr) {
        if( isIncludeCall(expr) )
            return includeArgument(() -> super.expression(expr));
        var result = super.expression(expr);
        if( stripSecrets && !inInclude && expr instanceof Expr.Property && result instanceof PropertyExpression pe && isSecret(pe) )
            return rewrite(constX("secrets." + pe.getPropertyAsString()), pe);
        return result;
    }

    private static boolean isIncludeCall(Expr expr) {
        return expr instanceof Expr.Call call && "includeConfig".equals(call.name().text());
    }

    private Expression includeArgument(Supplier<Expression> action) {
        var previous = inInclude;
        inInclude = true;
        try {
            return action.get();
        }
        finally {
            inInclude = previous;
        }
    }

    private static boolean isSecret(PropertyExpression node) {
        return node.getObjectExpression() instanceof VariableExpression ve
            && "secrets".equals(ve.getText())
            && node.getProperty() instanceof ConstantExpression;
    }

    /// CLOSURES AS STRINGS

    /**
     * Replace any closure in the value of a setting -- the value itself, or
     * an element of a list or map literal at any depth (e.g.
     * {@code publishDir = [[path: {...}], ...]}) -- with a placeholder that
     * keeps its source text.
     */
    private Expression closuresToString(Expression node) {
        if( node instanceof ClosureExpression ce )
            return ctorX(ClassHelper.make(ConfigClosurePlaceholder.class), args(constX(sourceText(ce))));
        if( node instanceof ListExpression le ) {
            var items = le.getExpressions();
            for( int i = 0; i < items.size(); i++ )
                items.set(i, closuresToString(items.get(i)));
        }
        else if( node instanceof MapExpression me ) {
            for( var entry : me.getMapEntryExpressions() )
                entry.setValueExpression(closuresToString(entry.getValueExpression()));
        }
        return node;
    }

    /**
     * The source text of a node, with LF line endings.
     */
    private String sourceText(Expression node) {
        var builder = new StringBuilder();
        var colBegin = Math.max(node.getColumnNumber() - 1, 0);
        var colEnd = Math.max(node.getLastColumnNumber() - 1, 0);
        var lineFirst = node.getLineNumber();
        var lineLast = node.getLastLineNumber();
        for( int i = lineFirst; i <= lineLast; i++ ) {
            var line = source.lineText(i);
            if( i == lineFirst ) {
                builder.append(i == lineLast ? line.substring(colBegin, colEnd) : line.substring(colBegin));
            }
            else {
                builder.append('\n');
                builder.append(i == lineLast ? line.substring(0, colEnd) : line);
            }
        }
        return builder.toString();
    }

    /// STATEMENTS AND TYPES

    @Override
    protected Expression assignment(Expression target, Token op, Expression value) {
        return op != null ? binX(target, op, value) : assignX(target, value);
    }

    /**
     * Variables are untyped in a config file.
     */
    @Override
    protected Expression declaredVariable(Param p) {
        return variable(p.name().text(), p.name().span());
    }

    @Override
    protected ClassNode type(TypeRef type) {
        if( type == null )
            return ClassHelper.dynamicType();
        return createdName((TypeRef.Named) type);
    }

    @Override
    protected ClassNode classType(TypeRef type) {
        var named = (TypeRef.Named) type;
        var name = named.name().text();
        if( isPrimitive(name) && named.args().isEmpty() )
            return ast( ClassHelper.make(name).getPlainNodeReference(false), named.name().span() );
        var classNode = qualifiedClassName(named, false);
        if( !named.args().isEmpty() )
            classNode.setGenericsTypes( typeArguments(named.args()) );
        return classNode;
    }

}
