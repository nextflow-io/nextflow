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

import java.util.List;

import nextflow.config.ast.ConfigApplyBlockNode;
import nextflow.config.ast.ConfigApplyNode;
import nextflow.config.ast.ConfigAssignNode;
import nextflow.config.ast.ConfigBlockNode;
import nextflow.config.ast.ConfigIncludeNode;
import nextflow.config.ast.ConfigNode;
import nextflow.config.ast.ConfigStatement;
import nextflow.lang.ast.ConfigStmt;
import nextflow.lang.ast.Directive;
import nextflow.lang.ast.Name;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.TypeRef;
import nextflow.lang.parse.Lexer;
import nextflow.lang.parse.Parser;
import nextflow.lang.source.SourceFile;
import nextflow.script.ast.ASTNodeMarker;
import nextflow.script.formatter.Comments;
import nextflow.script.parser.AstConverter;
import org.codehaus.groovy.ast.ClassHelper;
import org.codehaus.groovy.ast.ClassNode;
import org.codehaus.groovy.ast.ModuleNode;
import org.codehaus.groovy.ast.expr.Expression;
import org.codehaus.groovy.ast.stmt.EmptyStatement;
import org.codehaus.groovy.control.SourceUnit;
import org.codehaus.groovy.syntax.Token;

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
public class ConfigAstConverter extends AstConverter {

    public ConfigAstConverter(SourceUnit sourceUnit) {
        super(sourceUnit);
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
        tokens = Lexer.lex(source, false);
        var result = Parser.parseConfig(tokens);
        report(result);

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
