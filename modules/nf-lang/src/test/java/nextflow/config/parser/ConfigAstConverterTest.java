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
import nextflow.config.ast.ConfigAssignNode;
import nextflow.config.ast.ConfigBlockNode;
import nextflow.config.ast.ConfigIncludeNode;
import nextflow.config.ast.ConfigNode;
import nextflow.config.control.ConfigParser;
import nextflow.script.ast.ASTNodeMarker;
import nextflow.test.TestUtils;
import org.codehaus.groovy.ast.expr.BinaryExpression;
import org.codehaus.groovy.ast.expr.ClosureExpression;
import org.codehaus.groovy.ast.expr.ConstantExpression;
import org.codehaus.groovy.ast.expr.GStringExpression;
import org.codehaus.groovy.ast.expr.MethodCallExpression;
import org.codehaus.groovy.ast.expr.PropertyExpression;
import org.codehaus.groovy.ast.stmt.BlockStatement;
import org.codehaus.groovy.ast.stmt.ExpressionStatement;
import org.codehaus.groovy.syntax.SyntaxException;
import org.codehaus.groovy.syntax.Types;
import org.junit.jupiter.api.Test;

import static nextflow.test.TestUtils.assertErrors;
import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.tuple;

/**
 * Specifies the config AST built by {@link ConfigAstConverter} and the
 * syntax errors that it reports.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class ConfigAstConverterTest {

    private static List<SyntaxException> check(String contents) {
        return TestUtils.check(new ConfigParser(), contents);
    }

    private static ConfigNode parse(String contents) {
        var parser = new ConfigParser();
        var source = parser.parse("nextflow.config", contents);
        assertThat(TestUtils.getErrors(source)).isEmpty();
        return (ConfigNode) source.getAST();
    }

    @Test
    void convertStatements() {
        var ast = parse("""
            includeConfig 'base.config'
            process.cpus = 2
            process {
                withLabel: big { memory = 64.GB }
            }
            plugins {
                id 'nf-schema@2.5.1'
            }
            """);
        var stmts = ast.getConfigStatements();
        assertThat(stmts).hasSize(4);
        assertThat(stmts.get(0)).isInstanceOf(ConfigIncludeNode.class);
        assertThat(((ConfigAssignNode) stmts.get(1)).names).containsExactly("process", "cpus");
        var block = (ConfigBlockNode) stmts.get(2);
        assertThat(block.name).isEqualTo("process");
        assertThat(block.getLineNumber()).isEqualTo(3);
        assertThat(block.getColumnNumber()).isEqualTo(1);
        assertThat(block.getLastLineNumber()).isEqualTo(5);
        assertThat(block.getLastColumnNumber()).isEqualTo(2);
        var selector = (ConfigBlockNode) block.statements.get(0);
        assertThat(selector.kind).isEqualTo("withLabel");
        assertThat(selector.name).isEqualTo("big");
        var plugins = (ConfigApplyBlockNode) stmts.get(3);
        assertThat(plugins.statements).hasSize(1);
        assertThat(plugins.statements.get(0).getMethodAsString()).isEqualTo("id");
    }

    @Test
    void acceptLegacyConfigForms() {
        // a brace on the next line, a lowercase selector, '$' in a name, and a float without a leading zero
        var ast = parse("""
            executor
            {
                $slurm {
                    queueSize = 10
                }
            }
            process {
                withlabel: 'big' { cpus = 2 }
                withName: 'FOO'
                {
                    cpus = { task.attempt >= .80 ? 1 : 2 }
                }
            }
            """);
        var executor = (ConfigBlockNode) ast.getConfigStatements().get(0);
        assertThat(executor.name).isEqualTo("executor");
        assertThat(((ConfigBlockNode) executor.statements.get(0)).name).isEqualTo("$slurm");
        var process = (ConfigBlockNode) ast.getConfigStatements().get(1);
        assertThat(((ConfigBlockNode) process.statements.get(0)).kind).isEqualTo("withlabel");
        assertThat(((ConfigBlockNode) process.statements.get(1)).kind).isEqualTo("withName");
    }

    @Test
    void convertClosures() {
        var ast = parse("""
            process.ext.args = { "--prefix ${meta.id}" }
            process.cpus = { x ->
                x * 2
            }
            """);
        var args = (ClosureExpression) ((ConfigAssignNode) ast.getConfigStatements().get(0)).value;
        assertThat(args.getParameters()).isEmpty();
        var code = (BlockStatement) args.getCode();
        var stmt = (ExpressionStatement) code.getStatements().get(0);
        var gstring = (GStringExpression) stmt.getExpression();
        assertThat(gstring.getStrings()).extracting(ConstantExpression::getValue).containsExactly("--prefix ");
        assertThat(gstring.getValues().get(0)).isInstanceOf(PropertyExpression.class);
        assertThat(gstring.<String>getNodeMetaData(ASTNodeMarker.QUOTE_CHAR)).isEqualTo("\"");

        var cpus = (ClosureExpression) ((ConfigAssignNode) ast.getConfigStatements().get(1)).value;
        assertThat(cpus.getParameters()).extracting(p -> p.getName()).containsExactly("x");
        // the block spans the statements and the newline before the closing brace
        var block = cpus.getCode();
        assertThat(block.getLineNumber()).isEqualTo(3);
        assertThat(block.getLastLineNumber()).isEqualTo(4);
        assertThat(block.getLastColumnNumber()).isEqualTo(1);
    }

    @Test
    void convertClosureCall() {
        var ast = parse("""
            includeConfig ({ 'extra.config' }())
            """);
        var include = (ConfigIncludeNode) ast.getConfigStatements().get(0);
        var call = (MethodCallExpression) include.source;
        assertThat(call.getMethodAsString()).isEqualTo("call");
        assertThat(call.getObjectExpression()).isInstanceOf(ClosureExpression.class);
        assertThat(call.isImplicitThis()).isFalse();
    }

    @Test
    void convertNumbers() {
        var ast = parse("""
            a = 0x1F
            b = 017
            c = 0b101
            d = 1_000
            e = 10L
            f = 1.5
            g = .5
            h = 1e3
            """);
        assertThat(ast.getConfigStatements())
            .extracting(stmt -> ((ConstantExpression) ((ConfigAssignNode) stmt).value).getValue())
            .containsExactly(31, 15, 5, 1000, 10L, new java.math.BigDecimal("1.5"), new java.math.BigDecimal(".5"), new java.math.BigDecimal("1e3"));
    }

    @Test
    void convertUnsignedRightShift() {
        var ast = parse("""
            a = 8 >>> 1
            b = { x -> x >>>= 1 }
            """);
        var a = (BinaryExpression) ((ConfigAssignNode) ast.getConfigStatements().get(0)).value;
        assertThat(a.getOperation().getType()).isEqualTo(Types.RIGHT_SHIFT_UNSIGNED);
        var b = (ClosureExpression) ((ConfigAssignNode) ast.getConfigStatements().get(1)).value;
        var stmt = (ExpressionStatement) ((BlockStatement) b.getCode()).getStatements().get(0);
        assertThat(((BinaryExpression) stmt.getExpression()).getOperation().getType()).isEqualTo(Types.RIGHT_SHIFT_UNSIGNED_EQUAL);
    }

    @Test
    void reportDeepNesting() {
        var errors = check("a = " + "[".repeat(100_000) + "]".repeat(100_000));
        assertErrors(errors, tuple(1, 505, "the code is nested too deeply -- the maximum depth of nested expressions and blocks is 500"));
    }

    @Test
    void reportInvalidSyntax() {
        var errors = check("""
            process {
                cpus = 4
                memory 8.GB
            }
            """);
        assertErrors(errors, tuple(3, 5, "expected a config setting, found identifier 'memory' -- a setting is written 'name = value'"));
    }

    @Test
    void reportIfStatementAtTopLevel() {
        var errors = check("""
            if( true ) {
                process.cpus = 8
            }
            else {
                process.cpus = 4
            }
            """);
        assertErrors(errors, tuple(1, 1, "expected a config setting, found 'if' -- config files have no variables or statements; use a closure for a dynamic setting"));
    }

    @Test
    void reportIfStatementInConfigBlock() {
        var errors = check("""
            process {
                withName: 'HELLO' {
                    if( true ) {
                        cpus = 8
                    }
                    else {
                        cpus = 4
                    }
                }
            }
            """);
        assertErrors(errors, tuple(3, 9, "expected a config setting, found 'if' -- config files have no variables or statements; use a closure for a dynamic setting"));
    }

    @Test
    void reportTryCatchAtTopLevel() {
        var errors = check("""
            try {
                includeConfig 'http://example.com/nextflow.config'
            }
            catch( Exception e ) {
            }
            """);
        assertErrors(errors, tuple(1, 1, "expected a config setting, found 'try' -- config files have no variables or statements; use a closure for a dynamic setting"));
    }

    @Test
    void reportVariableDeclarationAtTopLevel() {
        var errors = check("""
            def trace_timestamp = new Date().format('yyyy-MM-dd_HH-mm-ss')
            """);
        assertErrors(errors, tuple(1, 1, "expected a config setting, found 'def' -- config files have no variables or statements; use a closure for a dynamic setting"));
    }

    @Test
    void reportAllSyntaxErrors() {
        var errors = check("""
            def x = 1
            process.cpus = 2
            def y = 2
            """);
        assertErrors(errors,
            tuple(1, 1, "expected a config setting, found 'def' -- config files have no variables or statements; use a closure for a dynamic setting"),
            tuple(3, 1, "expected a config setting, found 'def' -- config files have no variables or statements; use a closure for a dynamic setting"));
    }

    @Test
    void reportUnmatchedClosingBracket() {
        var errors = check("""
            process.cpus = 2
            }
            """);
        assertErrors(errors, tuple(2, 1, "expected a config setting, found '}'"));
    }

    @Test
    void reportUnexpectedEndOfFile() {
        var errors = check("""
            process {
                withName: 'FOO' {
                    ext.args = '--foo'

                withName: 'BAR' {
                    ext.args = '--bar'
                }
            }
            """);
        assertErrors(errors, tuple(1, 9, "unclosed '{' -- add the missing '}'"));
    }

    @Test
    void reportGroovyKeywordAsName() {
        var errors = check("""
            process.ext.args = { class }
            params.x = [for: 1]
            """);
        assertErrors(errors,
            tuple(1, 22, "'class' cannot be used as a name -- Nextflow reserves the keywords of Groovy: use another name"),
            tuple(2, 13, "'for' loops are not supported -- iterate with a collection method, e.g. 'xs.each { x -> ... }'"));
    }

    @Test
    void reportInvalidEscapeSequence() {
        var errors = check("""
            params.x = 'a\\.b'
            """);
        assertErrors(errors, tuple(1, 14, "invalid escape sequence '\\.'" + ESCAPE_HINT));

        // an invalid escape in a gstring fragment after an interpolation
        errors = check("""
            params.x = "${params.y}/res\\q.txt"
            """);
        assertErrors(errors, tuple(1, 28, "invalid escape sequence '\\q'" + ESCAPE_HINT));

        // valid escapes and slashy strings should not be flagged
        errors = check("""
            params.x = 'a\\n\\t\\\\\\u00e9\\101b'
            params.y = /a\\.b/
            """);
        assertThat(errors).isEmpty();
    }

    private static final String ESCAPE_HINT = " -- valid escapes are \\b \\t \\n \\f \\r \\s \\\" \\' \\\\ \\$ \\uXXXX and octal \\0 to \\377; write a literal backslash as '\\\\'";

}
