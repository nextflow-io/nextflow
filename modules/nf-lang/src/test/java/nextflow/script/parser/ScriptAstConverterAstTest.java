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

import groovy.lang.GroovyClassLoader;
import groovy.lang.groovydoc.Groovydoc;
import groovy.lang.groovydoc.GroovydocHolder;
import nextflow.script.ast.ASTNodeMarker;
import nextflow.script.ast.AssignmentExpression;
import nextflow.script.ast.ProcessNodeV1;
import nextflow.script.ast.ProcessNodeV2;
import nextflow.script.ast.ScriptNode;
import nextflow.script.control.LazyErrorCollector;
import nextflow.script.control.ScriptParser;
import nextflow.test.TestUtils;
import org.codehaus.groovy.ast.ASTNode;
import org.codehaus.groovy.ast.expr.ArgumentListExpression;
import org.codehaus.groovy.ast.expr.ClosureExpression;
import org.codehaus.groovy.ast.expr.DeclarationExpression;
import org.codehaus.groovy.ast.expr.MethodCallExpression;
import org.codehaus.groovy.ast.expr.TupleExpression;
import org.codehaus.groovy.ast.expr.UnaryMinusExpression;
import org.codehaus.groovy.ast.stmt.BlockStatement;
import org.codehaus.groovy.ast.stmt.ExpressionStatement;
import org.codehaus.groovy.control.CompilerConfiguration;
import org.codehaus.groovy.control.SourceUnit;
import org.codehaus.groovy.control.messages.WarningMessage;
import org.junit.jupiter.api.Test;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * Specifies the script AST built by {@link ScriptAstConverter}: the
 * Groovy-based AST of the former ANTLR-based AST builder.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class ScriptAstConverterAstTest {

    private static SourceUnit source(String contents) {
        var parser = new ScriptParser();
        return parser.parse("main.nf", contents);
    }

    private static ScriptNode parse(String contents) {
        var source = source(contents);
        assertThat(TestUtils.getErrors(source)).isEmpty();
        return (ScriptNode) source.getAST();
    }

    private static ExpressionStatement firstStatement(ScriptNode ast) {
        var main = (BlockStatement) ast.getEntry().main;
        return (ExpressionStatement) main.getStatements().get(0);
    }

    @Test
    void closuresWithAndWithoutArrowHaveNoParameters() {
        var ast = parse("""
            workflow {
                a = { -> 1 }
                b = { 1 }
            }
            """);
        var main = (BlockStatement) ast.getEntry().main;
        for( var stmt : main.getStatements() ) {
            var assign = (AssignmentExpression) ((ExpressionStatement) stmt).getExpression();
            var closure = (ClosureExpression) assign.getRightExpression();
            assertThat(closure.getParameters()).isEmpty();
        }
    }

    @Test
    void featureFlagAppliesToTheProcessesAfterIt() {
        var ast = parse("""
            process A {
                script:
                ''
            }

            nextflow.enable.types = true

            process B {
                script:
                ''
            }
            """);
        assertThat(ast.getProcesses().get(0)).isInstanceOf(ProcessNodeV1.class);
        assertThat(ast.getProcesses().get(1)).isInstanceOf(ProcessNodeV2.class);
        assertThat(ast.isTypingEnabled()).isTrue();
    }

    @Test
    void scriptWithoutDeclarationsIsTheEntryWorkflow() {
        var ast = parse("""
            x = 1
            println x
            """);
        assertThat(ast.getEntry()).isNotNull();
        assertThat(ast.getEntry().isCodeSnippet()).isTrue();
        assertThat(((BlockStatement) ast.getEntry().main).getStatements()).hasSize(2);
    }

    @Test
    void mixedStatementsAreConvertedWithAnError() {
        var source = source("""
            println 'Hello'

            workflow W {
                main:
                println 'W'
            }
            """);
        assertThat(TestUtils.getErrors(source)).hasSize(1);
        var ast = (ScriptNode) source.getAST();
        assertThat(ast).isNotNull();
        assertThat(ast.getEntry()).isNull();
        assertThat(ast.getWorkflows()).hasSize(2);
    }

    @Test
    void syntaxErrorProducesNoAst() {
        var source = source("""
            workflow {
                foo(1 2)
            }
            """);
        assertThat(TestUtils.getErrors(source)).hasSize(1);
        assertThat(source.getAST()).isNull();
    }

    @Test
    void directivesAreCalls() {
        var ast = parse("""
            process P {
                debug
                cpus -1
                memory { 2.GB }

                script:
                ''
            }
            """);
        var directives = ((BlockStatement) ((ProcessNodeV1) ast.getProcesses().get(0)).directives).getStatements();
        var calls = directives.stream().map(s -> (MethodCallExpression) ((ExpressionStatement) s).getExpression()).toList();
        assertThat(calls).extracting(MethodCallExpression::getMethodAsString).containsExactly("debug", "cpus", "memory");
        assertThat(((ArgumentListExpression) calls.get(0).getArguments()).getExpressions()).isEmpty();
        assertThat(((ArgumentListExpression) calls.get(1).getArguments()).getExpression(0)).isInstanceOf(UnaryMinusExpression.class);
        assertThat(((ArgumentListExpression) calls.get(2).getArguments()).getExpression(0)).isInstanceOf(ClosureExpression.class);
    }

    @Test
    void parenthesizedNameIsATupleTarget() {
        var assign = (AssignmentExpression) firstStatement(parse("""
            workflow {
                (x) = [1]
            }
            """)).getExpression();
        assertThat(assign.getLeftExpression()).isInstanceOf(TupleExpression.class);
    }

    @Test
    void legacyTypeIsKeptAsText() {
        var decl = (DeclarationExpression) firstStatement(parse("""
            workflow {
                Map<String, Integer> m = [:]
            }
            """)).getExpression();
        assertThat(decl.getVariableExpression().getType().<String>getNodeMetaData(ASTNodeMarker.LEGACY_TYPE)).isEqualTo("Map<String,Integer>");
    }

    @Test
    void warningsAreReportedAtTheirToken() {
        var source = source("""
            process P {
                when:
                true

                script:
                ''
            }
            """);
        var warnings = source.getErrorCollector().getWarnings();
        assertThat(warnings).hasSize(1);
        var warning = (WarningMessage) warnings.get(0);
        assertThat(warning.getMessage()).startsWith("The `when` section is deprecated");
        assertThat(warning.getContext().getStartLine()).isEqualTo(2);
        assertThat(warning.getContext().getStartColumn()).isEqualTo(5);
    }

    @Test
    void shebangAndComments() {
        var ast = parse("""
            #!/usr/bin/env nextflow
            // a comment
            workflow {
            }
            """);
        assertThat(ast.getShebang()).isEqualTo("#!/usr/bin/env nextflow");
        assertThat(ast.<Object>getNodeMetaData(ASTNodeMarker.COMMENTS)).isNotNull();
    }

    @Test
    void docCommentsAreAttachedWhenGroovydocIsEnabled() {
        var config = new CompilerConfiguration();
        config.setPluginFactory(new ScriptParserPluginFactory());
        config.getOptimizationOptions().put(CompilerConfiguration.GROOVYDOC, true);
        var contents = """
            nextflow.enable.types = true

            params {
                /** The input */
                input: Path
            }

            /** A record */
            record Sample {
                /** The id */
                id: String
            }

            /**
             * Say hello
             */
            def hello(name: String) -> String {
                "Hello ${name}"
            }

            /** Not a doc comment of the workflow */
            def other() {
            }

            // a line comment
            workflow {
            }
            """;
        var source = new SourceUnit("main.nf", contents, config, new GroovyClassLoader(), new LazyErrorCollector(config));
        source.parse();
        source.buildAST();
        var ast = (ScriptNode) source.getAST();
        assertThat(doc(ast.getParams().declarations[0])).isEqualTo("/** The input */");
        var record = ast.getTypes().get(0);
        assertThat(doc(record)).isEqualTo("/** A record */");
        assertThat(doc(record.getField("id"))).isEqualTo("/** The id */");
        assertThat(doc(ast.getFunctions().get(0))).contains("Say hello");
        assertThat(doc(ast.getEntry())).isNull();
    }

    private static String doc(ASTNode node) {
        Groovydoc doc = node.getNodeMetaData(GroovydocHolder.DOC_COMMENT);
        return doc != null ? doc.getContent() : null;
    }
}
