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
package nextflow.lang.analysis;

import java.util.List;

import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.ScriptFile;
import nextflow.lang.parse.Lexer;
import nextflow.lang.parse.Parser;
import nextflow.lang.source.SourceFile;
import nextflow.test.TestUtils;
import org.codehaus.groovy.syntax.SyntaxException;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

import static nextflow.test.TestUtils.assertErrors;
import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.tuple;

/**
 * Specifies the parsing and analysis of agent definitions.
 */
class AgentSyntaxTest {

    private static List<SyntaxException> check(String contents) {
        return TestUtils.check(contents);
    }

    private static ScriptFile parse(String contents) {
        assertThat(check(contents)).isEmpty();
        var source = new SourceFile("main.nf", contents);
        return Parser.parseScript(Lexer.lex(source, true)).root();
    }

    @Test
    void parseMinimalAgentDefinition() {
        var script = parse("""
            nextflow.enable.types = true

            record Question {
                text: String
            }

            record Answer {
                plan: String
            }

            agent eval_agent {
                model 'openai/gpt-5-mini'
                instruction 'You are helpful.'
                tools()
                maxIterations 20

                input:
                question: Question

                output:
                plan: Answer

                prompt:
                \"""
                Question: ${question.text}
                \"""
            }
            """);

        var agents = script.decls().stream().filter(d -> d instanceof Decl.Agent).map(d -> (Decl.Agent) d).toList();
        assertThat(agents).hasSize(1);
        var node = agents.get(0);
        assertThat(node.name().text()).isEqualTo("eval_agent");
        assertThat(node.input().inputs()).hasSize(1);
        assertThat(((Param) node.input().inputs().get(0)).name().text()).isEqualTo("question");
    }

    @Test
    void reportAgentWithoutPromptSection() {
        var errors = check("""
            nextflow.enable.types = true

            record Question {
                text: String
            }

            agent broken {
                model 'openai/gpt-5-mini'
                instruction 'x'
                tools()

                input:
                q: Question
            }
            """);

        assertErrors(errors, tuple(7, 7, "agent is missing a 'prompt:' section -- an agent body has directives, then 'input:', 'output:', and 'prompt:' sections"));
    }

    @Test
    void resolveAgentReferenceFromWorkflow() {
        var errors = check("""
            nextflow.enable.types = true

            record Question {
                text: String
            }

            record Answer {
                text: String
            }

            agent eval_agent {
                model 'openai/gpt-5-mini'
                instruction 'x'
                tools()

                input:
                q: Question

                output:
                r: Answer

                prompt:
                \"""
                ${q.text}
                \"""
            }

            workflow {
                answer = eval_agent(record(text: 'hi'))
                answer.view()
            }
            """);

        assertThat(errors).isEmpty();
    }

    @Test
    void reportAgentUsedAsVariable() {
        var errors = check("""
            nextflow.enable.types = true

            agent eval_agent {
                model 'openai/gpt-5-mini'
                instruction 'x'

                input:
                q: String

                output:
                stdout()

                prompt:
                \"""
                ${q}
                \"""
            }

            workflow {
                channel.of('hi') | eval_agent
            }
            """);

        assertErrors(errors, tuple(20, 24, "Agent `eval_agent` cannot be used as a variable"));
    }

    @Test
    void resolveDirectivesAndPromptVariablesInAgentBody() {
        var errors = check("""
            nextflow.enable.types = true

            record Question {
                text: String
            }

            record Answer {
                plan: String
            }

            agent eval_agent {
                model 'openai/gpt-5-mini'
                instruction 'You are helpful.'
                tools()
                maxIterations 20

                input:
                question: Question

                output:
                plan: Answer

                prompt:
                \"""
                Question: ${question.text}
                \"""
            }
            """);

        assertThat(errors).isEmpty();
    }

    @Test
    void resolveRepeatableLabelDirectiveInAgentBody() {
        var errors = check("""
            nextflow.enable.types = true

            agent eval_agent {
                label 'reasoning'
                label 'fast'
                model 'openai/gpt-5-mini'

                input:
                question: String

                output:
                stdout()

                prompt:
                \"""
                Question: ${question}
                \"""
            }
            """);

        assertThat(errors).isEmpty();
    }

    @Test
    void acceptRecordTypedAgentIO() {
        var errors = check("""
            nextflow.enable.types = true

            record Question {
                text: String
            }

            record Answer {
                answer: String
            }

            agent eval_agent {
                model 'openai/gpt-5-mini'
                instruction 'You are helpful.'
                tools()

                input:
                q: Question

                output:
                a: Answer

                prompt:
                \"""
                ${q.text}
                \"""
            }
            """);

        assertThat(errors).isEmpty();
    }

    @Test
    void acceptValAgentIO() {
        var errors = check("""
            nextflow.enable.types = true

            agent eval_agent {
                model 'openai/gpt-5-mini'
                instruction 'You are helpful.'
                tools()

                input:
                question: String

                output:
                stdout()

                prompt:
                \"""
                ${question}
                \"""
            }
            """);

        assertThat(errors).isEmpty();
    }

    @Test
    void acceptDestructuredAgentInputs() {
        var errors = check("""
            nextflow.enable.types = true

            agent qa {
                input:
                record(id: String, reads: Path)
                tuple(a: Integer, b: Path)

                output:
                record(id: id, a: a, summary: stdout())

                prompt:
                "Summarize ${id} ${reads} ${a} ${b}"
            }
            """);

        assertThat(errors).isEmpty();
    }

    @Test
    void acceptComposedAgentOutput() {
        var errors = check("""
            nextflow.enable.types = true

            agent qa {
                input:
                q: String

                output:
                file('report.md')

                prompt:
                "go"
            }
            """);

        assertThat(errors).isEmpty();
    }

    @Test
    void rejectMultipleAgentOutputs() {
        var errors = check("""
            nextflow.enable.types = true

            agent qa {
                input:
                q: String

                output:
                count: Integer
                report: Path = file('report.md')

                prompt:
                "go"
            }
            """);

        assertErrors(errors, tuple(7, 5, "Agent should have only one output -- combine outputs into a record"));
    }

    @Test
    void allowNamedOutputWhenItIsTheOnlyAgentOutput() {
        var errors = check("""
            nextflow.enable.types = true

            agent qa {
                input:
                q: String

                output:
                summary: String = stdout()

                prompt:
                "go"
            }
            """);

        assertThat(errors).isEmpty();
    }

    private static List<SyntaxException> agentOutputErrors(String declaration) {
        return check("""
            nextflow.enable.types = true

            record Answer {
                text: String
            }

            record BadAnswer {
                text: String
                meta: Map
            }

            agent qa {
                input:
                q: String

                output:
                %s

                prompt:
                "go"
            }
            """.formatted(declaration));
    }

    @ParameterizedTest
    @ValueSource(strings = {
        "a: Answer",
        "n: Integer",
        "x: Float",
        "ok: Boolean",
        "f: Path",
        "s: String",
        "items: List<String>",
        "answers: List<Answer>",
        "nested: List<List<Path>>",
    })
    void acceptSupportedModelAnsweredOutputTypes(String declaration) {
        assertThat(agentOutputErrors(declaration)).isEmpty();
    }

    @ParameterizedTest
    @CsvSource(delimiter = '|', textBlock = """
        items: List         | Agent output `items` has unsupported type List -- supported types are Boolean, Float, Integer, List<E>, Path, String, or a record type
        items: List<Map>    | Agent output `items` has unsupported type List<Map> -- supported types are Boolean, Float, Integer, List<E>, Path, String, or a record type
        d: Double           | Agent output `d` has unsupported type Double -- supported types are Boolean, Float, Integer, List<E>, Path, String, or a record type
        m: Map              | Agent output `m` has unsupported type Map -- supported types are Boolean, Float, Integer, List<E>, Path, String, or a record type
        b: BadAnswer        | Agent output `b` has unsupported field `meta` with type Map -- supported types are Boolean, Float, Integer, List<E>, Path, String, or a record type
        bs: List<BadAnswer> | Agent output `bs` has unsupported field `meta` with type Map -- supported types are Boolean, Float, Integer, List<E>, Path, String, or a record type
        q                   | Agent output `q` should declare a type -- typed outputs are answered by the model
        """)
    void rejectUnsupportedModelAnsweredOutputTypes(String declaration, String expected) {
        assertErrors(agentOutputErrors(declaration), tuple(17, 5, expected));
    }

    @Test
    void resolveFileFilesAndStdoutInAgentOutput() {
        var errors = check("""
            nextflow.enable.types = true

            agent qa {
                input:
                q: String

                output:
                record(
                    summary: stdout(),
                    report: file('report.md'),
                    notes: files('*.txt')
                )

                prompt:
                "go"
            }
            """);

        assertThat(errors).isEmpty();
    }

    @Test
    void doNotResolveProcessOnlyEvalInAgentOutput() {
        var errors = check("""
            nextflow.enable.types = true

            agent qa {
                input:
                q: String

                output:
                eval('date')

                prompt:
                "go"
            }
            """);

        assertErrors(errors, tuple(8, 5, "`eval` is not defined"));
    }

}
