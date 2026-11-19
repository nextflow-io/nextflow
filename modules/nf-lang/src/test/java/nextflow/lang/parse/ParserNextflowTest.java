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
package nextflow.lang.parse;

import static nextflow.lang.parse.ParserTest.*;
import static org.assertj.core.api.Assertions.assertThat;

import java.util.List;
import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.ScriptFile;
import nextflow.lang.ast.Section;
import nextflow.lang.ast.Stmt;
import nextflow.lang.diag.Diagnostic;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

/**
 * Specifies the script syntax and checks that follow Nextflow's former
 * ANTLR grammar and AST builder: checks on a well-formed tree are not
 * syntax errors, and keep the wording of Nextflow.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class ParserNextflowTest {

    static List<String> messages(ParseResult<?> result) {
        return result.diagnostics().stream().map(Diagnostic::message).toList();
    }

    @Nested
    class Checks {

        @Test
        void mixedStatementsAreKeptAsASnippet() {
            var result = rawScript("println 'a'\nworkflow {\n}\ndef x = 1\n");
            assertThat(result.wellFormed()).isTrue();
            assertThat(messages(result)).containsOnly("Statements cannot be mixed with script declarations -- move statements into a process, workflow, or function");
            assertThat(result.root().decls().get(0)).isInstanceOfSatisfying(Decl.Snippet.class, s -> assertThat(s.body().stmts()).hasSize(2));
        }

        @Test
        void syntaxErrorsMakeTheTreeIllFormed() {
            var result = rawScript("workflow {\n    foo(1 2)\n}\n");
            assertThat(result.wellFormed()).isFalse();
            assertThat(result.isSyntaxError(result.diagnostics().get(0))).isTrue();
        }

        @Test
        void importIsReportedAndSkipped() {
            var result = rawScript("import groovy.json.JsonSlurper\nprintln 'x'\n");
            assertThat(result.wellFormed()).isTrue();
            assertThat(messages(result)).containsExactly("Groovy `import` declarations are not supported -- use fully-qualified name inline instead");
            // an import is not a declaration, so the statement is a code snippet
            assertThat(result.root().decls()).hasSize(2).last().isInstanceOf(Decl.Snippet.class);
        }

        @Test
        void orderOfParamsDeclarations() {
            assertThat(messages(rawScript("params.x = 1\nparams {\n    y: Integer\n}\nworkflow {\n}\n")))
                .containsExactly("Params block cannot be mixed with legacy parameter declarations");
            assertThat(messages(rawScript("params {\n    y: Integer\n}\nparams.x = 1\nworkflow {\n}\n")))
                .containsExactly("Legacy parameter declarations cannot be mixed with the params block");
            assertThat(messages(rawScript(FLAG + "params.x = 1\n")))
                .containsExactly("Legacy parameter is not allowed with `nextflow.enable.types = true` -- use the `params` block instead");
        }

        @Test
        void duplicateBlocks() {
            assertThat(messages(rawScript("workflow {\n}\nworkflow {\n}\noutput {\n}\noutput {\n}\n")))
                .containsExactly("Entry workflow defined more than once", "Output block defined more than once");
        }

        @ParameterizedTest
        @ValueSource(strings = {"_", "class", "for", "switch"})
        void reservedNamesAreChecks(String name) {
            var result = rawScript("workflow {\n    " + name + " = 1\n}\n");
            assertThat(result.wellFormed()).isTrue();
            assertThat(result.diagnostics()).hasSize(1);
        }

        @Test
        void primitiveTypeAsDeclaredNameIsASyntaxError() {
            assertThat(rawScript("workflow {\n    def int = 1\n}\n").wellFormed()).isFalse();
        }

        @Test
        void misplacedWorkflowSectionsAreChecks() {
            var result = rawScript("workflow {\n    take:\n    x\n\n    main:\n    println x\n}\n");
            assertThat(result.wellFormed()).isTrue();
            assertThat(messages(result)).containsExactly("Entry workflow cannot have a take section");
        }

        @Test
        void emptyWorkflowAndProcess() {
            assertThat(rawScript("workflow W {\n}\n").diagnostics()).isEmpty();
            var result = rawScript("process P {\n}\n");
            assertThat(result.wellFormed()).isTrue();
            assertThat(messages(result)).containsExactly("Missing process script body");
            assertThat(find(result.root(), Decl.Process.class).body()).isNull();
        }

        @Test
        void typesAreOptionalWithWarnings() {
            var result = rawScript(FLAG + "process P {\n    input:\n    x\n\n    script:\n    ''\n}\nworkflow W {\n    take:\n    y\n\n    main:\n    P(y)\n}\n");
            assertThat(result.wellFormed()).isTrue();
            assertThat(result.diagnostics()).allMatch(d -> !d.isError());
            assertThat(messages(result)).containsExactly("Process input should have a type annotation", "Typed workflow input should have a type annotation");
        }
    }

    @Nested
    class Processes {

        @Test
        void invalidDirectivesAreChecks() {
            var result = rawScript("process P {\n    container = 'x'\n    cpus 2\n\n    script:\n    ''\n}\n");
            assertThat(result.wellFormed()).isTrue();
            assertThat(messages(result)).containsExactly("Invalid process directive");
            assertThat(find(result.root(), Decl.Process.class).directives()).singleElement()
                .satisfies(d -> assertThat(d.name().text()).isEqualTo("cpus"));
        }

        @Test
        void negativeDirectiveValue() {
            var directive = find(rawScript("process P {\n    cpus -1\n\n    script:\n    ''\n}\n").root(), Decl.Process.class).directives().get(0);
            assertThat(directive.args()).singleElement().isInstanceOfSatisfying(Expr.Unary.class,
                u -> assertThat(u.op()).isEqualTo(Expr.UnaryOp.NEG));
        }

        @Test
        void lastStatementWithoutScriptLabelIsTheScript() {
            var result = rawScript("process P {\n    input:\n    val x\n    val y\n\n    \"echo $x\"\n}\n");
            assertThat(messages(result)).containsExactly("The `script:` or `exec:` label is required when other sections are present");
            var process = find(result.root(), Decl.Process.class);
            assertThat(((Section.LegacyInput) process.input()).inputs()).hasSize(2);
            assertThat(process.body().body().stmts()).singleElement().isInstanceOf(Stmt.ExprStmt.class);
        }

        @Test
        void sectionsOnOneLine() {
            var result = rawScript("process P {\ndebug(true) ; input: val x ; val y ; output: val z ; script: 'echo true'\n}\n");
            assertThat(result.diagnostics()).isEmpty();
            var process = find(result.root(), Decl.Process.class);
            assertThat(((Section.LegacyInput) process.input()).inputs()).hasSize(2);
        }

        @Test
        void legacyQualifiersInATypedProcess() {
            var result = rawScript(FLAG + "process P {\n    input:\n    val x\n\n    output:\n    val y\n\n    script:\n    ''\n}\n");
            // a typed output may be any expression, as in Nextflow
            assertThat(messages(result)).containsExactly("Invalid input declaration in typed process");
        }

        @Test
        void listAfterADirectiveNameIsAnIndexExpression() {
            var result = rawScript("process P {\n    shell ['bash', '-e']\n\n    script:\n    ''\n}\n");
            assertThat(messages(result)).containsExactly("a list cannot be the first argument of a directive without parentheses");
        }
    }

    @Nested
    class Statements {

        @Test
        void commandWithAParenthesizedFirstArgument() {
            var stmt = find(rawScript("workflow {\n    path('*.txt'), emit: txt\n}\n").root(), Stmt.ExprStmt.class);
            assertThat(stmt.expr()).isInstanceOfSatisfying(Expr.Call.class, call -> {
                assertThat(call.name().text()).isEqualTo("path");
                assertThat(call.args()).hasSize(2);
                assertThat(call.args().get(0)).isInstanceOf(Expr.Paren.class);
            });
        }

        @Test
        void parenthesizedNameIsAnAssignmentTarget() {
            assertThat(rawScript("workflow {\n    (x) = [1]\n}\n").diagnostics()).isEmpty();
        }

        @Test
        void closureAndRecordCallAtTheTopLevel() {
            assertThat(rawScript("{ a, b -> a + b }\n").diagnostics()).isEmpty();
            assertThat(rawScript("record(id: 'a') == record(id: 'b')\n").diagnostics()).isEmpty();
        }

        @Test
        void closureArrowIsKept() {
            var root = rawScript("workflow {\n    a = { -> 1 }\n    b = { 1 }\n}\n").root();
            var closures = nodes(root).stream().filter(n -> n instanceof Expr.Closure).map(n -> (Expr.Closure) n).toList();
            assertThat(closures).extracting(Expr.Closure::arrow).containsExactlyInAnyOrder(true, false);
        }

        @Test
        void nestingIsLimited() {
            var depth = 2000;
            var result = rawScript("workflow {\n    x = " + "[".repeat(depth) + "]".repeat(depth) + "\n}\n");
            assertThat(messages(result)).containsExactly("the code is nested too deeply");
            assertThat(rawScript("workflow {\n    x = " + "[".repeat(400) + "]".repeat(400) + "\n}\n").diagnostics()).isEmpty();
            var generics = rawScript("workflow {\n    x = y as " + "List<".repeat(depth) + "T" + ">".repeat(depth) + "\n}\n");
            assertThat(messages(generics)).containsExactly("the code is nested too deeply");
        }
    }

    @Test
    void typedFlagAppliesToTheScript() {
        ScriptFile root = rawScript("process P {\n    script:\n    ''\n}\n" + FLAG).root();
        assertThat(root.typed()).isTrue();
    }
}
