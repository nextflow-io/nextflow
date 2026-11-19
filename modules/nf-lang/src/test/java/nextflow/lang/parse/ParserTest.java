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

import static org.assertj.core.api.Assertions.assertThat;

import java.util.ArrayList;
import java.util.List;
import java.util.Random;
import nextflow.lang.ast.AstDump;
import nextflow.lang.ast.ConfigFile;
import nextflow.lang.ast.ConfigStmt;
import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.Nodes;
import nextflow.lang.ast.ScriptFile;
import nextflow.lang.ast.Stmt;
import nextflow.lang.ast.TypeRef;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

/**
 * Specifies parser behaviors that the golden corpus does not show: recovery, node ids, spans, and entry points.
 *
 * @author Ben Sherman <ben.sherman@seqera.io>
 */
class ParserTest {

    static final String FLAG = "nextflow.enable.types = true\n";

    /**
     * Parse a script that starts with the feature flag. Spans are offset by
     * {@code FLAG.length()}.
     */
    static ParseResult<ScriptFile> script(String source) {
        return Parser.parseScript(new SourceFile("test.nf", FLAG + source));
    }

    /** Parse a script as written, without adding the feature flag. */
    static ParseResult<ScriptFile> rawScript(String source) {
        return Parser.parseScript(new SourceFile("test.nf", source));
    }

    static ParseResult<ConfigFile> config(String source) {
        return Parser.parseConfig(new SourceFile("test.config", source));
    }

    static List<ErrorCode> errors(ParseResult<?> result) {
        return result.diagnostics().stream().map(Diagnostic::code).toList();
    }

    static List<Node> nodes(Node root) {
        var nodes = new ArrayList<Node>();
        Nodes.walk(root, nodes::add);
        return nodes;
    }

    /** The first node of a type in a pre-order walk. */
    static <T extends Node> T find(Node root, Class<T> type) {
        return nodes(root).stream().filter(type::isInstance).map(type::cast).findFirst().orElseThrow();
    }

    @Nested
    class Recovery {

        @Test
        void eachCategoryHasAnErrorNode() {
            assertThat(nodes(script("x = 1\ndef f() {\n}").root())).hasAtLeastOneElementOfType(Decl.Error.class);
            assertThat(nodes(script("def f() {\n    1 2\n}").root())).hasAtLeastOneElementOfType(Stmt.Error.class);
            assertThat(nodes(script("def f() {\n    x = )\n}").root())).hasAtLeastOneElementOfType(Expr.Error.class);
            assertThat(nodes(script("def f(x: 1) {\n}").root())).hasAtLeastOneElementOfType(TypeRef.Error.class);
            assertThat(nodes(config("def x = 1").root())).hasAtLeastOneElementOfType(ConfigStmt.Error.class);
        }

        @Test
        void missingExpressionIsAZeroWidthErrorNode() {
            var error = find(script("def f() {\n    x = )\n}").root(), Expr.Error.class);
            assertThat(error.span().length()).isZero();
        }

        @Test
        void missingNameIsEmpty() {
            var process = find(script("process {\n    exec:\n    f()\n}").root(), Decl.Process.class);
            assertThat(process.name().isMissing()).isTrue();
            assertThat(process.body().body().stmts()).hasSize(1);
        }

        @Test
        void declarationsAfterAnErrorAreParsed() {
            var result = script("""
                def f() {
                    x = (1 +
                }

                process P {
                    script:
                    'true'
                }
                """);
            assertThat(result.root().decls()).extracting(d -> d.getClass().getSimpleName()).containsExactly("FeatureFlag", "Function", "Process");
            assertThat(errors(result)).containsExactly(ErrorCode.E0100);
        }

        @Test
        void statementsAfterAnErrorAreParsed() {
            var result = script("def f() {\n    a b c\n    g()\n}");
            var body = find(result.root(), Decl.Function.class).body().stmts();
            assertThat(body).extracting(s -> s.getClass().getSimpleName()).containsExactly("ExprStmt", "Error", "ExprStmt");
        }

        @Test
        void atMostOneDiagnosticPerOffset() {
            var result = script("def f() {\n    x = (\n}");
            var offsets = result.diagnostics().stream().map(d -> d.span().start()).toList();
            assertThat(offsets).doesNotHaveDuplicates();
        }

        @Test
        void diagnosticsAreInSourceOrder() {
            var result = script("def f() {\n    x = 'a\n    y = 08\n    z = )\n}");
            var offsets = result.diagnostics().stream().map(d -> d.span().start()).toList();
            assertThat(offsets).isSorted().hasSize(3);
        }

        /** Random token soup must never make the parser throw or loop. */
        @ParameterizedTest(name = "seed {0}")
        @ValueSource(longs = {1, 2, 3, 4, 5, 6, 7, 8})
        void neverThrowsOnRandomTokens(long seed) {
            var words = List.of("def", "f", "(", ")", "{", "}", "[", "]", ":", ",", "=", "+", "?", "->", "\n", "process", "workflow",
                "record", "input", "main", "script", "'s'", "\"${x}\"", "1", ".", "if", "else", "return", "include", "from", "as", ";");
            var random = new Random(seed);
            for (int i = 0; i < 200; i++) {
                var sb = new StringBuilder();
                for (int j = 0; j < 40; j++)
                    sb.append(words.get(random.nextInt(words.size()))).append(' ');
                var source = sb.toString();
                AstDump.dump(script(source).root());
                AstDump.dump(config(source).root());
            }
        }
    }

    @Nested
    class NodeIds {

        @Test
        void areDenseAndTheRootIsLast() {
            var root = script("def f(x: Integer) -> Integer {\n    x + 1\n}").root();
            var ids = nodes(root).stream().map(Node::id).sorted().toList();
            assertThat(ids).hasSize(root.nodeCount());
            assertThat(ids.get(0)).isZero();
            assertThat(ids.get(ids.size() - 1)).isEqualTo(root.nodeCount() - 1);
            assertThat(root.id()).isEqualTo(root.nodeCount() - 1);
        }

        @Test
        void childrenHaveLowerIdsThanParents() {
            var root = script("def f() {\n    a.b(c)\n}").root();
            Nodes.walk(root, parent -> {
                Nodes.forEachChild(parent, child -> assertThat(child.id()).isLessThan(parent.id()));
                return true;
            });
        }
    }

    @Nested
    class Spans {

        @Test
        void binaryCoversItsOperands() {
            var binary = find(script("def f() {\n    a  +  bc\n}").root(), Expr.Binary.class);
            assertThat(binary.span()).isEqualTo(new Span(FLAG.length() + 14, FLAG.length() + 22));
        }

        @Test
        void sectionStartsAtItsLabelAndEndsAtItsLastItem() {
            var source = "workflow W {\n    main:\n    f()\n\n    // c\n}";
            var main = find(script(source).root(), Decl.Workflow.class).main();
            assertThat(main.span()).isEqualTo(new Span(FLAG.length() + 17, FLAG.length() + 30));
        }

        @Test
        void excludeSeparators() {
            var stmt = find(script("def f() {\n    g();\n}").root(), Stmt.ExprStmt.class);
            assertThat(stmt.span()).isEqualTo(new Span(FLAG.length() + 14, FLAG.length() + 17));
        }

        @Test
        void interpolationPartsHaveTheirOwnSpans() {
            var str = find(script("def f() {\n    \"a${b}\"\n}").root(), Expr.InterpStr.class);
            assertThat(str.span()).isEqualTo(new Span(FLAG.length() + 14, FLAG.length() + 21));
            assertThat(str.parts()).extracting(Expr.Part::span).containsExactly(new Span(FLAG.length() + 15, FLAG.length() + 16), new Span(FLAG.length() + 16, FLAG.length() + 20));
        }
    }

    @Nested
    class Directives {

        @ParameterizedTest
        @ValueSource(strings = {"cpus 4", "cpus(4)", "cpus (4)"})
        void commandAndParenthesizedFormsAreTheSame(String directive) {
            var root = script("process P {\n    " + directive + "\n\n    script:\n    'true'\n}").root();
            assertThat(AstDump.dump(find(root, Decl.Process.class).directives().get(0))).isEqualTo("Directive cpus\n  Int 4\n");
        }

        @Test
        void parenthesesFollowedByAnOperatorStartTheFirstArgument() {
            var root = script("process P {\n    cpus (2) * x, y\n\n    script:\n    'true'\n}").root();
            var args = find(root, Decl.Process.class).directives().get(0).args();
            assertThat(args).hasSize(2);
            assertThat(args.get(0)).isInstanceOf(Expr.Binary.class);
        }

        @Test
        void severalParenthesizedArgumentsCannotStartAnExpression() {
            var result = script("process P {\n    foo (a, b) + c\n\n    script:\n    'true'\n}");
            assertThat(errors(result)).containsExactly(ErrorCode.E0100);
        }
    }

    /**
     * The sugar of Nextflow's statements parses to the tree of the canonical
     * form, which the formatter prints.
     */
    @Nested
    class FeatureFlags {

        @ParameterizedTest
        @CsvSource(delimiter = '|', textBlock = """
            def f() {\\n}                                     | false
            nextflow.enable.types = false\\ndef f() {\\n}      | false
            nextflow.enable.types = true\\ndef f() {\\n}       | true
            nextflow.enable.dsl = 2\\ndef f() {\\n}            | false
            """)
        void typesFlagMakesTheScriptTyped(String source, boolean typed) {
            var result = rawScript(source.replace("\\n", "\n"));
            assertThat(result.diagnostics()).isEmpty();
            assertThat(result.root().typed()).isEqualTo(typed);
        }

        @Test
        void modeIsFixedBeforeTheFirstDeclaration() {
            var result = rawScript("def f() {\n}\n" + FLAG);
            assertThat(errors(result)).containsExactly(ErrorCode.E0113);
            assertThat(result.root().typed()).isFalse();
        }

        @Test
        void flagMayFollowTheShebangAndComments() {
            assertThat(rawScript("#!/usr/bin/env nf\n// about\n/* this */\nnextflow.enable.types = true\n").diagnostics()).isEmpty();
        }

        @Test
        void nameIsWrittenWithoutWhitespace() {
            var flag = find(rawScript("nextflow . enable.types = true").root(), Decl.FeatureFlag.class);
            assertThat(flag.name().text()).isEqualTo("nextflow.enable.types");
        }

        @ParameterizedTest
        @ValueSource(strings = {"nextflow.enable.dsl = 2", "nextflow.enable.strict = true", "nextflow.enable.moduleBinaries = false",
            "nextflow.enable.configProcessNamesValidation = false", "nextflow.preview.recursion = true"})
        void flagsOfNextflowAreAccepted(String flag) {
            assertThat(script(flag).diagnostics()).isEmpty();
        }

        @Test
        void flagsMayPrecedeTheTypesFlag() {
            assertThat(rawScript("nextflow.enable.strict = true\n" + FLAG).diagnostics()).isEmpty();
        }

        @ParameterizedTest
        @ValueSource(strings = {"nextflow.enable.types.x = true", "nextflow.enable.nosuch = true", "nextflow.preview.output = true"})
        void unknownFlagsAreErrors(String flag) {
            assertThat(errors(script(flag))).containsExactly(ErrorCode.E0113);
        }

        @ParameterizedTest
        @ValueSource(strings = {"nextflow.enable.dsl = 1", "nextflow.enable.dsl = '2'", "nextflow.enable.strict = 'true'",
            "nextflow.preview.recursion = 1"})
        void valueMustHaveTheFlagsType(String flag) {
            assertThat(errors(script(flag))).containsExactly(ErrorCode.E0113);
        }

        @ParameterizedTest
        @ValueSource(strings = {"nextflow.enable.types = 'true'", "nextflow.enable.types = x"})
        void otherValuesAreUnsupported(String flag) {
            assertThat(errors(rawScript(flag))).containsExactly(ErrorCode.E0113);
        }

        @ParameterizedTest
        @ValueSource(strings = {FLAG, "nextflow.enable.strict = true\nnextflow.enable.strict = false"})
        void flagCannotBeRepeated(String flags) {
            assertThat(errors(script(flags))).containsExactly(ErrorCode.E0113);
        }
    }

    @Nested
    class EntryPoints {

        @Test
        void typedScriptAllowsOnlyDeclarations() {
            assertThat(errors(script("x = 1"))).containsExactly(ErrorCode.E0100);
        }

        @Test
        void configAllowsOnlySettings() {
            assertThat(errors(config("def f() {\n}"))).containsExactly(ErrorCode.E0100);
        }

        @Test
        void someKeywordsAreConfigNames() {
            var result = config("process {\n    cpus = 1\n}\nprocess.memory = 2\nparams.in.from.include.enum = 3");
            assertThat(result.diagnostics()).isEmpty();
            assertThat(result.root().stmts()).hasSize(3);
        }

        @ParameterizedTest
        @ValueSource(strings = {"if.x = 1", "params.true = 1", "a.def.b = 1", "return { x = 1 }"})
        void otherKeywordsAreNotConfigNames(String source) {
            assertThat(errors(config(source))).first().isIn(ErrorCode.E0100, ErrorCode.E0100);
        }

        @Test
        void emptySourceIsAValidConfigAndUntypedScript() {
            assertThat(config("").diagnostics()).isEmpty();
            assertThat(rawScript("").diagnostics()).isEmpty();
            assertThat(rawScript("").root().typed()).isFalse();
        }

        @Test
        void scriptWithOnlyTheFeatureFlagIsValid() {
            var result = script("\n\n");
            assertThat(result.diagnostics()).isEmpty();
            assertThat(result.root().decls()).extracting(d -> d.getClass().getSimpleName()).containsExactly("FeatureFlag");
        }

        @Test
        void configHasNoFeatureFlag() {
            assertThat(config("process.cpus = 1").diagnostics()).isEmpty();
        }

        @Test
        void commentsAreKeptOnTheRoot() {
            var root = script("// a\ndef f() {\n    /* b */\n}").root();
            assertThat(root.comments()).extracting(c -> root.source().text(c.span())).containsExactly("// a", "/* b */");
        }
    }
}
