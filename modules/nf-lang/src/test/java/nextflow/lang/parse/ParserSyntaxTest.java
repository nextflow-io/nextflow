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
import nextflow.lang.ast.AstDump;
import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Section;
import nextflow.lang.ast.Stmt;
import nextflow.lang.diag.ErrorCode;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

/**
 * Specifies statement sugar, separators, labels, and untyped scripts, beyond what the golden corpus shows.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class ParserSyntaxTest {

    @Nested
    class StatementSugar {

        static String body(String stmts) {
            var function = find(script("def f() {\n" + stmts + "\n}").root(), Decl.Function.class);
            return AstDump.dump(function.body());
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', quoteCharacter = '`', textBlock = """
            println 'x'                       | println('x')
            log.info 'a', b                   | log.info('a', b)
            log?.info "${x}"                  | log?.info("${x}")
            f x, key: 1                       | f(x, key: 1)
            f !x                              | f(!x)
            f ~x                              | f(~x)
            f new Exception()                 | f(new Exception())
            f true, null, 1, 1.5              | f(true, null, 1, 1.5)
            f from: 1                         | f(from: 1)
            f process, from                   | f(process, from)
            """)
        void callWithoutParenthesesIsACall(String command, String call) {
            assertThat(body(command)).isEqualTo(body(call));
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', quoteCharacter = '`', textBlock = """
            f -1                              | f - 1
            f [1]                             | f[1]
            f (1)                             | f(1)
            f.g -1                            | f.g - 1
            f +1                              | f + 1
            xs *.name                         | xs*.name
            """)
        void tokenThatContinuesAnExpressionIsNotAnArgument(String source, String parsed) {
            assertThat(body(source)).isEqualTo(body(parsed));
        }

        @ParameterizedTest
        @ValueSource(strings = {"f !in xs", "f instanceof T", "f !instanceof T"})
        void negatedInAndInstanceofAreNotArguments(String source) {
            assertThat(body(source)).doesNotContain("Call");
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', quoteCharacter = '`', textBlock = """
            x = 1 + \\\\n2                      | x = 1 + 2
            x.'a'                                | x.a
            x."a".'b'(1)                         | x.a.b(1)
            """)
        void lexicalSugarHasTheSameTree(String sugar, String canonical) {
            assertThat(body(sugar.replace("\\n", "\n"))).isEqualTo(body(canonical));
        }

        @ParameterizedTest
        @ValueSource(strings = {"x = f 'a'", "def x = f 'a'", "return f 'a'", "f() 'a'"})
        void callWithoutParenthesesIsOnlyAStatement(String source) {
            assertThat(errors(script("def f() {\n" + source + "\n}"))).containsExactly(ErrorCode.E0100);
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', quoteCharacter = '`', textBlock = """
            if (a) g()                            | if (a) { g() }
            if (a)\\n g()                          | if (a) { g() }
            if (a) g()\\nelse h()                  | if (a) { g() }\\nelse { h() }
            if (a) g() else if (b) h()            | if (a) { g() } else if (b) { h() }
            try g()                               | try { g() }
            try g()\\ncatch (IOException e) h()    | try { g() }\\ncatch (e: IOException) { h() }
            """)
        void bodyWithoutBracesIsABlock(String sugar, String canonical) {
            assertThat(body(sugar.replace("\\n", "\n"))).isEqualTo(body(canonical.replace("\\n", "\n")));
        }

        @ParameterizedTest
        @ValueSource(strings = {"if (a)\n}", "if (a) g(); else h()", "if (a)", "try\n}"})
        void missingBodyIsAnError(String source) {
            assertThat(errors(script("def f() {\n" + source + "\n}"))).isNotEmpty();
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', quoteCharacter = '`', textBlock = """
            xs.each {\\n a, b ->\\n a }            | xs.each { a, b -> a }
            xs.each { a,\\n b\\n -> a }            | xs.each { a, b -> a }
            xs.each {\\n ->\\n 1 }                 | xs.each { -> 1 }
            xs.each { def a, def b -> a }        | xs.each { a, b -> a }
            """)
        void closureParamsOnSeveralLinesOrWithDefHaveTheSameTree(String sugar, String canonical) {
            assertThat(body(sugar.replace("\\n", "\n"))).isEqualTo(body(canonical));
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', quoteCharacter = '`', textBlock = """
            xs.each { a, b = [] -> a }                | b
            xs.each {\\n a, b = [1, 2] -> a }         | b
            xs.each { a, String b = f(1, 2) -> a }    | b
            """)
        void closureParamAfterTheFirstMayHaveADefault(String source, String name) {
            var result = script("def f() {\n" + source.replace("\\n", "\n") + "\n}");
            assertThat(result.diagnostics()).isEmpty();
            var params = find(result.root(), Expr.Closure.class).params();
            assertThat(params.get(params.size() - 1).name().text()).isEqualTo(name);
            assertThat(params.get(params.size() - 1).value()).isNotNull();
        }

        @Test
        void closureLiteralCanBeCalledInAnyScript() {
            assertThat(errors(rawScript("x = { a -> a }(1)\n"))).isEmpty();
            assertThat(errors(script("def f() {\nx = { a -> a }(1)\n}"))).isEmpty();
        }

        @ParameterizedTest
        @ValueSource(strings = {"xs.each { a.b }", "xs.each { a < b }", "xs.each { f a }", "xs.each {\n a\n}", "xs.each { a: b }", "xs.each { a = 1 }"})
        void closureBodyThatLooksLikeParamsIsABody(String source) {
            var closure = find(script("def f() {\n" + source + "\n}").root(), Expr.Closure.class);
            assertThat(closure.params()).isEmpty();
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', textBlock = """
            xs.each { String s -> s }                 | true
            xs.each { def String s -> s }             | true
            xs.each { a.b.C s -> s }                  | true
            xs.each { List<String> s -> s }           | true
            xs.each { s: String -> s }                | false
            """)
        void groovyStyleTypeOfAClosureParamIsALegacyType(String source, boolean legacy) {
            var result = script("def f() {\n" + source + "\n}");
            assertThat(result.diagnostics()).isEmpty();
            assertThat(find(result.root(), Expr.Closure.class).params().get(0).legacyType()).isEqualTo(legacy);
        }

        @Test
        void multipleAssignmentAssignsNames() {
            var assign = find(script("def f() {\n(a, b) = t\n}").root(), Stmt.MultiAssign.class);
            assertThat(assign.targets()).extracting(Expr.Ident::name).containsExactly("a", "b");
        }

        @Test
        void parenthesizedNameIsAnAssignmentTarget() {
            // as in Nextflow, `(a) = b` assigns a one-element tuple
            assertThat(errors(script("def f() {\n(a) = b\n}"))).isEmpty();
        }

        @Test
        void nestedParenthesesAreNotAnAssignmentTarget() {
            assertThat(errors(script("def f() {\n((a)) = b\n}"))).containsExactly(ErrorCode.E0106);
        }

        @Test
        void outputAndTopicAfterTheScriptHaveTheSameTreeAsBefore() {
            var mahesh = "process P {\ninput:\nx: String\n\nscript:\n'a'\n\nstub:\n'b'\n\noutput:\nx\n\ntopic:\nx >> 't'\n}";
            var canonical = "process P {\ninput:\nx: String\n\noutput:\nx\n\ntopic:\nx >> 't'\n\nscript:\n'a'\n\nstub:\n'b'\n}";
            assertThat(script(mahesh).diagnostics()).isEmpty();
            assertThat(AstDump.dump(script(mahesh).root())).isEqualTo(AstDump.dump(script(canonical).root()));
        }

        @Test
        void processBodyWithoutLabelsIsTheScript() {
            assertThat(AstDump.dump(script("process P {\n'a'\n}").root()))
                .isEqualTo(AstDump.dump(script("process P {\nscript:\n'a'\n}").root()));
        }
    }

    @Nested
    class Separators {

        @Test
        void newlinesAndSemicolonsSeparateStatements() {
            var body = find(script("def f() {\n    a(); b()\n\n    c();;\n}").root(), Decl.Function.class).body();
            assertThat(body.stmts()).hasSize(3);
        }

        @Test
        void semicolonCannotStartABlock() {
            assertThat(errors(script("def f() {\n    ; a()\n}"))).containsExactly(ErrorCode.E0100);
        }
    }

    @Nested
    class Labels {

        @Test
        void labelIsAWordAndColonAtTheEndOfALine() {
            var root = script("process P {\n    input:\n    script: Path\n    output: Path\n\n    script:\n    'true'\n}").root();
            var process = find(root, Decl.Process.class);
            assertThat(((Section.Input) process.input()).inputs()).hasSize(2);
            assertThat(process.output()).isNull();
        }

        @Test
        void commentAfterALabelIsAllowed() {
            assertThat(script("workflow W {\n    main: // entry\n    f()\n}").diagnostics()).isEmpty();
        }
    }

    @Nested
    class UntypedScripts {

        @ParameterizedTest
        @CsvSource(delimiter = '|', textBlock = """
            params.x = 1         | true
            params.x.y = 1       | true
            params.x += 1        | false
            params?.x = 1        | false
            params.x.view()      | false
            x.params = 1         | false
            """)
        void onlyAnAssignmentToAParamsPropertyIsALegacyParam(String source, boolean legacy) {
            var root = rawScript(source + "\nworkflow {\n    println(1)\n}\n").root();
            // a statement mixed with declarations is reported and kept as a snippet
            assertThat(root.decls().get(0)).isInstanceOf(legacy ? Decl.LegacyParam.class : Decl.Snippet.class);
        }

        @Test
        void statementsWithoutDeclarationsAreOneSnippet() {
            var result = rawScript("x = 1\nprintln(x)\nif (x) {\n    x = 2\n}\n");
            assertThat(result.diagnostics()).isEmpty();
            assertThat(result.root().decls()).singleElement()
                .isInstanceOfSatisfying(Decl.Snippet.class, s -> assertThat(s.body().stmts()).hasSize(3));
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', textBlock = """
            String x                  | true
            int n = 1                 | true
            List<String> xs = []      | true
            String[] a                | true
            Map.Entry e = null        | true
            def String x = 'a'        | true
            def java.util.Date d      | true
            FOO ch                    | true
            println x                 | false
            foo < bar                 | false
            Foo < bar                 | false
            Foo[0] = 1                | false
            Foo.bar x                 | false
            Channel.of(1).view()      | false
            def x = 1                 | false
            """)
        void groovyStyleDeclarationStartsWithATypeName(String stmt, boolean legacy) {
            var result = rawScript("def f(foo, bar, x) {\n    " + stmt + "\n}\n");
            var first = ((Decl.Function) result.root().decls().get(0)).body().stmts().get(0);
            var isLegacy = first instanceof Stmt.VarDecl d && d.names().get(0).legacyType();
            assertThat(isLegacy).isEqualTo(legacy);
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', textBlock = """
            String f() { }               | true
            def String f() { }           | true
            java.util.Date f() { }       | true
            List<String>[] f(x) { }      | true
            def f() { }                  | false
            """)
        void groovyStyleFunctionHasItsReturnTypeBeforeTheName(String source, boolean legacy) {
            var result = rawScript(source + "\n");
            assertThat(result.diagnostics()).isEmpty();
            assertThat(result.root().decls()).singleElement()
                .isInstanceOfSatisfying(Decl.Function.class, f -> assertThat(f.legacyReturnType()).isEqualTo(legacy));
        }

        @Test
        void groovyStyleDeclarationAtTheTopLevelIsAStatement() {
            var result = rawScript("String x = 'a'\ndef String y = x\nprintln(y)\n");
            assertThat(result.diagnostics()).isEmpty();
            assertThat(result.root().decls()).singleElement().isInstanceOf(Decl.Snippet.class);
        }

        @Test
        void groovyStyleTypeIsAcceptedInConfigClosures() {
            var result = config("process.ext.args = { String s = 'x'; s }\n");
            assertThat(result.diagnostics()).isEmpty();
        }
    }
}
