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
package nextflow.lang.diag;

import static org.assertj.core.api.Assertions.assertThat;

import java.util.List;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;

/**
 * Specifies the Rust/Elm-style rendering of diagnostics.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class DiagnosticRendererTest {

    static final SourceFile SOURCE = new SourceFile("main.nf", "def f() {\n    g(1, 2\n    h()\n}\n");

    static Diagnostic error(Span span, String label) {
        return Diagnostic.error(ErrorCode.E0100, "expected ')', found identifier 'h'", SOURCE, span, label);
    }

    @Nested
    class Layout {

        @Test
        void showsCodeLocationSourceLineAndLabel() {
            var d = error(new Span(25, 26), "expected ')'");
            assertThat(DiagnosticRenderer.render(d)).isEqualTo("""
                error[E0100]: expected ')', found identifier 'h'
                 --> main.nf:3:5
                  |
                3 |     h()
                  |     ^ expected ')'
                """);
        }

        @Test
        void hintFollowsTheSourceExcerpt() {
            var d = error(new Span(25, 26), null).withHint("close the call");
            assertThat(DiagnosticRenderer.render(d)).endsWith("""
                3 |     h()
                  |     ^
                  |
                  = hint: close the call
                """);
        }

        @Test
        void secondaryLabelsAreUnderlinedWithDashesInLineOrder() {
            var d = error(new Span(25, 26), "expected ')'").withSecondary(new Label(new Span(15, 16), "'(' opened here"));
            assertThat(DiagnosticRenderer.render(d)).isEqualTo("""
                error[E0100]: expected ')', found identifier 'h'
                 --> main.nf:3:5
                  |
                2 |     g(1, 2
                  |      - '(' opened here
                3 |     h()
                  |     ^ expected ')'
                """);
        }

        @Test
        void skippedLinesAreElided() {
            var d = error(new Span(29, 30), "here").withSecondary(new Label(new Span(8, 9), "there"));
            assertThat(DiagnosticRenderer.render(d)).contains("""
                1 | def f() {
                  |         - there
                ...
                4 | }
                  | ^ here
                """);
        }

        @Test
        void gutterFitsTheLargestLineNumber() {
            var source = new SourceFile("a.nf", "\n".repeat(9) + "x\n");
            var d = Diagnostic.error(ErrorCode.E0100, "m", source, new Span(9, 10), null);
            assertThat(DiagnosticRenderer.render(d)).isEqualTo("""
                error[E0100]: m
                  --> a.nf:10:1
                   |
                10 | x
                   | ^
                """);
        }

        @Test
        void diagnosticsAreSeparatedByABlankLine() {
            var a = error(new Span(25, 26), null);
            var rendered = DiagnosticRenderer.render(List.of(a, a));
            assertThat(rendered).isEqualTo(DiagnosticRenderer.render(a) + "\n" + DiagnosticRenderer.render(a));
        }

    }

    @Nested
    class Underline {

        @Test
        void zeroWidthSpanHasOneCaret() {
            var d = error(Span.at(20), null);
            assertThat(DiagnosticRenderer.render(d)).contains("2 |     g(1, 2\n  |           ^\n");
        }

        @Test
        void spanOverSeveralLinesIsUnderlinedToTheEndOfItsFirstLine() {
            var d = error(new Span(14, 25), null);
            assertThat(DiagnosticRenderer.render(d)).contains("2 |     g(1, 2\n  |     ^^^^^^\n");
        }

        @Test
        void tabsAreKeptSoCaretsLineUp() {
            var source = new SourceFile("a.nf", "\tx = )");
            var d = Diagnostic.error(ErrorCode.E0100, "m", source, new Span(5, 6), null);
            assertThat(DiagnosticRenderer.render(d)).contains("1 | \tx = )\n  | \t    ^\n");
        }
    }
}
