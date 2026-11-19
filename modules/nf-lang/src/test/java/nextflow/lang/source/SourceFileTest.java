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
package nextflow.lang.source;

import static org.assertj.core.api.Assertions.assertThat;

import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

/**
 * Specifies how source offsets map to lines and columns.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class SourceFileTest {

    @Nested
    class LinesAndColumns {

        @ParameterizedTest(name = "offset {0} -> {1}:{2}")
        @CsvSource(textBlock = """
            0,  1, 1
            2,  1, 3
            3,  1, 4
            4,  2, 1
            5,  2, 2
            6,  3, 1
            7,  4, 1
            """)
        void areOneBasedAndLineStartsAfterNewline(int offset, int line, int column) {
            var source = new SourceFile("a.nf", "abc\nd\n\n");
            assertThat(source.line(offset)).isEqualTo(line);
            assertThat(source.column(offset)).isEqualTo(column);
        }

        @Test
        void columnsCountUtf16CodeUnits() {
            // the emoji is a surrogate pair: two UTF-16 code units
            var source = new SourceFile("a.nf", "x = '😀' + y");
            var y = source.text().indexOf('y');
            assertThat(y).isEqualTo(11);
            assertThat(source.column(y)).isEqualTo(12);
        }

        @Test
        void endOfFileIsOnTheLastLine() {
            var source = new SourceFile("a.nf", "a\nb");
            assertThat(source.line(3)).isEqualTo(2);
            assertThat(source.column(3)).isEqualTo(2);
        }

        @Test
        void emptyFileHasOneLine() {
            var source = new SourceFile("a.nf", "");
            assertThat(source.lineCount()).isEqualTo(1);
            assertThat(source.line(0)).isEqualTo(1);
            assertThat(source.lineText(1)).isEmpty();
        }
    }

    @Nested
    class LineText {

        @Test
        void excludesTheNewline() {
            var source = new SourceFile("a.nf", "one\ntwo\n");
            assertThat(source.lineText(1)).isEqualTo("one");
            assertThat(source.lineText(2)).isEqualTo("two");
            assertThat(source.lineText(3)).isEmpty();
            assertThat(source.lineCount()).isEqualTo(3);
        }

        @Test
        void excludesCarriageReturnBeforeNewline() {
            var source = new SourceFile("a.nf", "one\r\ntwo");
            assertThat(source.lineText(1)).isEqualTo("one");
            assertThat(source.lineEnd(1)).isEqualTo(3);
            assertThat(source.lineStart(2)).isEqualTo(5);
        }
    }

    @Nested
    class Spans {

        @Test
        void textOfSpanIsTheSubstring() {
            var source = new SourceFile("a.nf", "def x = 1");
            assertThat(source.text(new Span(4, 5))).isEqualTo("x");
        }

        @Test
        void coverIsTheSmallestEnclosingSpan() {
            assertThat(Span.cover(new Span(4, 6), new Span(1, 2))).isEqualTo(new Span(1, 6));
            assertThat(new Span(1, 6).contains(new Span(2, 6))).isTrue();
            assertThat(new Span(1, 6).contains(new Span(0, 2))).isFalse();
        }
    }
}
