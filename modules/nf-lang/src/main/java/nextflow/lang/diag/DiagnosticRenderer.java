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

import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;

/**
 * Renders diagnostics in the Rust/Elm style: the source lines with the
 * primary span underlined with {@code ^} and secondary spans with {@code -},
 * then the hint.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class DiagnosticRenderer {

    private DiagnosticRenderer() {}

    /** Render diagnostics, separated by blank lines. */
    public static String render(List<Diagnostic> diagnostics) {
        var sb = new StringBuilder();
        for (var d : diagnostics) {
            if (!sb.isEmpty())
                sb.append('\n');
            render(d, sb);
        }
        return sb.toString();
    }

    public static String render(Diagnostic d) {
        var sb = new StringBuilder();
        render(d, sb);
        return sb.toString();
    }

    private record Mark(int line, int column, Span span, char underline, String message) {}

    private static void render(Diagnostic d, StringBuilder sb) {
        var source = d.source();
        var marks = new ArrayList<Mark>();
        marks.add(mark(source, d.span(), '^', d.label()));
        for (var label : d.secondary())
            marks.add(mark(source, label.span(), '-', label.message()));
        marks.sort(Comparator.comparingInt(Mark::line).thenComparingInt(Mark::column));

        var width = String.valueOf(marks.get(marks.size() - 1).line()).length();
        var pad = " ".repeat(width);

        sb.append(d.severity().label()).append('[').append(d.code()).append("]: ").append(d.message()).append('\n');
        sb.append(pad).append("--> ").append(d.location()).append('\n');
        source(d, marks, pad, sb);
        if (d.hint() != null) {
            sb.append(pad).append(" |\n");
            sb.append(pad).append(" = hint: ").append(d.hint()).append('\n');
        }
    }

    /** The source lines of the marks, with their underlines. */
    private static void source(Diagnostic d, List<Mark> marks, String pad, StringBuilder sb) {
        var source = d.source();
        var width = pad.length();
        sb.append(pad).append(" |\n");
        var prevLine = -1;
        for (var mark : marks) {
            if (mark.line() != prevLine) {
                if (prevLine != -1 && mark.line() > prevLine + 1)
                    sb.append("...\n");
                var number = String.valueOf(mark.line());
                line(sb, " ".repeat(width - number.length()) + number + " | " + source.lineText(mark.line()));
                prevLine = mark.line();
            }
            line(sb, pad + " | " + underline(source, mark));
        }
    }

    private static Mark mark(SourceFile source, Span span, char underline, String message) {
        var line = source.line(span.start());
        return new Mark(line, source.column(span.start()), span, underline, message);
    }

    private static String underline(SourceFile source, Mark mark) {
        var text = source.text();
        var lineStart = source.lineStart(mark.line());
        var lineEnd = source.lineEnd(mark.line());
        var start = mark.span().start();
        var end = Math.min(mark.span().end(), lineEnd);
        var sb = new StringBuilder();
        for (int i = lineStart; i < start; i++)
            sb.append(text.charAt(i) == '\t' ? '\t' : ' ');
        sb.append(String.valueOf(mark.underline()).repeat(Math.max(1, end - start)));
        if (mark.message() != null)
            sb.append(' ').append(mark.message());
        return sb.toString();
    }

    private static void line(StringBuilder sb, String line) {
        sb.append(line.stripTrailing()).append('\n');
    }
}
