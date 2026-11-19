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

import java.util.Arrays;

/**
 * The text of one source file, with a line table built on first use. Offsets
 * are UTF-16 indexes into {@link #text()}, and a {@code '\r'} before a
 * {@code '\n'} is not part of the line. Compared by identity.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class SourceFile {

    private final String path;
    private final String text;
    private volatile int[] lineStarts;

    public SourceFile(String path, String text) {
        this.path = path;
        this.text = text;
    }

    /** The path shown in diagnostics. */
    public String path() {
        return path;
    }

    public String text() {
        return text;
    }

    public String text(Span span) {
        return text.substring(span.start(), span.end());
    }

    public int lineCount() {
        return lineStarts().length;
    }

    /** The 1-based line of an offset in [0, text.length()]. */
    public int line(int offset) {
        var starts = lineStarts();
        var i = Arrays.binarySearch(starts, offset);
        return i >= 0 ? i + 1 : -i - 1;
    }

    /** The 1-based column of an offset, in UTF-16 units. */
    public int column(int offset) {
        return offset - lineStart(line(offset)) + 1;
    }

    /** The offset of the first character of a 1-based line. */
    public int lineStart(int line) {
        return lineStarts()[line - 1];
    }

    /**
     * The offset just past the last character of a 1-based line, before its
     * newline.
     */
    public int lineEnd(int line) {
        var starts = lineStarts();
        var end = line < starts.length ? starts[line] - 1 : text.length();
        if (end > starts[line - 1] && text.charAt(end - 1) == '\r')
            end--;
        return end;
    }

    /** The text of a 1-based line, without its newline. */
    public String lineText(int line) {
        return text.substring(lineStart(line), lineEnd(line));
    }

    private int[] lineStarts() {
        var starts = lineStarts;
        if (starts == null) {
            starts = new int[16];
            var n = 0;
            starts[n++] = 0;
            for (int i = 0; i < text.length(); i++) {
                if (text.charAt(i) == '\n') {
                    if (n == starts.length)
                        starts = Arrays.copyOf(starts, n * 2);
                    starts[n++] = i + 1;
                }
            }
            starts = Arrays.copyOf(starts, n);
            lineStarts = starts;
        }
        return starts;
    }

    @Override
    public String toString() {
        return path;
    }
}
