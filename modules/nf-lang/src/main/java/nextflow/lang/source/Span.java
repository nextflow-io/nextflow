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

/**
 * A half-open range [start, end) of UTF-16 offsets into the text of a
 * {@link SourceFile}. Spans do not name their file.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public record Span(int start, int end) {

    /** The span of a synthesized node with no source. */
    public static final Span NONE = new Span(-1, -1);

    public Span {
        if (start > end)
            throw new IllegalArgumentException("start > end: " + start + " > " + end);
    }

    public static Span at(int offset) {
        return new Span(offset, offset);
    }

    public boolean isNone() {
        return start < 0;
    }

    public int length() {
        return end - start;
    }

    public boolean contains(Span other) {
        return start <= other.start && other.end <= end;
    }

    /** The span of {@code text}, such as a keyword, at the start of this span, clipped to it. */
    public Span prefix(String text) {
        return new Span(start, Math.min(end, start + text.length()));
    }

    /** The smallest span that covers both spans. */
    public static Span cover(Span a, Span b) {
        return new Span(Math.min(a.start, b.start), Math.max(a.end, b.end));
    }
}
