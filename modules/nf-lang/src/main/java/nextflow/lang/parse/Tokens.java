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

import java.util.List;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.source.Comment;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;

/**
 * The tokens of one source file, as parallel arrays, plus the trivia and
 * diagnostics collected while lexing. The last token is always {@link TokenKind#EOF}.
 *
 * Token text is not copied: read it with {@link #text(int)} when needed.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class Tokens {

    private final SourceFile source;
    final TokenKind[] kinds;
    final int[] starts;
    final int[] ends;
    private final int count;
    private final List<Comment> comments;
    private final Span shebang;
    private final List<Diagnostic> diagnostics;

    Tokens(SourceFile source, TokenKind[] kinds, int[] starts, int[] ends, int count,
           List<Comment> comments, Span shebang, List<Diagnostic> diagnostics) {
        this.source = source;
        this.kinds = kinds;
        this.starts = starts;
        this.ends = ends;
        this.count = count;
        this.comments = List.copyOf(comments);
        this.shebang = shebang;
        this.diagnostics = List.copyOf(diagnostics);
    }

    public SourceFile source() {
        return source;
    }

    public int count() {
        return count;
    }

    public TokenKind kind(int i) {
        return kinds[i];
    }

    public int start(int i) {
        return starts[i];
    }

    public int end(int i) {
        return ends[i];
    }

    public Span span(int i) {
        return new Span(starts[i], ends[i]);
    }

    public String text(int i) {
        return source.text().substring(starts[i], ends[i]);
    }

    /** Every comment, in source order. */
    public List<Comment> comments() {
        return comments;
    }

    /** The span of the {@code #!} line, or null. */
    public Span shebang() {
        return shebang;
    }

    public List<Diagnostic> diagnostics() {
        return diagnostics;
    }
}
