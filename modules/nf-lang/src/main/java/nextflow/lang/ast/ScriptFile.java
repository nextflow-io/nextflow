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
package nextflow.lang.ast;

import java.util.List;
import nextflow.lang.source.Comment;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;

/**
 * The root of a script.
 *
 * @param shebang the span of the {@code #!} line, or null
 * @param comments every comment in the file, in source order
 * @param nodeCount the number of node ids in this tree, for sizing side tables
 * @param typed whether the leading feature flags enable static typing
 *     ({@code nextflow.enable.types = true}); otherwise the script is an
 *     untyped (legacy DSL2) script
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public record ScriptFile(int id, Span span, SourceFile source, Span shebang, List<Decl> decls,
                         List<Comment> comments, int nodeCount, boolean typed) implements Node {
    public ScriptFile {
        decls = List.copyOf(decls);
        comments = List.copyOf(comments);
    }
}
