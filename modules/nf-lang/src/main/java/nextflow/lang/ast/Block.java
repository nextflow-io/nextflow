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
import nextflow.lang.source.Span;

/**
 * A sequence of statements: a braced block, or the body of a section. For a
 * braced block the span includes the braces.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public record Block(int id, Span span, List<Stmt> stmts) implements Node, Stmt.ElseBranch {
    public Block { stmts = List.copyOf(stmts); }
}
