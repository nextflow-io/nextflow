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
import nextflow.lang.ast.Node;
import nextflow.lang.diag.Diagnostic;

/**
 * The result of parsing one file: a tree, which is complete even if there are
 * errors (with Error nodes where the source could not be parsed), and the
 * diagnostics of the lexer and parser, in source order.
 *
 * @author Ben Sherman <ben.sherman@seqera.io>
 */
public record ParseResult<T extends Node>(T root, List<Diagnostic> diagnostics) {

    public ParseResult {
        diagnostics = List.copyOf(diagnostics);
    }

    public boolean hasErrors() {
        return diagnostics.stream().anyMatch(Diagnostic::isError);
    }
}
