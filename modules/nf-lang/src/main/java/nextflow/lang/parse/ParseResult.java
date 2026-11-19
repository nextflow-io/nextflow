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
import java.util.Set;
import nextflow.lang.ast.Node;
import nextflow.lang.diag.Diagnostic;

/**
 * The result of parsing one file: a tree, which is complete even if there are
 * errors (with Error nodes where the source could not be parsed), and the
 * diagnostics of the lexer and parser, in source order.
 *
 * @param checks the errors of the checks that Nextflow makes on a
 *     well-formed tree, such as statements mixed with declarations, which
 *     are not syntax errors
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public record ParseResult<T extends Node>(T root, List<Diagnostic> diagnostics, Set<Diagnostic> checks) {

    public ParseResult {
        diagnostics = List.copyOf(diagnostics);
        checks = Set.copyOf(checks);
    }

    public ParseResult(T root, List<Diagnostic> diagnostics) {
        this(root, diagnostics, Set.of());
    }

    /**
     * True if there are no syntax errors: every error is a check on a tree
     * in which nothing was skipped or replaced by an Error node.
     */
    public boolean wellFormed() {
        return diagnostics.stream().noneMatch(d -> d.isError() && !checks.contains(d));
    }

    /** Whether a diagnostic is a syntax error. */
    public boolean isSyntaxError(Diagnostic d) {
        return d.isError() && !checks.contains(d);
    }

    public boolean hasErrors() {
        return diagnostics.stream().anyMatch(Diagnostic::isError);
    }
}
