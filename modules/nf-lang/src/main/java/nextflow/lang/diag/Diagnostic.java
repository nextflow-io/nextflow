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
import java.util.List;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;

/**
 * A message about a span of source, in the Rust/Elm style: a stable code, a
 * message, labeled spans, and an optional hint.
 *
 * @param label the label under the primary span, or null
 * @param hint a suggestion of how to fix the problem, or null
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public record Diagnostic(
        Severity severity,
        ErrorCode code,
        String message,
        SourceFile source,
        Span span,
        String label,
        List<Label> secondary,
        String hint) {

    public Diagnostic {
        secondary = List.copyOf(secondary);
    }

    public static Diagnostic error(ErrorCode code, String message, SourceFile source, Span span, String label) {
        return new Diagnostic(Severity.ERROR, code, message, source, span, label, List.of(), null);
    }

    /** A diagnostic with the severity of its code. */
    public static Diagnostic of(ErrorCode code, String message, SourceFile source, Span span, String label) {
        return new Diagnostic(code.severity(), code, message, source, span, label, List.of(), null);
    }

    public Diagnostic withHint(String hint) {
        return new Diagnostic(severity, code, message, source, span, label, secondary, hint);
    }

    public Diagnostic withSecondary(Label secondaryLabel) {
        var labels = new ArrayList<>(secondary);
        labels.add(secondaryLabel);
        return new Diagnostic(severity, code, message, source, span, label, labels, hint);
    }

    public boolean isError() {
        return severity == Severity.ERROR;
    }

    /**
     * {@code path:line:column} of the primary span, with 1-based line and
     * column.
     */
    public String location() {
        return source.path() + ":" + source.line(span.start()) + ":" + source.column(span.start());
    }

    @Override
    public String toString() {
        return location() + ": " + severity.label() + "[" + code + "]: " + message;
    }
}
