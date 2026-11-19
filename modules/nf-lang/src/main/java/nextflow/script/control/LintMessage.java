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
package nextflow.script.control;

import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;

/**
 * An error or warning as lint reports it: a range with 1-based lines and
 * columns, and the message with its hint.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public record LintMessage(int startLine, int startColumn, int endLine, int endColumn, String message) {

    /**
     * An error, which spans the range of its diagnostic.
     *
     * @param d
     */
    public static LintMessage error(Diagnostic d) {
        var file = d.source();
        var span = d.span();
        return new LintMessage(file.line(span.start()), file.column(span.start()), file.line(span.end()), file.column(span.end()), message(d));
    }

    /**
     * A warning, which spans a width from its start on the same line: the
     * length of the source text of the diagnostic. A soft type error has a
     * width of at least 1, and of 1 if it spans several lines.
     *
     * @param d
     */
    public static LintMessage warning(Diagnostic d) {
        var file = d.source();
        var span = d.span();
        var text = file.text(span);
        var width = text.length();
        if( isTypeWarning(d.code()) )
            width = text.indexOf('\n') < 0 ? Math.max(width, 1) : 1;
        var line = file.line(span.start());
        var column = file.column(span.start());
        return new LintMessage(line, column, line, column + width, message(d));
    }

    private static boolean isTypeWarning(ErrorCode code) {
        return code == ErrorCode.W0301 || code == ErrorCode.W0302;
    }

    private static String message(Diagnostic d) {
        return d.hint() != null ? d.message() + " -- " + d.hint() : d.message();
    }
}
