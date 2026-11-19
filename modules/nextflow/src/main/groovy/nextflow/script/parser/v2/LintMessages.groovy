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
package nextflow.script.parser.v2

import groovy.transform.CompileStatic
import nextflow.script.control.LintMessage
import org.codehaus.groovy.control.SourceUnit
import org.codehaus.groovy.syntax.SyntaxException

/**
 * Report the compile errors of the runtime like lint errors.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
@CompileStatic
class LintMessages {

    static LintMessage of(SyntaxException error) {
        return new LintMessage(error.getStartLine(), error.getStartColumn(), error.getEndLine(), error.getEndColumn(), error.getOriginalMessage())
    }

    static List<String> lines(SourceUnit source) {
        return source.getSource().getReader().readLines()
    }
}
