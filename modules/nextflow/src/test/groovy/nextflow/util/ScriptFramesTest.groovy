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

package nextflow.util

import spock.lang.Specification

/**
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class ScriptFramesTest extends Specification {

    private static Exception error(String file) {
        final result = new Exception('error')
        result.setStackTrace([ new StackTraceElement('Foo', 'run', file, 10) ] as StackTraceElement[])
        return result
    }

    def 'should check whether an error was raised by a script' () {
        expect:
        !ScriptFrames.isScriptError(error('Foo.groovy'))
        ScriptFrames.isScriptError(error('_nf_script_f1bbc0eff1bbc0ef'))
        ScriptFrames.isScriptError(error('Main'))
        and:
        ScriptFrames.isScriptError(new Exception('wrapper', error('Main')))
        and:
        def e = error('Foo.groovy')
        e.addSuppressed(error('_nf_script_f1bbc0eff1bbc0ef'))
        ScriptFrames.isScriptError(e)
    }
}
