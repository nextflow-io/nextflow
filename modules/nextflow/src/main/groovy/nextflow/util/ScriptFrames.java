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

package nextflow.util;

import java.util.regex.Pattern;

import org.apache.commons.lang3.exception.ExceptionUtils;

/**
 * Find the frames of Nextflow scripts in the stack trace of an error.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class ScriptFrames {

    /**
     * Matches the stack trace line of a script frame. The groups are the
     * script name and the line number.
     */
    public static final Pattern PATTERN = Pattern.compile("\\((Main|_nf_script_[0-9a-f]{16}):(\\d*)\\)$");

    private ScriptFrames() {}

    /**
     * Get the stack trace lines of an error, including its causes and
     * suppressed exceptions.
     */
    public static String[] stackTraceLines(Throwable e) {
        return ExceptionUtils.getStackTrace(e).split("\n");
    }

    /**
     * Check whether an error was raised by a script, i.e. its stack trace
     * contains a script frame.
     */
    public static boolean isScriptError(Throwable e) {
        for( String line : stackTraceLines(e) ) {
            if( PATTERN.matcher(line).find() )
                return true;
        }
        return false;
    }
}
