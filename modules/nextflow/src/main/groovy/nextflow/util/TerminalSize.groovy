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

import java.util.concurrent.TimeUnit

import groovy.transform.CompileStatic
import groovy.transform.PackageScope

/**
 * Query the size of the controlling terminal with `stty size`.
 *
 * Unlike a terminal library, this never changes the terminal settings.
 * Results are cached briefly because the ANSI log renders several times per second.
 */
@CompileStatic
class TerminalSize {

    static final int DEFAULT_ROWS = 24

    static final int DEFAULT_COLS = 80

    private static final TerminalSize INSTANCE = new TerminalSize()

    private static final long CACHE_MILLIS = 1_000

    private int rows = DEFAULT_ROWS

    private int cols = DEFAULT_COLS

    private long timestamp

    static int getWidth() { INSTANCE.size()[1] }

    static int getHeight() { INSTANCE.size()[0] }

    /**
     * @return the terminal size as `[rows, cols]`, or the defaults when it can't be determined
     */
    @PackageScope
    synchronized int[] size() {
        final now = now()
        if( timestamp == 0 || now - timestamp > CACHE_MILLIS ) {
            final result = parse(query())
            rows = result ? result[0] : DEFAULT_ROWS
            cols = result ? result[1] : DEFAULT_COLS
            timestamp = now
        }
        return [rows, cols] as int[]
    }

    @PackageScope
    long now() { System.currentTimeMillis() }

    @PackageScope
    String query() {
        try {
            final proc = new ProcessBuilder('stty', 'size')
                .redirectInput(new File('/dev/tty'))
                .redirectError(ProcessBuilder.Redirect.DISCARD)
                .start()
            // the output is a few bytes, so it fits in the pipe buffer until the process exits
            if( !proc.waitFor(1, TimeUnit.SECONDS) ) {
                proc.destroyForcibly()
                return null
            }
            return proc.exitValue() == 0 ? proc.inputStream.text : null
        }
        catch( Exception e ) {
            // no controlling terminal or stty not available
            return null
        }
    }

    @PackageScope
    static int[] parse(String text) {
        final tokens = text?.trim()?.tokenize()
        if( tokens?.size() != 2 )
            return null
        try {
            final rows = Integer.parseInt(tokens[0])
            final cols = Integer.parseInt(tokens[1])
            return rows > 0 && cols > 0 ? [rows, cols] as int[] : null
        }
        catch( NumberFormatException e ) {
            return null
        }
    }
}
