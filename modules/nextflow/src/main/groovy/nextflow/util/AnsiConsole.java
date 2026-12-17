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

import java.io.ByteArrayOutputStream;
import java.io.Console;
import java.io.FilterOutputStream;
import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.charset.Charset;
import java.util.concurrent.TimeUnit;

/**
 * Console streams that strip ANSI escape sequences when standard output is not a terminal.
 */
public class AnsiConsole {

    private static final boolean STRIP = !isStdoutTerminal();

    public static final PrintStream out = wrap(System.out);

    public static final PrintStream err = wrap(System.err);

    public static PrintStream out() { return out; }

    public static PrintStream err() { return err; }

    /**
     * Route {@link System#out} and {@link System#err} through the console streams.
     */
    public static synchronized void systemInstall() {
        System.setOut(out);
        System.setErr(err);
    }

    /**
     * Re-encode with the default charset (UTF-8 by default), since on JDK 19+ the
     * system streams use the locale encoding, e.g. ASCII when `LANG=C`.
     */
    static PrintStream wrap(PrintStream stream, boolean strip) {
        final OutputStream target = strip ? new StripOutputStream(stream) : stream;
        return new PrintStream(target, true, Charset.defaultCharset());
    }

    private static PrintStream wrap(PrintStream stream) {
        return wrap(stream, STRIP);
    }

    private static boolean isStdoutTerminal() {
        // the child process inherits stdout, so this is equivalent to isatty(1)
        try {
            final Process proc = new ProcessBuilder("sh", "-c", "[ -t 1 ]")
                .redirectOutput(ProcessBuilder.Redirect.INHERIT)
                .redirectError(ProcessBuilder.Redirect.DISCARD)
                .start();
            if( proc.waitFor(5, TimeUnit.SECONDS) )
                return proc.exitValue() == 0;
            proc.destroyForcibly();
        }
        catch( Exception e ) {
            // ignore and fall back to the java console
        }
        return isConsoleTerminal();
    }

    private static boolean isConsoleTerminal() {
        final Console console = System.console();
        if( console == null )
            return false;
        // JDK 22+ returns a console even without a terminal
        try {
            return (Boolean) Console.class.getMethod("isTerminal").invoke(console);
        }
        catch( NoSuchMethodException e ) {
            return true;
        }
        catch( Exception e ) {
            return false;
        }
    }

    /**
     * Output stream that drops CSI (`ESC [ ... cmd`) and OSC (`ESC ] ... BEL|ST`) sequences.
     */
    static class StripOutputStream extends FilterOutputStream {

        private static final int ESC = 27;
        private static final int BEL = 7;

        // max length of an escape sequence before it is abandoned
        static final int MAX_SEQUENCE = 100;

        private enum State { TEXT, ESCAPE, CSI, OSC, OSC_ESCAPE }

        private State state = State.TEXT;

        private int length;

        StripOutputStream(OutputStream out) {
            super(out);
        }

        @Override
        public void write(int b) throws IOException {
            write(new byte[] { (byte) b }, 0, 1);
        }

        @Override
        public synchronized void write(byte[] b, int off, int len) throws IOException {
            final ByteArrayOutputStream text = new ByteArrayOutputStream(len);
            for( int i = off; i < off + len; i++ )
                strip(b[i] & 0xFF, text);
            text.writeTo(out);
        }

        private void strip(int b, ByteArrayOutputStream text) {
            // abandon an unterminated sequence so it can't swallow the rest of the output;
            // OSC has no length limit because hyperlink URLs can be long
            final boolean osc = state == State.OSC || state == State.OSC_ESCAPE;
            if( state != State.TEXT && (b == '\n' || (!osc && ++length > MAX_SEQUENCE)) ) {
                state = State.TEXT;
                if( b == '\n' ) text.write(b);
                return;
            }
            switch( state ) {
                case TEXT:
                    if( b == ESC ) { state = State.ESCAPE; length = 0; }
                    else text.write(b);
                    break;
                case ESCAPE:
                    if( b == '[' ) state = State.CSI;
                    else if( b == ']' ) state = State.OSC;
                    else { text.write(ESC); text.write(b); state = State.TEXT; }
                    break;
                case CSI:
                    // final byte of a control sequence
                    if( b >= 0x40 && b <= 0x7E ) state = State.TEXT;
                    break;
                case OSC:
                    if( b == BEL ) state = State.TEXT;
                    else if( b == ESC ) state = State.OSC_ESCAPE;
                    break;
                case OSC_ESCAPE:
                    state = b == '\\' ? State.TEXT : State.OSC;
                    break;
            }
        }
    }
}
