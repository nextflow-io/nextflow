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

import java.util.ArrayList;
import java.util.List;

/**
 * Minimal builder for ANSI escape sequences.
 *
 * Mirrors the subset of the jansi API used by Nextflow, including its output:
 * attributes are buffered and emitted as a single SGR sequence before the next
 * text or escape sequence. When disabled, only the text is emitted.
 */
public class Ansi {

    public enum Color {
        BLACK(0), RED(1), GREEN(2), YELLOW(3), BLUE(4), MAGENTA(5), CYAN(6), WHITE(7), DEFAULT(9);

        private final int value;

        Color(int value) { this.value = value; }

        public int value() { return value; }
    }

    public enum Attribute {
        RESET(0),
        INTENSITY_BOLD(1),
        INTENSITY_FAINT(2),
        ITALIC(3),
        UNDERLINE(4),
        INTENSITY_BOLD_OFF(22),
        ITALIC_OFF(23),
        UNDERLINE_OFF(24);

        private final int value;

        Attribute(int value) { this.value = value; }

        public int value() { return value; }
    }

    public enum Erase {
        FORWARD(0), BACKWARD(1), ALL(2);

        private final int value;

        Erase(int value) { this.value = value; }

        public int value() { return value; }
    }

    private static final InheritableThreadLocal<Boolean> ENABLED = new InheritableThreadLocal<>() {
        @Override
        protected Boolean initialValue() { return true; }
    };

    public static void setEnabled(boolean value) {
        ENABLED.set(value);
    }

    public static boolean isEnabled() {
        return ENABLED.get();
    }

    public static Ansi ansi() {
        return new Ansi(isEnabled());
    }

    private final boolean enabled;

    private final StringBuilder builder = new StringBuilder();

    private final List<Integer> attributes = new ArrayList<>(5);

    private Ansi(boolean enabled) {
        this.enabled = enabled;
    }

    public Ansi fg(Color color) {
        return attribute(30 + color.value());
    }

    public Ansi bg(Color color) {
        return attribute(40 + color.value());
    }

    public Ansi a(Attribute attribute) {
        return attribute(attribute.value());
    }

    public Ansi bold() {
        return a(Attribute.INTENSITY_BOLD);
    }

    public Ansi boldOff() {
        return a(Attribute.INTENSITY_BOLD_OFF);
    }

    public Ansi reset() {
        return a(Attribute.RESET);
    }

    public Ansi cursorUp(int lines) {
        return escape(lines + "A");
    }

    public Ansi eraseLine() {
        return escape("K");
    }

    public Ansi eraseLine(Erase kind) {
        return escape(kind.value() + "K");
    }

    public Ansi newline() {
        return a(System.lineSeparator());
    }

    public Ansi a(Object value) {
        flushAttributes();
        builder.append(value);
        return this;
    }

    @Override
    public String toString() {
        flushAttributes();
        return builder.toString();
    }

    private Ansi attribute(int value) {
        if( enabled )
            attributes.add(value);
        return this;
    }

    private Ansi escape(String command) {
        if( enabled ) {
            flushAttributes();
            builder.append("\033[").append(command);
        }
        return this;
    }

    private void flushAttributes() {
        if( attributes.isEmpty() )
            return;
        builder.append("\033[");
        // a lone reset is emitted as `ESC[m`
        if( attributes.size() > 1 || attributes.get(0) != 0 ) {
            for( int i = 0; i < attributes.size(); i++ ) {
                if( i > 0 ) builder.append(';');
                builder.append(attributes.get(i));
            }
        }
        builder.append('m');
        attributes.clear();
    }
}
