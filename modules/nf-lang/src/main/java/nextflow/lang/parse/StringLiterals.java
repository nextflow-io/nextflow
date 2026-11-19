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

/**
 * Decoding of string literal text. Escapes have already been checked by the lexer.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
final class StringLiterals {

    private StringLiterals() {}

    /** The value of a plain string token, including its quotes or slashes. */
    static String value(String text, int start, int end) {
        if (text.charAt(start) == '/')
            return slashy(text, start, end);
        var delim = text.startsWith("'''", start) || text.startsWith("\"\"\"", start) ? 3 : 1;
        var contentEnd = Math.max(start + delim, end - delim);
        // an unterminated string has no closing quote
        var c = text.charAt(start);
        if (end - start < 2 * delim || !text.startsWith(String.valueOf(c).repeat(delim), end - delim))
            contentEnd = end;
        return decode(text, start + delim, contentEnd);
    }

    /**
     * Decode the escapes in {@code text[start, end)}. Invalid escapes are kept
     * as written.
     */
    static String decode(String text, int start, int end) {
        if (indexOf(text, '\\', start, end) < 0)
            return text.substring(start, end);
        var sb = new StringBuilder(end - start);
        var i = start;
        while (i < end) {
            var c = text.charAt(i);
            if (c != '\\' || i + 1 >= end) {
                sb.append(c);
                i++;
                continue;
            }
            var n = text.charAt(i + 1);
            switch (n) {
                case 'b' -> sb.append('\b');
                case 't' -> sb.append('\t');
                case 'n' -> sb.append('\n');
                case 'f' -> sb.append('\f');
                case 'r' -> sb.append('\r');
                case 's' -> sb.append(' ');
                case '"', '\'', '\\', '$' -> sb.append(n);
                case '\n' -> {}
                case '\r' -> {
                    if (i + 2 < end && text.charAt(i + 2) == '\n')
                        i++;
                }
                case 'u' -> {
                    if (i + 6 <= end && isHex(text, i + 2, i + 6)) {
                        sb.append((char) Integer.parseInt(text, i + 2, i + 6, 16));
                        i += 4;
                    }
                    else {
                        sb.append("\\u");
                    }
                }
                case '0', '1', '2', '3', '4', '5', '6', '7' -> {
                    var octalEnd = Math.min(Lexer.octalEnd(text, i), end);
                    sb.append((char) Integer.parseInt(text, i + 1, octalEnd, 8));
                    i = octalEnd - 2;
                }
                default -> sb.append('\\').append(n);
            }
            i += 2;
        }
        return sb.toString();
    }

    /** A slashy string: {@code \/} is a slash, everything else is verbatim. */
    private static String slashy(String text, int start, int end) {
        var contentEnd = end - start >= 2 && text.charAt(end - 1) == '/' && text.charAt(end - 2) != '\\' ? end - 1 : end;
        return text.substring(start + 1, contentEnd).replace("\\/", "/");
    }

    /** The index of {@code c} in {@code text[from, to)}, or -1. */
    static int indexOf(String text, char c, int from, int to) {
        for (int i = from; i < to; i++) {
            if (text.charAt(i) == c)
                return i;
        }
        return -1;
    }

    private static boolean isHex(String text, int start, int end) {
        for (int i = start; i < end; i++) {
            var c = text.charAt(i);
            if (!((c >= '0' && c <= '9') || (c >= 'a' && c <= 'f') || (c >= 'A' && c <= 'F')))
                return false;
        }
        return true;
    }
}
