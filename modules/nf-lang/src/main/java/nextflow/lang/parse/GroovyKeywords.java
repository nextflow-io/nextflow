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

/**
 * The keywords of Groovy that Nextflow rejects as names: those that are not
 * keywords of the Nextflow grammar, such as {@code class} and {@code for},
 * the primitive type names, such as {@code int}, and {@code import}.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class GroovyKeywords {

    private static final List<String> KEYWORDS = List.of(
        "abstract", "break", "case", "class", "const", "continue", "default", "do", "extends", "final", "finally",
        "for", "goto", "implements", "import", "interface", "native", "package", "private", "protected", "public",
        "static", "super", "switch", "synchronized", "this", "throws", "transient", "void", "volatile", "while",
        "boolean", "byte", "char", "double", "float", "int", "long", "short");

    /**
     * The keywords by a perfect hash of the first two chars and the length.
     * The parser checks every declared name, so the check must be small
     * enough to inline: a set lookup (which hashes the whole name) or a
     * large switch costs several percent of parse time.
     */
    private static final String[] TABLE = new String[128];

    static {
        for (var word : KEYWORDS) {
            var i = hash(word);
            if (TABLE[i] != null)
                throw new IllegalStateException("hash collision: " + word + ", " + TABLE[i]);
            TABLE[i] = word;
        }
    }

    private GroovyKeywords() {}

    public static boolean contains(String name) {
        var len = name.length();
        if (len < 2 || len > 12)
            return false;
        var word = TABLE[hash(name)];
        return word != null && word.equals(name);
    }

    public static boolean isPrimitiveType(String name) {
        return switch (name) {
            case "boolean", "byte", "char", "double", "float", "int", "long", "short" -> true;
            default -> false;
        };
    }

    public static final String LABEL = "Groovy keyword";

    /** The message and hint of E0114 for a Groovy keyword used as a name. */
    public record Message(String message, String hint) {}

    public static Message message(String keyword) {
        return switch (keyword) {
            case "for", "while" -> new Message("'" + keyword + "' loops are not supported",
                "iterate with a collection method, e.g. 'xs.each { x -> ... }'");
            case "switch" -> new Message("'switch' statements are not supported", "use 'if' and 'else if'");
            default -> new Message("'" + keyword + "' cannot be used as a name",
                "Nextflow reserves the keywords of Groovy: use another name");
        };
    }

    private static int hash(String name) {
        return (name.charAt(0) + 12 * name.charAt(1) + 47 * name.length()) & 127;
    }
}
