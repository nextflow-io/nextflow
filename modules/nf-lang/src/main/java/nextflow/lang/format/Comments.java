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
package nextflow.lang.format;

import java.util.ArrayList;
import java.util.BitSet;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import nextflow.lang.parse.Lexer;
import nextflow.lang.parse.TokenKind;
import nextflow.lang.parse.Tokens;
import nextflow.lang.source.SourceFile;

/**
 * The comments of a source file, with the line layout that the formatter
 * needs: which lines have tokens (for blank lines) and the first column of
 * each line (for indentation).
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class Comments {

    /**
     * A comment. The text has its line endings normalized to LF and its
     * trailing whitespace removed; {@code start} and {@code end} are offsets.
     *
     * @param ownLine whether the comment is the first thing on its line, as
     *     opposed to an end-of-line comment after some code
     */
    public record Comment(String text, int start, int end, int line, int column, int lastLine, boolean ownLine) {
        @Override
        public String toString() {
            return text + " (line " + line + ")";
        }
    }

    private final List<Comment> comments;

    private final BitSet contentLines;

    private final Map<Integer,Integer> firstColumns;

    private final String shebang;

    private Comments(List<Comment> comments, BitSet contentLines, Map<Integer,Integer> firstColumns, String shebang) {
        this.comments = comments;
        this.contentLines = contentLines;
        this.firstColumns = firstColumns;
        this.shebang = shebang;
    }

    public List<Comment> comments() {
        return comments;
    }

    /** The same line layout, without comments. */
    Comments withoutComments() {
        return new Comments(List.of(), contentLines, firstColumns, null);
    }

    public String shebang() {
        return shebang;
    }

    /**
     * Whether an offset is at the first token of its line.
     */
    public boolean startsLine(int line, int column) {
        var first = firstColumns.get(line);
        return first != null && first == column;
    }

    public int blankLinesBefore(int line) {
        int result = 0;
        for( int i = line - 1; i >= 1 && !contentLines.get(i); i-- )
            result++;
        return result;
    }

    /**
     * Collect the comments of a source file by lexing it.
     *
     * @param source
     * @param script whether the source is a script rather than a config file
     */
    public static Comments of(SourceFile source, boolean script) {
        return collect(Lexer.lex(source, script));
    }

    public static Comments collect(Tokens tokens) {
        var source = tokens.source();
        var text = source.text();
        var comments = new ArrayList<Comment>();
        var contentLines = new BitSet();
        var firstColumns = new HashMap<Integer,Integer>();
        int lastCodeLine = -1;

        String shebang = null;
        if( tokens.shebang() != null ) {
            // the shebang must stay on the first line, so it is not
            // subject to comment attachment
            shebang = normalizeText(text.substring(tokens.shebang().start(), tokens.shebang().end()));
            contentLines.set(1);
            firstColumns.put(1, 1);
        }

        var trivia = tokens.comments();
        var t = 0;
        var c = 0;
        var count = tokens.count();
        while( t < count || c < trivia.size() ) {
            var isComment = c < trivia.size() && (t >= count || trivia.get(c).span().start() < tokens.start(t));
            int start, end;
            if( isComment ) {
                var span = trivia.get(c++).span();
                start = span.start();
                end = span.end();
            }
            else {
                var kind = tokens.kind(t);
                start = tokens.start(t);
                end = tokens.end(t);
                t++;
                if( kind == TokenKind.EOF || kind == TokenKind.NL || start == end )
                    continue;
            }

            var raw = text.substring(start, end).stripTrailing();
            var tokenText = normalizeText(raw);
            var line = source.line(start);
            var column = source.column(start);
            var lastLine = line + countNewLines(tokenText);
            contentLines.set(line, lastLine + 1);
            firstColumns.putIfAbsent(line, column);

            if( isComment )
                comments.add(new Comment(tokenText, start, start + raw.length(), line, column, lastLine, lastCodeLine != line));
            else
                lastCodeLine = lastLine;
        }

        return new Comments(comments, contentLines, firstColumns, shebang);
    }

    private static String normalizeText(String text) {
        return text.replace("\r\n", "\n").replace('\r', '\n').stripTrailing();
    }

    static int countNewLines(String text) {
        int result = 0;
        for( int i = 0; i < text.length(); i++ ) {
            if( text.charAt(i) == '\n' )
                result++;
        }
        return result;
    }

    /**
     * Normalize the text of a comment to a form that does not change when it
     * is re-indented or re-wrapped, to compare the comments of two sources.
     */
    public static String normalize(String text) {
        return text.replaceAll("\\s+", " ").strip();
    }

    /**
     * The normalized text of every comment in a source, sorted, to check
     * that formatting did not lose, duplicate, or alter a comment.
     *
     * @param source
     * @param script whether the source is a script rather than a config file
     */
    public static List<String> textsOf(String source, boolean script) {
        var comments = of(new SourceFile("", source), script);
        var result = new ArrayList<String>();
        if( comments.shebang() != null )
            result.add(normalize(comments.shebang()));
        for( var comment : comments.comments() )
            result.add(normalize(comment.text()));
        Collections.sort(result);
        return result;
    }

}
