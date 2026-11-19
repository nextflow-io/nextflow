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
package nextflow.script.formatter;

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
 * The comments in a source file, collected from the tokens of the lexer.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class Comments {

    public static final Comments EMPTY = new Comments(Collections.emptyList(), new BitSet(), Collections.emptyMap(), null);

    private final List<Comment> comments;

    /**
     * The lines that contain at least one token, used to derive the
     * number of blank lines above a given line.
     */
    private final BitSet contentLines;

    /**
     * The column of the first token on each line, used to tell whether a
     * node begins its line -- i.e. whether its column is an indentation.
     */
    private final Map<Integer,Integer> firstColumns;

    private final String shebang;

    private Comments(List<Comment> comments, BitSet contentLines, Map<Integer,Integer> firstColumns, String shebang) {
        this.comments = comments;
        this.contentLines = contentLines;
        this.firstColumns = firstColumns;
        this.shebang = shebang;
    }

    /**
     * Determine whether a position is the first token on its line.
     *
     * @param line   1-based
     * @param column 1-based
     */
    public boolean startsLine(int line, int column) {
        var first = firstColumns.get(line);
        return first != null && first == column;
    }

    public List<Comment> getComments() {
        return comments;
    }

    public String getShebang() {
        return shebang;
    }

    public int blankLinesBefore(int line) {
        int result = 0;
        for( int i = line - 1; i >= 1 && !contentLines.get(i); i-- )
            result++;
        return result;
    }

    /**
     * Collect the comments from the tokens of the hand-written lexer, which
     * keeps comments apart from the tokens.
     *
     * @param tokens
     */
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
            shebang = text.substring(tokens.shebang().start(), tokens.shebang().end()).replace("\r\n", "\n").replace('\r', '\n').stripTrailing();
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

            var tokenText = text.substring(start, end).replace("\r\n", "\n").replace('\r', '\n').stripTrailing();
            var line = source.line(start);
            var column = source.column(start);
            var lastLine = line + Comment.countNewLines(tokenText);
            contentLines.set(line, lastLine + 1);
            firstColumns.putIfAbsent(line, column);

            if( isComment )
                comments.add(new Comment(tokenText, line, column, lastCodeLine != line));
            else
                lastCodeLine = lastLine;
        }

        return new Comments(comments, contentLines, firstColumns, shebang);
    }

    /**
     * Get the normalized text of every comment in a source string, sorted, so
     * that the comments of two sources can be compared for equality. Used to
     * verify that formatting did not lose or alter a comment.
     *
     * @param source
     * @param config whether the source is a config file rather than a script
     */
    public static List<String> textsOf(String source, boolean config) {
        var comments = collect(Lexer.lex(new SourceFile("", source), !config));
        var result = new ArrayList<String>();
        if( comments.getShebang() != null )
            result.add(Comment.normalize(comments.getShebang()));
        for( var comment : comments.getComments() )
            result.add(Comment.normalize(comment.text));
        Collections.sort(result);
        return result;
    }


}
