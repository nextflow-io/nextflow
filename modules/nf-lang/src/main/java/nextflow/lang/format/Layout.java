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

import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;

import nextflow.lang.ast.Arg;
import nextflow.lang.ast.Block;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.Nodes;
import nextflow.lang.ast.Stmt;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;

/**
 * The source layout of the nodes that the formatter reads: where a construct
 * starts and ends, on which lines, and the source text between tokens.
 *
 * A few constructs are measured as the former ANTLR grammar measured them,
 * since line breaks and comment placement depend on them: an expression in
 * parentheses spans its outermost parentheses, a labeled statement starts
 * after its label, and a braced block spans from its first statement to the
 * last line break before its closing brace.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
final class Layout {

    final SourceFile source;

    final String text;

    final Comments comments;

    private final Map<Expr,Span> parenSpans = new IdentityHashMap<>();

    Layout(SourceFile source, Node root, Comments comments) {
        this.source = source;
        this.text = source.text();
        this.comments = comments;
        Nodes.walk(root, node -> {
            if( node instanceof Expr.Paren p )
                parenSpans.putIfAbsent(unparen(p), p.span());
            return true;
        });
    }

    /**
     * The expression inside any number of parentheses.
     */
    static Expr unparen(Expr expr) {
        while( expr instanceof Expr.Paren p )
            expr = p.expr();
        return expr;
    }

    /**
     * The span of an expression, including its outermost parentheses.
     */
    Span span(Expr expr) {
        var result = parenSpans.get(expr);
        return result != null ? result : expr.span();
    }

    /**
     * The span of a statement, without its labels.
     */
    static Span span(Stmt stmt) {
        while( stmt instanceof Stmt.Labeled l )
            stmt = l.stmt();
        return stmt.span();
    }

    /**
     * The span of a block, or null for an empty braced block. A single
     * statement without braces spans that statement.
     */
    Span span(Block block) {
        var stmts = block.stmts();
        if( !isBraced(block) )
            return stmts.isEmpty() ? null : span(stmts.get(0));
        if( stmts.isEmpty() )
            return null;
        var start = stmts.get(0).span().start();
        var lastEnd = stmts.get(stmts.size() - 1).span().end();
        return new Span(start, separatorsEnd(lastEnd, block.span().end() - 1));
    }

    boolean isBraced(Block block) {
        return block.span().length() > 0 && text.charAt(block.span().start()) == '{';
    }

    /**
     * The span of call arguments, from the first to the last one, or null
     * if there are none.
     */
    Span span(List<? extends Arg> args) {
        if( args.isEmpty() )
            return null;
        return new Span(argSpan(args.get(0)).start(), argSpan(args.get(args.size() - 1)).end());
    }

    Span argSpan(Arg arg) {
        return arg instanceof Expr e ? span(e) : arg.span();
    }

    boolean hasTrailingComma(List<? extends Node> elements) {
        if( elements.isEmpty() )
            return false;
        var last = elements.get(elements.size() - 1);
        var end = last instanceof Expr e ? span(e).end() : last.span().end();
        var i = skipTrivia(end, true);
        return i < text.length() && text.charAt(i) == ',';
    }

    /**
     * The offset of the {@code else} keyword of an if statement.
     */
    int elseOffset(Stmt.If stmt) {
        return skipTrivia(stmt.then().span().end(), true);
    }

    int line(int offset) {
        return source.line(offset);
    }

    int column(int offset) {
        return source.column(offset);
    }

    boolean isMultiLine(Span span) {
        return line(span.start()) < line(span.end());
    }

    /**
     * Whether an offset is at the first token of its line.
     */
    boolean startsLine(int offset) {
        return comments.startsLine(line(offset), column(offset));
    }

    /**
     * The offset of the first character at or after {@code offset} that is
     * not whitespace or a comment, optionally skipping newlines.
     */
    int skipTrivia(int offset, boolean newlines) {
        var i = offset;
        var n = text.length();
        while( i < n ) {
            var c = text.charAt(i);
            if( c == ' ' || c == '\t' || (newlines && (c == '\n' || c == '\r')) ) {
                i++;
            }
            else if( c == '\\' && i + 1 < n && (text.charAt(i + 1) == '\n' || text.charAt(i + 1) == '\r') ) {
                i += text.startsWith("\r\n", i + 1) ? 3 : 2;
            }
            else if( text.startsWith("//", i) && newlines ) {
                while( i < n && text.charAt(i) != '\n' )
                    i++;
            }
            else if( text.startsWith("/*", i) ) {
                var end = text.indexOf("*/", i + 2);
                i = end < 0 ? n : end + 2;
            }
            else {
                break;
            }
        }
        return i;
    }

    /**
     * The end of the whitespace between the end of the last statement of a
     * block and its closing brace, without the last line break.
     */
    private int separatorsEnd(int lastEnd, int close) {
        var i = close;
        while( i > lastEnd ) {
            var c = text.charAt(i - 1);
            if( c == ' ' || c == '\t' )
                i--;
            else if( c == '\n' && i - 2 >= lastEnd && text.charAt(i - 2) == '\\' )
                i -= 2;
            else if( c == '\n' && i - 3 >= lastEnd && text.charAt(i - 2) == '\r' && text.charAt(i - 3) == '\\' )
                i -= 3;
            else
                break;
        }
        return Math.max(i, lastEnd);
    }

    String text(Span span) {
        return text.substring(span.start(), span.end());
    }

    /**
     * Whether a name or string is quoted.
     */
    boolean isQuoted(Span span) {
        if( span.length() == 0 )
            return false;
        var c = text.charAt(span.start());
        return c == '\'' || c == '"' || c == '/';
    }

}
