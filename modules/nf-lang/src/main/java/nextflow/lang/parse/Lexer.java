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

import static nextflow.lang.parse.TokenKind.*;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.source.Comment;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;

/**
 * Splits source text into tokens, following the lexical grammar of the
 * Nextflow language. Newlines inside parentheses and brackets are not
 * emitted. Never fails: invalid input is reported
 * and becomes an {@link TokenKind#ERROR} token, or is kept in the token it
 * belongs to.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class Lexer {

    private static final byte PAREN = 0;
    private static final byte BRACKET = 1;
    private static final byte BRACE = 2;
    private static final byte INTERP = 3;
    private static final byte INTERP_TRIPLE = 4;

    private final SourceFile source;
    private final String text;
    private final int length;
    private int pos;

    private TokenKind[] kinds;
    private int[] starts;
    private int[] ends;
    private int count;

    private byte[] stack = new byte[16];
    private int[] stringStarts = new int[16];
    private int depth;

    private final List<Comment> comments = new ArrayList<>();
    private final List<Diagnostic> diagnostics = new ArrayList<>();
    private Span shebang;

    private Lexer(SourceFile source) {
        this.source = source;
        this.text = source.text();
        this.length = text.length();
        var capacity = length / 4 + 16;
        this.kinds = new TokenKind[capacity];
        this.starts = new int[capacity];
        this.ends = new int[capacity];
    }

    /**
     * Lex a source file. A shebang line is allowed on the first line of a
     * script only.
     */
    public static Tokens lex(SourceFile source, boolean script) {
        var lexer = new Lexer(source);
        lexer.run(script);
        return new Tokens(source, lexer.kinds, lexer.starts, lexer.ends, lexer.count,
            lexer.comments, lexer.shebang, lexer.diagnostics);
    }

    private void run(boolean script) {
        if (script && text.startsWith("#!")) {
            pos = lineEnd(0);
            shebang = new Span(0, pos);
        }
        while (true) {
            skipWhitespace();
            if (pos >= length)
                break;
            next();
        }
        // close strings left open inside an interpolation
        for (int i = depth - 1; i >= 0; i--) {
            if (stack[i] == INTERP || stack[i] == INTERP_TRIPLE) {
                unterminatedString(stringStarts[i], stack[i] == INTERP_TRIPLE);
                emit(INTERP_END, length, length);
                emit(STRING_END, length, length);
            }
        }
        emit(EOF, length, length);
        bareCarriageReturns();
    }

    /**
     * Report the first carriage return outside comments that is not followed
     * by a newline. Groovy counts it as a line ending, which would shift the
     * line numbers of the generated code.
     */
    private void bareCarriageReturns() {
        var comment = 0;
        for (int i = text.indexOf('\r'); i >= 0; i = text.indexOf('\r', i + 1)) {
            if (i + 1 < length && text.charAt(i + 1) == '\n')
                continue;
            while (comment < comments.size() && comments.get(comment).span().end() <= i)
                comment++;
            if (comment < comments.size() && comments.get(comment).span().start() <= i)
                continue;
            error(ErrorCode.E0001, "unexpected carriage return", new Span(i, i + 1), "carriage return",
                "only LF and CRLF line endings are supported");
            diagnostics.sort(Comparator.comparingInt(d -> d.span().start()));
            return;
        }
    }

    /** Skip spaces, tabs, and line continuations (a '\\' at the end of a line). */
    private void skipWhitespace() {
        while (pos < length) {
            var c = text.charAt(pos);
            if (c == ' ' || c == '\t' || c == '\r')
                pos++;
            else if (c != '\\' || !lineContinuation())
                return;
        }
    }

    private boolean lineContinuation() {
        if (at(1, '\n'))
            pos += 2;
        else if (at(1, '\r') && at(2, '\n'))
            pos += 3;
        else
            return false;
        return true;
    }

    private void next() {
        var start = pos;
        var c = text.charAt(pos);
        switch (c) {
            case '\n' -> {
                pos++;
                if (newlinesEmitted() && count > 0 && kinds[count - 1] != NL)
                    emit(NL, start, start + 1);
            }
            case '/' -> {
                if (at(1, '/'))
                    lineComment();
                else if (at(1, '*'))
                    blockComment();
                else if (pos + 1 < length && valueAllowed())
                    slashy();
                else if (at(1, '='))
                    op(SLASH_ASSIGN, 2);
                else
                    op(SLASH, 1);
            }
            case '"' -> doubleQuoted();
            case '\'' -> singleQuoted();
            case '(' -> { push(PAREN, 0); op(LPAREN, 1); }
            case ')' -> { pop(PAREN); op(RPAREN, 1); }
            case '[' -> { push(BRACKET, 0); op(LBRACKET, 1); }
            case ']' -> { pop(BRACKET); op(RBRACKET, 1); }
            case '{' -> { push(BRACE, 0); op(LBRACE, 1); }
            case '}' -> closeBrace();
            case ',' -> op(COMMA, 1);
            case ';' -> op(SEMI, 1);
            case ':' -> op(COLON, 1);
            case '.' -> {
                if (isDigit(charAt(pos + 1)) && valueAllowed())
                    number();
                else if (at(1, '.') && at(2, '<'))
                    op(RANGE_EXCLUSIVE, 3);
                else if (at(1, '.'))
                    op(RANGE, 2);
                else
                    op(DOT, 1);
            }
            case '?' -> {
                if (at(1, '.'))
                    op(SAFE_DOT, 2);
                else if (at(1, ':'))
                    op(ELVIS, 2);
                else if (at(1, '='))
                    op(ELVIS_ASSIGN, 2);
                else
                    op(QUESTION, 1);
            }
            case '-' -> {
                if (at(1, '>'))
                    op(ARROW, 2);
                else if (at(1, '='))
                    op(MINUS_ASSIGN, 2);
                else
                    op(MINUS, 1);
            }
            case '+' -> op(at(1, '=') ? PLUS_ASSIGN : PLUS, at(1, '=') ? 2 : 1);
            case '%' -> op(at(1, '=') ? PERCENT_ASSIGN : PERCENT, at(1, '=') ? 2 : 1);
            case '*' -> {
                if (at(1, '*'))
                    op(at(2, '=') ? POWER_ASSIGN : POWER, at(2, '=') ? 3 : 2);
                else if (at(1, '.'))
                    op(SPREAD_DOT, 2);
                else if (at(1, '='))
                    op(STAR_ASSIGN, 2);
                else
                    op(STAR, 1);
            }
            case '=' -> {
                if (at(1, '=') && at(2, '~'))
                    op(REGEX_MATCH, 3);
                else if (at(1, '='))
                    op(EQ, 2);
                else if (at(1, '~'))
                    op(REGEX_FIND, 2);
                else
                    op(ASSIGN, 1);
            }
            case '!' -> {
                if (at(1, '='))
                    op(NE, 2);
                else if (text.startsWith("in", pos + 1) && notInFollows(charAt(pos + 3)))
                    op(NOT_IN, 3);
                else if (text.startsWith("instanceof", pos + 1) && isSpace(charAt(pos + 11)))
                    op(NOT_INSTANCEOF, 11);
                else
                    op(NOT, 1);
            }
            case '<' -> {
                if (at(1, '=') && at(2, '>'))
                    op(SPACESHIP, 3);
                else if (at(1, '='))
                    op(LE, 2);
                else if (at(1, '<'))
                    op(at(2, '=') ? SHL_ASSIGN : SHL, at(2, '=') ? 3 : 2);
                else
                    op(LT, 1);
            }
            case '>' -> op(at(1, '=') ? GE : GT, at(1, '=') ? 2 : 1);
            case '&' -> {
                if (at(1, '&'))
                    op(AND, 2);
                else
                    op(at(1, '=') ? AMP_ASSIGN : AMP, at(1, '=') ? 2 : 1);
            }
            case '|' -> {
                if (at(1, '|'))
                    op(OR, 2);
                else
                    op(at(1, '=') ? PIPE_ASSIGN : PIPE, at(1, '=') ? 2 : 1);
            }
            case '^' -> op(at(1, '=') ? CARET_ASSIGN : CARET, at(1, '=') ? 2 : 1);
            case '~' -> op(TILDE, 1);
            default -> {
                if (isDigit(c))
                    number();
                else if (isIdentStart(c) || c == '$')
                    identifier();
                else
                    unexpectedChar();
            }
        }
    }

    // -- brackets and newlines

    private boolean newlinesEmitted() {
        return depth == 0 || stack[depth - 1] == BRACE;
    }

    private void push(byte kind, int stringStart) {
        if (depth == stack.length) {
            stack = Arrays.copyOf(stack, depth * 2);
            stringStarts = Arrays.copyOf(stringStarts, depth * 2);
        }
        stack[depth] = kind;
        stringStarts[depth] = stringStart;
        depth++;
    }

    /**
     * Pop a '(' or '[' if it is innermost. A stray closer leaves the stack as
     * is.
     */
    private void pop(byte kind) {
        if (depth > 0 && stack[depth - 1] == kind)
            depth--;
    }

    /**
     * A '}' closes the innermost '{' or interpolation, and any '(' or '['
     * left open inside it.
     */
    private void closeBrace() {
        while (depth > 0 && (stack[depth - 1] == PAREN || stack[depth - 1] == BRACKET))
            depth--;
        if (depth > 0 && (stack[depth - 1] == INTERP || stack[depth - 1] == INTERP_TRIPLE)) {
            depth--;
            var triple = stack[depth] == INTERP_TRIPLE;
            var stringStart = stringStarts[depth];
            op(INTERP_END, 1);
            stringBody(stringStart, triple, false);
            return;
        }
        if (depth > 0)
            depth--;
        op(RBRACE, 1);
    }

    // -- comments

    private void lineComment() {
        var start = pos;
        pos = lineEnd(pos);
        comments.add(new Comment(new Span(start, pos), Comment.Kind.LINE));
    }

    private void blockComment() {
        var start = pos;
        var end = text.indexOf("*/", pos + 2);
        if (end < 0) {
            error(ErrorCode.E0003, "unterminated block comment", new Span(start, start + 2), "comment starts here");
            pos = length;
        }
        else {
            pos = end + 2;
        }
        comments.add(new Comment(new Span(start, pos), Comment.Kind.BLOCK));
        // a comment over several lines ends the line, as in Nextflow's grammar
        var newline = text.indexOf('\n', start);
        if (newline >= 0 && newline < pos && newlinesEmitted() && count > 0 && kinds[count - 1] != NL)
            emit(NL, newline, newline + 1);
    }

    private int lineEnd(int from) {
        var end = text.indexOf('\n', from);
        if (end < 0)
            return length;
        return end > from && text.charAt(end - 1) == '\r' ? end - 1 : end;
    }

    // -- identifiers and keywords

    private void identifier() {
        var start = pos;
        pos++;
        while (pos < length && (isIdentPart(text.charAt(pos)) || text.charAt(pos) == '$'))
            pos++;
        emit(keyword(start, pos - start), start, pos);
    }

    private TokenKind keyword(int start, int len) {
        return switch (len) {
            case 2 -> matches(start, "as") ? AS : matches(start, "if") ? IF : matches(start, "in") ? IN : IDENT;
            case 3 -> matches(start, "def") ? DEF : matches(start, "new") ? NEW : matches(start, "try") ? TRY : IDENT;
            case 4 -> switch (text.charAt(start)) {
                case 'e' -> matches(start, "else") ? ELSE : matches(start, "enum") ? ENUM : IDENT;
                case 'f' -> matches(start, "from") ? FROM : IDENT;
                case 'n' -> matches(start, "null") ? NULL : IDENT;
                case 't' -> matches(start, "true") ? TRUE : IDENT;
                default -> IDENT;
            };
            case 5 -> switch (text.charAt(start)) {
                case 'f' -> matches(start, "false") ? FALSE : IDENT;
                case 'c' -> matches(start, "catch") ? CATCH : IDENT;
                case 't' -> matches(start, "throw") ? THROW : IDENT;
                default -> IDENT;
            };
            case 6 -> matches(start, "return") ? RETURN : matches(start, "assert") ? ASSERT : IDENT;
            case 7 -> matches(start, "include") ? INCLUDE : matches(start, "process") ? PROCESS : IDENT;
            case 10 -> matches(start, "instanceof") ? INSTANCEOF : IDENT;
            default -> IDENT;
        };
    }

    private boolean matches(int start, String word) {
        return text.startsWith(word, start);
    }

    // -- numbers

    /**
     * An integer, in decimal, hex ({@code 0x}), binary ({@code 0b}), or
     * octal (a leading {@code 0}), or a decimal float, which may start with
     * '.', with '_' separators between digits and an optional type suffix.
     */
    private void number() {
        var start = pos;
        var kind = INTEGER;
        var decimal = true;
        if (at(0, '0') && (at(1, 'x') || at(1, 'X') || at(1, 'b') || at(1, 'B'))) {
            decimal = false;
            var hex = at(1, 'x') || at(1, 'X');
            pos += 2;
            var digitsStart = pos;
            digits(start, hex ? 16 : 2);
            if (pos == digitsStart)
                error(ErrorCode.E0006, "missing digits after '" + text.substring(start, pos) + "'", new Span(start, pos), null, null);
        }
        else {
            if (!at(0, '.'))
                digits(start, 10);
            if (at(0, '.') && isDigit(charAt(pos + 1))) {
                pos++;
                digits(start, 10);
                kind = FLOAT;
            }
            if (at(0, 'e') || at(0, 'E')) {
                var p = pos + 1;
                if (charAt(p) == '+' || charAt(p) == '-')
                    p++;
                kind = FLOAT;
                pos = p;
                if (isDigit(charAt(p)))
                    digits(start, 10);
                else
                    error(ErrorCode.E0006, "missing digits in the exponent", new Span(start, pos), null, null);
            }
            if (kind == INTEGER && text.charAt(start) == '0' && pos - start > 1 && !isOctal(start, pos))
                error(ErrorCode.E0006, "invalid octal number", new Span(start, pos), null,
                    "a number with a leading zero is octal: remove the leading zero for a decimal number");
        }
        if (pos < length && isIdentPart(text.charAt(pos)))
            kind = suffix(start, kind, decimal);
        emit(kind, start, pos);
    }

    private boolean isOctal(int start, int end) {
        for (int i = start; i < end; i++) {
            var c = text.charAt(i);
            if (c != '_' && (c < '0' || c > '7'))
                return false;
        }
        return true;
    }

    /**
     * A type suffix: l L i I g G on an integer, f F d D g G on a decimal
     * number, where f F d D make it a float. Returns the kind of the literal.
     */
    private TokenKind suffix(int start, TokenKind kind, boolean decimal) {
        var c = text.charAt(pos);
        if (!isIdentPart(charAt(pos + 1))) {
            if (kind == INTEGER && "lLiIgG".indexOf(c) >= 0) {
                pos++;
                return kind;
            }
            if (decimal && "fFdDgG".indexOf(c) >= 0) {
                pos++;
                return c == 'g' || c == 'G' ? kind : FLOAT;
            }
        }
        var suffix = pos;
        while (pos < length && isIdentPart(text.charAt(pos)))
            pos++;
        error(ErrorCode.E0006, "invalid suffix '" + text.substring(suffix, pos) + "' on number literal",
            new Span(start, pos), null, "the type suffixes are l L i I g G for an integer and f F d D g G for a decimal number");
        return kind;
    }

    /** Digits of a radix, with '_' separators between them. */
    private void digits(int start, int radix) {
        var digitsStart = pos;
        while (pos < length && (Character.digit(text.charAt(pos), radix) >= 0 || (text.charAt(pos) == '_' && pos > digitsStart)))
            pos++;
        if (pos > digitsStart && text.charAt(pos - 1) == '_')
            error(ErrorCode.E0006, "number ending with '_' is invalid", new Span(start, pos), null, "remove the trailing '_'");
    }

    // -- strings

    private void singleQuoted() {
        var start = pos;
        var triple = text.startsWith("'''", pos);
        pos += triple ? 3 : 1;
        while (true) {
            if (pos >= length || (!triple && text.charAt(pos) == '\n')) {
                unterminatedString(start, triple);
                break;
            }
            var c = text.charAt(pos);
            if (c == '\\') {
                escape();
            }
            else if (c == '\'' && (!triple || text.startsWith("'''", pos))) {
                pos += triple ? 3 : 1;
                break;
            }
            else {
                pos++;
            }
        }
        emit(STRING, start, pos);
    }

    private void doubleQuoted() {
        var start = pos;
        var triple = text.startsWith("\"\"\"", pos);
        pos += triple ? 3 : 1;
        stringBody(start, triple, true);
    }

    /**
     * Scan the body of a double-quoted string up to its end or the next
     * {@code ${}. A string without interpolation is one STRING token.
     */
    private void stringBody(int stringStart, boolean triple, boolean first) {
        var delim = triple ? 3 : 1;
        var segment = pos;
        while (true) {
            if (pos >= length || (!triple && text.charAt(pos) == '\n')) {
                unterminatedString(stringStart, triple);
                endString(stringStart, segment, pos, pos, first);
                return;
            }
            var c = text.charAt(pos);
            if (c == '\\') {
                escape();
            }
            else if (c == '"' && (!triple || text.startsWith("\"\"\"", pos))) {
                pos += delim;
                endString(stringStart, segment, pos - delim, pos, first);
                return;
            }
            else if (c == '$' && at(1, '{')) {
                if (first)
                    emit(STRING_START, stringStart, stringStart + delim);
                if (pos > segment)
                    emit(STRING_TEXT, segment, pos);
                emit(INTERP_START, pos, pos + 2);
                pos += 2;
                push(triple ? INTERP_TRIPLE : INTERP, stringStart);
                return;
            }
            else if (c == '$' && isIdentStart(charAt(pos + 1))) {
                var end = identEnd(pos + 1);
                var word = keyword(pos + 1, end - pos - 1);
                if (word != IDENT && word != IN && word != FROM && word != PROCESS) {
                    error(ErrorCode.E0005, "'" + text.substring(pos, end) + "' in a string", new Span(pos, end), "reserved word",
                        "write '\\$' for a literal '$'");
                    pos = end;
                    continue;
                }
                if (first)
                    emit(STRING_START, stringStart, stringStart + delim);
                first = false;
                if (pos > segment)
                    emit(STRING_TEXT, segment, pos);
                while (end + 1 < length && text.charAt(end) == '.' && isIdentStart(text.charAt(end + 1)))
                    end = identEnd(end + 1);
                emit(INTERP_PATH, pos, end);
                pos = end;
                segment = pos;
            }
            else if (c == '$') {
                error(ErrorCode.E0005, "bare '$' in a string", new Span(pos, pos + 1), null,
                    "write '\\$' for a literal '$'");
                pos++;
            }
            else {
                pos++;
            }
        }
    }

    private int identEnd(int from) {
        var end = from + 1;
        while (end < length && isIdentPart(text.charAt(end)))
            end++;
        return end;
    }

    /**
     * Whether a value can start here, so that a '/' starts a slashy string and
     * a '.' before a digit starts a number: only where a value cannot end, so
     * not after a name, literal, or closing bracket. As in Nextflow, a value
     * can start after a newline, so a line that starts with '/' starts a
     * slashy string.
     */
    private boolean valueAllowed() {
        var i = count - 1;
        if (i < 0 || kinds[i] == NL)
            return true;
        return switch (kinds[i]) {
            case IDENT, INTEGER, FLOAT, STRING, STRING_END, NULL, TRUE, FALSE, RPAREN, RBRACKET, RBRACE -> false;
            default -> true;
        };
    }

    /**
     * A slashy string {@code /.../}: no escapes but {@code \/}, no
     * interpolation, and may span lines.
     */
    private void slashy() {
        var start = pos;
        pos++;
        while (true) {
            if (pos >= length) {
                error(ErrorCode.E0002, "unterminated slashy string", new Span(start, start + 1), "string starts here",
                    "a '/' after an operator or an opening bracket starts a slashy string");
                break;
            }
            var c = text.charAt(pos);
            if (c == '\\' && at(1, '/')) {
                pos += 2;
            }
            else if (c == '/') {
                pos++;
                break;
            }
            else if (c == '$' && (isIdentStart(charAt(pos + 1)) || charAt(pos + 1) == '{')) {
                var end = charAt(pos + 1) == '{' ? pos + 2 : identEnd(pos + 1);
                error(ErrorCode.E0005, "'" + text.substring(pos, end) + "' in a slashy string", new Span(pos, end), null,
                    "slashy strings do not interpolate: use a double-quoted string");
                pos = end;
            }
            else {
                pos++;
            }
        }
        emit(STRING, start, pos);
    }

    private void endString(int stringStart, int segment, int closeStart, int closeEnd, boolean first) {
        if (first) {
            emit(STRING, stringStart, closeEnd);
            return;
        }
        if (closeStart > segment)
            emit(STRING_TEXT, segment, closeStart);
        emit(STRING_END, closeStart, closeEnd);
    }

    private void unterminatedString(int stringStart, boolean triple) {
        var delim = triple ? 3 : 1;
        error(ErrorCode.E0002, "unterminated string", new Span(stringStart, Math.min(stringStart + delim, length)),
            "string starts here", triple ? null : "use a triple-quoted string for multi-line text");
    }

    /** Check the escape sequence at a backslash and skip it. */
    private void escape() {
        var start = pos;
        var c = charAt(pos + 1);
        switch (c) {
            case 'b', 't', 'n', 'f', 'r', 's', '"', '\'', '\\', '$', '\n' -> pos += 2;
            case '\r' -> pos += at(2, '\n') ? 3 : 2;
            case '0', '1', '2', '3', '4', '5', '6', '7' -> pos = octalEnd(pos);
            case 'u' -> {
                var end = pos + 2;
                while (end < pos + 6 && isHex(charAt(end)))
                    end++;
                if (end < pos + 6) {
                    error(ErrorCode.E0004, "invalid unicode escape", new Span(start, end), null,
                        "a unicode escape has four hex digits, as in '\\u00e9'");
                }
                pos = end;
            }
            default -> {
                if (pos + 1 >= length) {
                    pos++;
                    return;
                }
                var end = pos + 1 + Character.charCount(text.codePointAt(pos + 1));
                error(ErrorCode.E0004, "invalid escape sequence '" + text.substring(start, end) + "'",
                    new Span(start, end), null,
                    "valid escapes are \\b \\t \\n \\f \\r \\s \\\" \\' \\\\ \\$ \\uXXXX and octal \\0 to \\377; write a literal backslash as '\\\\'");
                pos = end;
            }
        }
    }

    /**
     * The end of the octal escape at {@code backslash}: up to three digits if
     * the first is 0-3, else up to two, so that its value is at most 0377.
     */
    static int octalEnd(String text, int backslash) {
        var max = text.charAt(backslash + 1) <= '3' ? 3 : 2;
        var end = backslash + 2;
        while (end < backslash + 1 + max && end < text.length() && text.charAt(end) >= '0' && text.charAt(end) <= '7')
            end++;
        return end;
    }

    private int octalEnd(int backslash) {
        return octalEnd(text, backslash);
    }

    // -- errors

    /** An unexpected character. */
    private void unexpectedChar() {
        var start = pos;
        var cp = text.codePointAt(pos);
        pos += Character.charCount(cp);
        String hint;
        if (cp == '#' && start == 0 && at(0, '!'))
            hint = "a shebang line is allowed only in a script";
        else if (cp == '#')
            hint = "comments start with '//'";
        else
            hint = null;
        error(ErrorCode.E0001, "unexpected character '" + Character.toString(cp) + "'", new Span(start, pos), null, hint);
        emit(ERROR, start, pos);
    }

    private void error(ErrorCode code, String message, Span span, String label) {
        error(code, message, span, label, null);
    }

    private void error(ErrorCode code, String message, Span span, String label, String hint) {
        diagnostics.add(Diagnostic.error(code, message, source, span, label).withHint(hint));
    }

    // -- helpers

    private void op(TokenKind kind, int len) {
        emit(kind, pos, pos + len);
        pos += len;
    }

    private void emit(TokenKind kind, int start, int end) {
        if (count == kinds.length) {
            var capacity = count * 2;
            kinds = Arrays.copyOf(kinds, capacity);
            starts = Arrays.copyOf(starts, capacity);
            ends = Arrays.copyOf(ends, capacity);
        }
        kinds[count] = kind;
        starts[count] = start;
        ends[count] = end;
        count++;
    }

    private boolean at(int offset, char c) {
        var i = pos + offset;
        return i < length && text.charAt(i) == c;
    }

    private char charAt(int i) {
        return i < length ? text.charAt(i) : '\0';
    }

    private static boolean isSpace(char c) {
        return c == ' ' || c == '\t' || c == '\r' || c == '\n';
    }

    /** Whether {@code c} may follow {@code !in}: whitespace or an opening bracket, as in Nextflow. */
    private static boolean notInFollows(char c) {
        return isSpace(c) || c == '[' || c == '(' || c == '{';
    }

    static boolean isDigit(char c) {
        return c >= '0' && c <= '9';
    }

    /**
     * Whether a character can start a name. A name in code may also contain
     * '$', but not a name interpolated in a string.
     */
    static boolean isIdentStart(char c) {
        if (c < 0x80)
            return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || c == '_';
        return Character.isJavaIdentifierStart(c) && !Character.isIdentifierIgnorable(c);
    }

    static boolean isIdentPart(char c) {
        if (c < 0x80)
            return isIdentStart(c) || isDigit(c);
        return Character.isJavaIdentifierPart(c) && !Character.isIdentifierIgnorable(c);
    }

    private static boolean isHex(char c) {
        return isDigit(c) || (c >= 'a' && c <= 'f') || (c >= 'A' && c <= 'F');
    }
}
