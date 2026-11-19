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
import java.util.Collections;
import java.util.List;

import nextflow.lang.ast.Arg;
import nextflow.lang.ast.Block;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.Stmt;
import nextflow.lang.ast.TypeRef;
import nextflow.lang.format.CommentAttacher.CallArgs;
import nextflow.lang.format.Comments.Comment;
import nextflow.lang.resolve.Resolution;
import nextflow.lang.resolve.Symbol;
import nextflow.lang.source.Span;
import nextflow.lang.types.Stdlib;
import nextflow.lang.types.Type;
import nextflow.lang.types.TypeDecl;

import static nextflow.lang.format.CommentAttacher.isCallMethod;
import static nextflow.lang.format.CommentAttacher.isLink;
import static nextflow.lang.format.CommentAttacher.receiver;
import static nextflow.lang.format.CommentAttacher.unlabel;
import static nextflow.lang.format.Layout.unparen;

/**
 * Print statements and expressions as formatted source code, with their
 * comments.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class Printer {

    final FormattingOptions options;

    final Layout layout;

    final CommentAttacher comments;

    private final Resolution resolution;

    /** whether the source is a config file, whose variables are untyped */
    private final boolean config;

    private final StringBuilder builder = new StringBuilder();

    private int indentCount = 0;

    private int stringIndentDelta = 0;

    /** print no comments, for a copy of a block whose comments are printed elsewhere */
    private boolean muted;

    Printer(FormattingOptions options, Layout layout, CommentAttacher comments, Resolution resolution, boolean config) {
        this.options = options;
        this.layout = layout;
        this.comments = comments;
        this.resolution = resolution;
        this.config = config;
    }

    void append(char c) {
        builder.append(c);
    }

    void append(String str) {
        builder.append(str);
    }

    void appendIndent() {
        var str = options.insertSpaces()
            ? " ".repeat(options.tabSize() * indentCount)
            : "\t".repeat(indentCount);
        builder.append(str);
    }

    void appendNewLine() {
        builder.append('\n');
    }

    void incIndent() {
        indentCount++;
    }

    void decIndent() {
        indentCount--;
    }

    @Override
    public String toString() {
        return builder.toString();
    }

    /// COMMENTS

    private List<Comment> leading(Object key) {
        return muted ? Collections.emptyList() : comments.leading(key);
    }

    private List<Comment> trailing(Object key) {
        return muted ? Collections.emptyList() : comments.trailing(key);
    }

    private List<Comment> dangling(Object key) {
        return muted ? Collections.emptyList() : comments.dangling(key);
    }

    boolean hasComments(Object key) {
        return !muted && comments.hasComments(key);
    }

    /**
     * Append the comments that precede a node, along with any blank lines
     * that separate them from each other and from the node.
     *
     * @param key
     * @param start the start offset of the node
     */
    void appendLeadingComments(Object key, int start) {
        for( var comment : leading(key) ) {
            appendBlankLines(comment.line());
            appendComment(comment);
        }
        appendBlankLines(layout.line(start));
    }

    void appendLeadingComments(Node node) {
        appendLeadingComments(node, node.span().start());
    }

    /**
     * Append the comments that precede a node that is printed after a fixed
     * prefix, i.e. an {@code else} keyword. The prefix already fixes the
     * surrounding blank lines, so only the comments are appended here.
     */
    void appendCommentsBefore(Object key) {
        for( var comment : leading(key) )
            appendComment(comment);
    }

    /**
     * Append the comments that belong to a construct but not to any
     * particular child, e.g. a comment before a closing brace.
     */
    void appendDanglingComments(Object key) {
        for( var comment : dangling(key) ) {
            appendBlankLines(comment.line());
            appendComment(comment);
        }
    }

    boolean hasTrailingComment(Object key) {
        return !trailing(key).isEmpty();
    }

    void appendTrailingComment(Object key) {
        for( var comment : trailing(key) ) {
            comments.markEmitted(comment);
            append(' ');
            append(comment.text().replace('\n', ' '));
        }
    }

    CommentAligner commentAligner() {
        return new CommentAligner();
    }

    /**
     * Align the trailing comments of a group of entries to the same column
     * when Harshil alignment is enabled. Multi-line entries are excluded.
     */
    class CommentAligner {

        private record Entry(int end, int width, boolean hasComment) {}

        private final List<Entry> entries = new ArrayList<>();

        private int start;

        void begin() {
            start = builder.length();
        }

        void end(Object key) {
            if( !options.harshilAlignment() )
                return;
            var end = builder.length();
            var newline = builder.indexOf("\n", start);
            if( newline != -1 && newline < end )
                return;
            entries.add(new Entry(end, end - start, hasTrailingComment(key)));
        }

        void apply() {
            var width = entries.stream().mapToInt(Entry::width).max().orElse(0);
            for( int i = entries.size() - 1; i >= 0; i-- ) {
                var entry = entries.get(i);
                if( entry.hasComment() )
                    builder.insert(entry.end(), " ".repeat(width - entry.width()));
            }
        }
    }

    private void appendBlankLines(int line) {
        if( builder.length() == 0 )
            return;
        var count = layout.comments.blankLinesBefore(line);
        for( int i = 0; i < count; i++ )
            appendNewLine();
    }

    private void appendComment(Comment comment) {
        comments.markEmitted(comment);
        var lines = comment.text().split("\n", -1);
        for( int i = 0; i < lines.length; i++ ) {
            var line = lines[i].strip();
            appendIndent();
            // preserve the canonical alignment of a block comment
            if( i > 0 && line.startsWith("*") )
                append(' ');
            append(line);
            appendNewLine();
        }
    }

    /// MULTI-LINE STRINGS

    /**
     * Begin printing a statement, recording how far its indentation moved
     * from the source. A multi-line string inside the statement is shifted by
     * the same amount, so that the string body keeps its position relative to
     * the code around it -- which is the property that matters, since a
     * process script is dedented at runtime.
     *
     * Only a statement that begins its own source line has an indentation
     * to compare; for one that starts mid-line the column is a position within
     * a line of code, so its strings are left alone.
     *
     * @param start the start offset of the statement
     * @return the enclosing statement's shift, to be passed to {@link #endStatement}
     */
    int beginStatement(int start) {
        var previous = stringIndentDelta;
        stringIndentDelta = options.insertSpaces() && layout.startsLine(start)
            ? options.tabSize() * indentCount - (layout.column(start) - 1)
            : 0;
        return previous;
    }

    void endStatement(int previous) {
        stringIndentDelta = previous;
    }

    /**
     * Shift the interior lines of a multi-line string by the indentation
     * shift of the statement that contains it. Blank lines are left alone,
     * and a line is never shifted past its first non-whitespace character.
     */
    private String reindentString(String text) {
        var delta = stringIndentDelta;
        if( delta == 0 || text.indexOf('\n') < 0 )
            return text;

        var lines = text.split("\n", -1);
        var builder = new StringBuilder(lines[0]);
        for( int i = 1; i < lines.length; i++ ) {
            builder.append('\n');
            var line = lines[i];
            if( line.isEmpty() ) {
                // an empty line has no indentation to shift
            }
            else if( delta > 0 ) {
                builder.append(" ".repeat(delta));
                builder.append(line);
            }
            else {
                int strip = 0;
                while( strip < -delta && strip < line.length() && line.charAt(strip) == ' ' )
                    strip++;
                builder.append(line, strip, line.length());
            }
        }
        return builder.toString();
    }

    /// STATEMENTS

    /**
     * Print the statements of a block, and the comments before its closing
     * brace.
     */
    void visitBlock(Block block) {
        for( var stmt : block.stmts() )
            visitStatement(stmt);
        appendDanglingComments(block);
    }

    void visitStatement(Stmt stmt) {
        var node = (Stmt) unlabel(stmt);
        // TODO(java21): pattern switch
        if( node instanceof Stmt.If s )
            visitIfElse(s, true);
        else if( node instanceof Stmt.Try s )
            visitTryCatch(s);
        else if( node instanceof Stmt.Return s )
            visitReturn(s);
        else if( node instanceof Stmt.Assert s )
            visitAssert(s);
        else if( node instanceof Stmt.Throw s )
            visitThrow(s);
        else if( isExpressionStatement(node) )
            visitExpressionStatement(stmt);
    }

    /**
     * Whether a statement is an expression, assignment, or declaration,
     * which can have statement labels.
     */
    static boolean isExpressionStatement(Stmt stmt) {
        return stmt instanceof Stmt.ExprStmt
            || stmt instanceof Stmt.Assign
            || stmt instanceof Stmt.VarDecl
            || stmt instanceof Stmt.MultiAssign;
    }

    private void visitIfElse(Stmt.If node, boolean preIndent) {
        // an `else if` is printed by its parent, which has already emitted
        // the comments that precede it
        if( preIndent ) {
            appendLeadingComments(node);
            appendIndent();
        }
        append("if (");
        visitInner(unparen(node.cond()));
        append(") {\n");
        incIndent();
        visitBlock(node.then());
        decIndent();
        appendIndent();
        append("}");
        var orElse = node.orElse();
        if( orElse instanceof Stmt.If is ) {
            appendTrailingComment(node);
            appendNewLine();
            appendCommentsBefore(is);
            appendIndent();
            append("else ");
            visitIfElse(is, false);
            return;
        }
        if( orElse instanceof Block block ) {
            appendNewLine();
            appendCommentsBefore(block);
            appendIndent();
            append("else {\n");
            incIndent();
            visitBlock(block);
            decIndent();
            appendIndent();
            append("}");
        }
        appendTrailingComment(node);
        appendNewLine();
    }

    private Expr currentRootExpr;

    /**
     * Print an expression statement, with the labels of a labeled statement.
     */
    void visitExpressionStatement(Stmt stmt) {
        var node = (Stmt) unlabel(stmt);
        var cre = currentRootExpr;
        currentRootExpr = node instanceof Stmt.ExprStmt es ? unparen(es.expr()) : null;
        var start = Layout.span(node).start();
        appendLeadingComments(node, start);
        appendIndent();
        var sid = beginStatement(start);
        visitStatementLabels(stmt);
        visitStatementExpression(node);
        endStatement(sid);
        appendTrailingComment(node);
        appendNewLine();
        currentRootExpr = cre;
    }

    /**
     * Print an expression, value statement, e.g. a single output value.
     *
     * @param key
     * @param value
     */
    void visitExpressionStatement(Object key, Expr value) {
        var cre = currentRootExpr;
        currentRootExpr = unparen(value);
        var start = value.span().start();
        appendLeadingComments(key, start);
        appendIndent();
        var sid = beginStatement(start);
        visit(value);
        endStatement(sid);
        appendTrailingComment(key);
        appendNewLine();
        currentRootExpr = cre;
    }

    private void visitStatementLabels(Stmt stmt) {
        while( stmt instanceof Stmt.Labeled l ) {
            append(l.label().text());
            append(": ");
            stmt = l.stmt();
        }
    }

    /**
     * Print the expression of an expression statement: an expression, an
     * assignment, or a declaration.
     */
    private void visitStatementExpression(Stmt node) {
        // TODO(java21): pattern switch
        if( node instanceof Stmt.ExprStmt s ) {
            visit(s.expr());
        }
        else if( node instanceof Stmt.Assign s ) {
            visit(s.target());
            append(' ');
            append(s.op().text);
            append(' ');
            visitRootExpression(s.value());
        }
        else if( node instanceof Stmt.VarDecl s ) {
            append("def ");
            if( s.tuple() ) {
                append('(');
                for( int i = 0; i < s.names().size(); i++ ) {
                    if( i > 0 )
                        append(", ");
                    visitDeclaredName(s.names().get(i));
                }
                append(')');
            }
            else {
                visitDeclaredName(s.names().get(0));
            }
            if( s.init() != null ) {
                append(" = ");
                visitRootExpression(s.init());
            }
        }
        else if( node instanceof Stmt.MultiAssign s ) {
            append('(');
            for( int i = 0; i < s.targets().size(); i++ ) {
                if( i > 0 )
                    append(", ");
                visit(s.targets().get(i));
            }
            append(')');
            append(" = ");
            visitRootExpression(s.value());
        }
    }

    /**
     * Print the value of an assignment, whose method chain can be wrapped.
     */
    private void visitRootExpression(Expr value) {
        var cre = currentRootExpr;
        currentRootExpr = unparen(value);
        visit(value);
        currentRootExpr = cre;
    }

    private void visitDeclaredName(Param p) {
        append(p.name().text());
        if( !config && hasType(p) ) {
            append(": ");
            visitTypeAnnotation(p);
        }
    }

    private void visitReturn(Stmt.Return node) {
        var cre = currentRootExpr;
        currentRootExpr = node.value() != null ? unparen(node.value()) : null;
        appendLeadingComments(node);
        appendIndent();
        var sid = beginStatement(node.span().start());
        append("return ");
        // a bare `return` returns null
        if( node.value() != null )
            visit(node.value());
        else
            append("null");
        endStatement(sid);
        appendTrailingComment(node);
        appendNewLine();
        currentRootExpr = cre;
    }

    private void visitAssert(Stmt.Assert node) {
        appendLeadingComments(node);
        appendIndent();
        var sid = beginStatement(node.span().start());
        append("assert ");
        visit(node.cond());
        if( node.message() != null && !(unparen(node.message()) instanceof Expr.NullLit) ) {
            append(" : ");
            visit(node.message());
        }
        endStatement(sid);
        appendTrailingComment(node);
        appendNewLine();
    }

    private void visitTryCatch(Stmt.Try node) {
        appendLeadingComments(node);
        appendIndent();
        append("try {\n");
        incIndent();
        visitBlock(node.body());
        decIndent();
        appendIndent();
        append("}");
        appendTrailingComment(node);
        appendNewLine();
        for( var clause : node.catches() ) {
            // a catch of several types is printed once for each type, with
            // the comments in the last one
            var types = clause.types().isEmpty() ? Collections.<TypeRef>singletonList(null) : clause.types();
            for( int i = 0; i < types.size(); i++ ) {
                var muted = this.muted;
                this.muted = muted || i + 1 < types.size();
                visitCatch(clause, types.get(i));
                this.muted = muted;
            }
        }
    }

    private void visitCatch(Stmt.Catch node, TypeRef type) {
        appendLeadingComments(node);
        appendIndent();
        append("catch (");
        var name = node.variable().name().text();
        if( type instanceof TypeRef.Named named && !isObject(named) ) {
            var typeName = named.name().text();
            typeName = typeName.substring(typeName.lastIndexOf('.') + 1);
            // a config file has no type annotations
            if( config ) {
                append(typeName);
                append(' ');
                append(name);
            }
            else {
                append(name);
                append(": ");
                append(typeName);
            }
        }
        else {
            append(name);
        }
        append(") {\n");
        incIndent();
        visitBlock(node.body());
        decIndent();
        appendIndent();
        append("}");
        appendTrailingComment(node);
        appendNewLine();
    }

    private void visitThrow(Stmt.Throw node) {
        appendLeadingComments(node);
        appendIndent();
        var sid = beginStatement(node.span().start());
        append("throw ");
        visit(node.value());
        endStatement(sid);
        appendTrailingComment(node);
        appendNewLine();
    }

    /// DIRECTIVES

    /**
     * Print a directive: a call without parentheses on a line of its own,
     * or with parentheses if its arguments have comments.
     *
     * @param owner the key of the statement
     * @param call the key of the call
     * @param start the start offset of the statement
     * @param name
     * @param args the arguments, including a trailing closure
     */
    void visitDirective(Object owner, Object call, int start, String name, List<Arg> args) {
        appendIndent();
        var sid = beginStatement(start);
        append(name);
        if( !args.isEmpty() ) {
            var named = new ArrayList<Expr.NamedArg>();
            var positional = new ArrayList<Expr>();
            for( var arg : args ) {
                if( arg instanceof Expr.NamedArg na )
                    named.add(na);
                else
                    positional.add((Expr) arg);
            }
            // the arguments are wrapped in parentheses to print their comments
            var wrap = hasComments(call, positional) || hasEntryComments(call, named);
            if( wrap ) {
                append('(');
                incIndent();
            }
            else {
                append(' ');
            }
            var argsStart = builder.length();
            visitArguments(positional, named, wrap);
            // `name [...]` would be parsed as an index expression
            if( !wrap && builder.charAt(argsStart) == '[' ) {
                builder.setCharAt(argsStart - 1, '(');
                append(')');
            }
            if( wrap ) {
                appendNewLine();
                appendDanglingComments(call);
                decIndent();
                appendIndent();
                append(')');
            }
        }
        endStatement(sid);
        appendTrailingComment(owner);
        appendNewLine();
    }

    /// EXPRESSIONS

    private boolean inWrappedMethodChain;

    /**
     * Print an expression, with its parentheses. Nested parentheses are
     * printed once.
     */
    void visit(Expr expr) {
        if( expr instanceof Expr.Paren ) {
            append('(');
            visitInner(unparen(expr));
            append(')');
        }
        else {
            visitInner(expr);
        }
    }

    private void visitInner(Expr expr) {
        // TODO(java21): pattern switch
        if( expr instanceof Expr.Call e )
            visitCall(e);
        else if( expr instanceof Expr.Invoke e )
            visitInvoke(e);
        else if( expr instanceof Expr.Binary e )
            visitBinary(e);
        else if( expr instanceof Expr.Ternary e )
            visitTernary(e);
        else if( expr instanceof Expr.Unary e )
            visitUnary(e);
        else if( expr instanceof Expr.Closure e )
            visitClosure(e);
        else if( expr instanceof Expr.ListLit e )
            visitList(e);
        else if( expr instanceof Expr.MapLit e )
            visitMap(e);
        else if( expr instanceof Expr.Property e )
            visitProperty(e);
        else if( expr instanceof Expr.Index e )
            visitIndex(e);
        else if( expr instanceof Expr.Cast e )
            visitCast(e);
        else if( expr instanceof Expr.InstanceOf e )
            visitInstanceOf(e);
        else if( expr instanceof Expr.New e )
            visitNew(e);
        else if( expr instanceof Expr.Ident e )
            visitIdent(e);
        else if( expr instanceof Expr.InterpStr e )
            visitInterpString(e);
        else if( expr instanceof Expr.StrLit e )
            visitString(e.span());
        else if( expr instanceof Expr.IntLit || expr instanceof Expr.FloatLit )
            append(layout.text(expr.span()));
        else if( expr instanceof Expr.BoolLit e )
            append(e.value() ? "true" : "false");
        else if( expr instanceof Expr.NullLit )
            append("null");
        else
            append(layout.text(expr.span()));
    }

    private void visitCall(Expr.Call node) {
        visitMethodCall(node, node.receiver(), node.access(), node.name().span(), node.name().text(), node.args(), node.trailing());
    }

    /**
     * Print a call of a value, {@code f(x)(y)}, as a call of its {@code call}
     * method, {@code f(x).call(y)}, or a call of a method named by a string,
     * {@code "m"()}.
     */
    private void visitInvoke(Expr.Invoke node) {
        if( isCallMethod(node) ) {
            visitMethodCall(node, node.target(), Expr.Access.DOT, null, "call", node.args(), null);
        }
        else {
            var target = (Expr.StrLit) node.target();
            visitMethodCall(node, null, null, target.span(), null, node.args(), null);
        }
    }

    /**
     * Print a method call.
     *
     * @param node
     * @param receiver the receiver, or null for a call on a plain name
     * @param access
     * @param nameSpan the span of the method name, or null for {@code call}
     * @param nameText the method name, or null for a string
     * @param args
     * @param trailing the trailing closure, or null
     */
    private void visitMethodCall(Expr node, Expr receiver, Expr.Access access, Span nameSpan, String nameText, List<Arg> args, Expr trailing) {
        var beginWrappedMethodChain = shouldWrapMethodChain(node);
        if( beginWrappedMethodChain )
            inWrappedMethodChain = true;

        if( receiver != null ) {
            visit(receiver);
            if( inWrappedMethodChain ) {
                var receiverKey = unparen(receiver);
                var receiverComment = hasTrailingComment(receiverKey);
                appendTrailingComment(receiverKey);
                incIndent();
                var linkComments = leading(node);
                // a namespace receiver stays on the same line, unless a
                // comment needs a line of its own
                if( !isNamespace(receiverKey) || !linkComments.isEmpty() || receiverComment ) {
                    appendNewLine();
                    for( var comment : linkComments )
                        appendComment(comment);
                    appendIndent();
                }
            }
            append(access.text);
        }

        if( nameText != null && nameSpan != null )
            visitMemberName(nameSpan, nameText);
        else if( nameText != null )
            append(nameText);
        else
            visitString(nameSpan);

        var iwmc = inWrappedMethodChain;
        inWrappedMethodChain = false;
        visitCallArguments(node, nameSpan, args, trailing);
        inWrappedMethodChain = iwmc;

        if( receiver != null && inWrappedMethodChain )
            decIndent();
        if( beginWrappedMethodChain )
            inWrappedMethodChain = false;
    }

    private void visitCallArguments(Object key, Span nameSpan, List<Arg> args, Expr trailing) {
        var callArgs = CallArgs.of(args, trailing);
        if( !callArgs.isEmpty() || callArgs.closure() == null ) {
            var wrap = shouldWrapMethodCall(nameSpan, args) || hasComments(key, callArgs.positional()) || hasEntryComments(key, callArgs.named());
            append('(');
            if( wrap )
                incIndent();
            visitArguments(callArgs.positional(), callArgs.named(), wrap);
            if( wrap ) {
                appendNewLine();
                appendDanglingComments(key);
                decIndent();
                appendIndent();
            }
            append(')');
        }
        if( callArgs.closure() != null ) {
            append(' ');
            visit(callArgs.closure());
        }
    }

    /**
     * Print the arguments of a call: the positional arguments, then the
     * named arguments.
     */
    private void visitArguments(List<Expr> positional, List<Expr.NamedArg> named, boolean wrap) {
        visitPositionalArgs(positional, wrap, !named.isEmpty());
        if( !named.isEmpty() ) {
            // when wrapped, the positional arguments end with a comma
            if( !positional.isEmpty() && !wrap )
                append(", ");
            visitNamedArgs(named, wrap);
        }
    }

    private void visitPositionalArgs(List<Expr> args, boolean wrap) {
        visitPositionalArgs(args, wrap, false);
    }

    /**
     * Print positional arguments or list elements.
     *
     * @param args
     * @param wrap whether to put each argument on a line of its own
     * @param more whether more arguments follow
     */
    private void visitPositionalArgs(List<Expr> args, boolean wrap, boolean more) {
        var comma = wrap ? "," : ", ";
        var trailingComma = wrap && (args.size() > 1 || more);
        for( int i = 0; i < args.size(); i++ ) {
            var arg = args.get(i);
            var key = unparen(arg);
            if( wrap ) {
                appendNewLine();
                appendLeadingComments(key, layout.span(arg).start());
                appendIndent();
            }
            visit(arg);
            if( trailingComma || i + 1 < args.size() )
                append(comma);
            if( wrap )
                appendTrailingComment(key);
        }
    }

    private void visitNamedArgs(List<? extends Node> args, boolean wrap) {
        var comma = wrap ? "," : ", ";
        var trailingComma = wrap && args.size() > 1;
        for( int i = 0; i < args.size(); i++ ) {
            var arg = args.get(i);
            if( wrap ) {
                appendNewLine();
                appendLeadingComments(arg);
                appendIndent();
            }
            if( arg instanceof Expr.NamedArg na ) {
                visitMemberName(na.name().span(), na.name().text());
                append(": ");
                visit(na.value());
            }
            else {
                visitMapEntry((Expr.MapEntry) arg);
            }
            if( trailingComma || i + 1 < args.size() )
                append(comma);
            if( wrap )
                appendTrailingComment(arg);
        }
    }

    private void visitMemberName(Span span, String text) {
        if( layout.isQuoted(span) )
            visitString(span);
        else
            append(text);
    }

    private void visitBinary(Expr.Binary node) {
        visit(node.left());
        if( node.op() == Expr.BinaryOp.RANGE || node.op() == Expr.BinaryOp.RANGE_EXCLUSIVE ) {
            append(node.op().text);
        }
        else {
            append(' ');
            append(node.op().text);
            append(' ');
        }
        visit(node.right());
    }

    private void visitTernary(Expr.Ternary node) {
        if( shouldWrapExpression(node) ) {
            visit(node.cond());
            incIndent();
            appendNewLine();
            appendIndent();
            append("? ");
            visit(node.then());
            appendNewLine();
            appendIndent();
            append(": ");
            visit(node.orElse());
            decIndent();
        }
        else {
            visit(node.cond());
            append(" ? ");
            visit(node.then());
            append(" : ");
            visit(node.orElse());
        }
    }

    private void visitUnary(Expr.Unary node) {
        append(node.op().text);
        visit(node.operand());
    }

    private void visitClosure(Expr.Closure node) {
        append('{');
        if( !node.params().isEmpty() ) {
            append(' ');
            visitParameters(node.params());
            append(" ->");
        }
        var stmts = node.body().stmts();
        var dangling = dangling(node);
        var inlineDangling = !dangling.isEmpty() && dangling.stream().allMatch(c -> c.text().startsWith("/*") && c.text().indexOf('\n') < 0);
        var hasComments = !dangling.isEmpty();
        if( stmts.isEmpty() && (dangling.isEmpty() || inlineDangling) ) {
            for( var comment : dangling ) {
                comments.markEmitted(comment);
                append(' ');
                append(comment.text());
            }
            append(" }");
        }
        else if( stmts.size() == 1 && isExpressionStatement((Stmt) unlabel(stmts.get(0))) && !shouldWrapExpression(node) && !hasComments && !hasComments(unlabel(stmts.get(0))) ) {
            append(' ');
            visitStatementLabels(stmts.get(0));
            var stmt = (Stmt) unlabel(stmts.get(0));
            if( stmt instanceof Stmt.ExprStmt es )
                visit(es.expr());
            else
                visitStatementExpression(stmt);
            append(" }");
        }
        else {
            appendNewLine();
            incIndent();
            visitBlock(node.body());
            appendDanglingComments(node);
            decIndent();
            appendIndent();
            append('}');
        }
    }

    void visitParameters(List<Param> params) {
        for( int i = 0; i < params.size(); i++ ) {
            var param = params.get(i);
            append(param.name().text());
            if( !config && hasType(param) ) {
                append(": ");
                visitTypeAnnotation(param);
            }
            if( param.value() != null ) {
                append(" = ");
                visit(param.value());
            }
            if( i + 1 < params.size() )
                append(", ");
        }
    }

    private void visitList(Expr.ListLit node) {
        var wrap = layout.hasTrailingComma(node.elements()) || hasComments(node, node.elements());
        append('[');
        if( wrap )
            incIndent();
        visitPositionalArgs(node.elements(), wrap);
        if( wrap ) {
            appendNewLine();
            appendDanglingComments(node);
            decIndent();
            appendIndent();
        }
        append(']');
    }

    private void visitMap(Expr.MapLit node) {
        if( node.entries().isEmpty() ) {
            append("[:]");
            return;
        }
        var wrap = layout.hasTrailingComma(node.entries()) || hasEntryComments(node, node.entries());
        append('[');
        if( wrap )
            incIndent();
        visitNamedArgs(node.entries(), wrap);
        if( wrap ) {
            appendNewLine();
            appendDanglingComments(node);
            decIndent();
            appendIndent();
        }
        append(']');
    }

    private void visitMapEntry(Expr.MapEntry node) {
        var key = node.key();
        // a bare key is a name
        if( key instanceof Expr.StrLit sl && !layout.isQuoted(sl.span()) )
            append(sl.value());
        else
            visit(key);
        append(": ");
        visit(node.value());
    }

    private void visitProperty(Expr.Property node) {
        visit(node.receiver());
        append(node.access().text);
        visitMemberName(node.name().span(), node.name().text());
    }

    private void visitIndex(Expr.Index node) {
        visit(node.receiver());
        append('[');
        visit(node.index());
        append(']');
    }

    private void visitCast(Expr.Cast node) {
        visit(node.expr());
        append(" as ");
        visitType(node.type());
    }

    private void visitInstanceOf(Expr.InstanceOf node) {
        visit(node.expr());
        append(node.negated() ? " !instanceof " : " instanceof ");
        visitType(node.type());
    }

    private void visitNew(Expr.New node) {
        append("new ");
        visitType(node.type());
        append('(');
        var callArgs = CallArgs.of(node.args(), null);
        var positional = new ArrayList<>(callArgs.positional());
        if( callArgs.closure() != null )
            positional.add(callArgs.closure());
        visitArguments(positional, callArgs.named(), false);
        append(')');
    }

    private void visitIdent(Expr.Ident node) {
        var className = className(node);
        append(className != null ? className : node.name());
    }

    private void visitString(Span span) {
        var text = layout.text(span);
        append(isTripleQuoted(text) ? reindentString(text) : text);
    }

    private void visitInterpString(Expr.InterpStr node) {
        // see also: GStringUtil.writeToImpl()
        var quoteChar = layout.text.startsWith(TDQ_STR, node.span().start()) ? TDQ_STR : DQ_STR;
        var tripleQuoted = TDQ_STR.equals(quoteChar);
        append(quoteChar);
        for( var part : node.parts() ) {
            if( part instanceof Expr.Text t ) {
                var text = layout.text(t.span());
                append(tripleQuoted ? reindentString(text) : text);
            }
            else if( part instanceof Expr.Interp i ) {
                append("${");
                visit(i.expr());
                append('}');
            }
        }
        append(quoteChar);
    }

    /// TYPES

    /**
     * Whether a declared name has a type annotation that is printed: a
     * Groovy-style type is printed unless it is {@code Object} or an array,
     * and {@code Object} is the same as no type.
     */
    boolean hasType(Param p) {
        return hasType(p.type(), p.legacyType());
    }

    boolean hasType(TypeRef type, boolean legacy) {
        if( type == null )
            return false;
        if( legacy ) {
            var text = legacyText(type);
            return !"Object".equals(text) && text.indexOf('[') == -1;
        }
        return !(type instanceof TypeRef.Named named && isObject(named));
    }

    private boolean isObject(TypeRef.Named type) {
        var resolved = resolution != null ? resolution.typeRefs().get(type) : null;
        if( resolved != null )
            return resolved == Type.OBJECT;
        var name = type.name().text();
        return "Object".equals(name) || "java.lang.Object".equals(name);
    }

    void visitTypeAnnotation(Param p) {
        visitTypeAnnotation(p.type(), p.legacyType());
    }

    void visitTypeAnnotation(TypeRef type, boolean legacy) {
        if( legacy )
            append(legacyText(type));
        else
            visitType(type);
    }

    /**
     * The text of a Groovy-style type annotation, without whitespace.
     */
    private String legacyText(TypeRef type) {
        return layout.text(type.span()).replaceAll("\\s+", "");
    }

    /**
     * Print a type. A standard type or Java class referenced by its simple
     * name is shown as its canonical Nextflow type (e.g. {@code ArrayList}
     * is a {@code List}), a qualified name as written.
     */
    void visitType(TypeRef type) {
        if( type instanceof TypeRef.Named named ) {
            var resolved = resolution != null ? resolution.typeRefs().get(named) : null;
            if( !named.name().text().contains(".") && resolved instanceof Type.FunctionType ft ) {
                append(ft.display());
                return;
            }
            append(typeName(named, resolved));
            if( !named.args().isEmpty() ) {
                append('<');
                for( int i = 0; i < named.args().size(); i++ ) {
                    if( i > 0 )
                        append(", ");
                    visitType(named.args().get(i));
                }
                append('>');
            }
            if( named.nullable() && !config )
                append('?');
        }
        else if( type instanceof TypeRef.Array array ) {
            visitType(array.element());
        }
        else {
            append("?");
        }
    }

    private static String typeName(TypeRef.Named type, Type resolved) {
        var name = type.name().text();
        if( name.contains(".") )
            return name;
        if( resolved == Type.OBJECT )
            return "?";
        if( resolved instanceof Type.ClassType ct && ct.decl().javaClass() != null )
            return className(ct.decl().javaClass());
        return type.typeName();
    }

    private static String className(Class<?> c) {
        var name = Stdlib.normalize(c).getSimpleName();
        return "Object".equals(name) ? "?" : name;
    }

    /**
     * The name of a class referenced by a name in an expression, as
     * {@link #typeName} shows it, or null if the name is not a class.
     */
    private String className(Expr.Ident node) {
        if( resolution == null )
            return null;
        var symbol = resolution.refs().get(node);
        if( symbol instanceof Symbol.Builtin b && b.type() != null && b.type().javaClass() != null )
            return className(b.type().javaClass());
        return null;
    }

    /**
     * Whether an expression is a namespace, such as {@code channel}.
     */
    private boolean isNamespace(Expr expr) {
        if( resolution == null || !(expr instanceof Expr.Ident) )
            return false;
        var symbol = resolution.refs().get(expr);
        return symbol instanceof Symbol.Builtin b
            && b.isConstant()
            && b.property().type() instanceof Type.ClassType ct
            && ct.decl().kind() == TypeDecl.Kind.NAMESPACE;
    }

    /// HELPERS

    private boolean hasComments(Object container, List<? extends Expr> args) {
        if( !dangling(container).isEmpty() )
            return true;
        for( var arg : args ) {
            if( hasComments(unparen(arg)) )
                return true;
        }
        return false;
    }

    private boolean hasEntryComments(Object container, List<? extends Node> entries) {
        if( !dangling(container).isEmpty() )
            return true;
        for( var entry : entries ) {
            if( hasComments(entry) )
                return true;
        }
        return false;
    }

    /**
     * Whether any link of a method chain carries a comment.
     */
    private boolean hasChainComments(Expr node) {
        var expr = node;
        while( isLink(expr) ) {
            var receiver = unparen(receiver(expr));
            if( !leading(expr).isEmpty() || !trailing(receiver).isEmpty() )
                return true;
            expr = receiver;
        }
        return false;
    }

    private static boolean isTripleQuoted(String text) {
        return text.startsWith(TDQ_STR) || text.startsWith(TSQ_STR);
    }

    private boolean shouldWrapExpression(Expr node) {
        return layout.isMultiLine(layout.span(node));
    }

    /**
     * Whether to put each argument of a call on a line of its own: if the
     * arguments end with a comma, or they end on a later line than the method
     * name. The {@code call} method of a call of a value has no name, so its
     * arguments are always wrapped.
     */
    private boolean shouldWrapMethodCall(Span nameSpan, List<Arg> args) {
        if( layout.hasTrailingComma(args) )
            return true;
        var span = layout.span(args);
        return span != null && (nameSpan == null || layout.line(nameSpan.start()) < layout.line(span.end()));
    }

    private boolean shouldWrapMethodChain(Expr node) {
        if( currentRootExpr != node )
            return false;
        // a comment between two links can only be emitted by wrapping
        if( hasChainComments(node) )
            return true;
        if( !shouldWrapExpression(node) )
            return false;

        var root = node;
        int depth = 0;
        while( isLink(root) ) {
            root = unparen(receiver(root));
            depth += 1;
        }

        return shouldWrapExpression(root)
            ? false
            : depth >= 2;
    }

    private static final String TDQ_STR = "\"\"\"";
    private static final String TSQ_STR = "'''";
    private static final String DQ_STR = "\"";

}
