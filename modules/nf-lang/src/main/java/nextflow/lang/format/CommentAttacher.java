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
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import nextflow.lang.ast.Arg;
import nextflow.lang.ast.Block;
import nextflow.lang.ast.ConfigFile;
import nextflow.lang.ast.ConfigStmt;
import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Directive;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.ScriptFile;
import nextflow.lang.ast.Section;
import nextflow.lang.ast.Stmt;
import nextflow.lang.format.Comments.Comment;
import nextflow.lang.source.Span;

import static nextflow.lang.format.Layout.unparen;

/**
 * Attach every comment in a source file to a node, so that the formatter
 * can print it back out.
 *
 * The tree is organized into containers -- constructs that are printed with
 * a set of braces or brackets. Each container owns the nodes that can carry
 * a comment directly (its slots). A comment is resolved against the
 * innermost container that contains it:
 *
 * - end-of-line comment after a slot -> trailing on that slot
 * - inside the extent of a slot -> hoisted to leading on that slot
 * - before a slot -> leading on that slot
 * - otherwise -> dangling on the container itself
 *
 * The final rule is the reason no comment can be lost: every comment is
 * inside some container, and the file itself is a container.
 *
 * Comments are keyed by node identity. An expression is keyed by the node
 * inside its parentheses. A few constructs that are not nodes have a key of
 * their own: a directive as a call ({@link #callKey}).
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
final class CommentAttacher {

    private final Layout layout;

    private final Map<Object,List<Comment>> leading = new IdentityHashMap<>();
    private final Map<Object,List<Comment>> trailing = new IdentityHashMap<>();
    private final Map<Object,List<Comment>> dangling = new IdentityHashMap<>();

    private final Map<Object,Object> callKeys = new IdentityHashMap<>();

    private final Set<Comment> emitted = Collections.newSetFromMap(new IdentityHashMap<>());

    private CommentAttacher(Layout layout) {
        this.layout = layout;
    }

    /** No comments, for printing a part of a file. */
    static CommentAttacher none(Layout layout) {
        return new CommentAttacher(layout);
    }

    static CommentAttacher of(ScriptFile file, Layout layout) {
        var result = new CommentAttacher(layout);
        if( !layout.comments.comments().isEmpty() ) {
            var root = new Container(file, Integer.MIN_VALUE, Integer.MAX_VALUE, false);
            result.script(file, root);
            result.attachAll(root);
        }
        return result;
    }

    static CommentAttacher of(ConfigFile file, Layout layout) {
        var result = new CommentAttacher(layout);
        if( !layout.comments.comments().isEmpty() ) {
            var root = new Container(file, Integer.MIN_VALUE, Integer.MAX_VALUE, false);
            result.configStatements(file.stmts(), root);
            result.attachAll(root);
        }
        return result;
    }

    /**
     * The key of a directive (or a {@code stage:} call) as a call, which owns
     * the comments of its arguments, as opposed to the directive as a
     * statement.
     */
    Object callKey(Node directive) {
        return callKeys.computeIfAbsent(directive, k -> new Object());
    }

    List<Comment> leading(Object key) {
        return get(leading, key);
    }

    List<Comment> trailing(Object key) {
        return get(trailing, key);
    }

    List<Comment> dangling(Object key) {
        return get(dangling, key);
    }

    boolean hasComments(Object key) {
        return !leading(key).isEmpty() || !trailing(key).isEmpty() || !dangling(key).isEmpty();
    }

    void markEmitted(Comment comment) {
        emitted.add(comment);
    }

    /**
     * The comments that were never printed. Always empty, unless the
     * formatter has a bug that would delete source.
     */
    List<Comment> missingComments() {
        return layout.comments.comments().stream()
            .filter(c -> !emitted.contains(c))
            .toList();
    }

    private static List<Comment> get(Map<Object,List<Comment>> map, Object key) {
        if( key == null )
            return Collections.emptyList();
        var result = map.get(key);
        return result != null ? result : Collections.emptyList();
    }

    private static void add(Map<Object,List<Comment>> map, Object key, Comment comment) {
        map.computeIfAbsent(key, k -> new ArrayList<>()).add(comment);
    }

    /// ATTACHMENT

    private void attachAll(Container root) {
        for( var comment : layout.comments.comments() )
            attach(comment, root);
    }

    private void attach(Comment comment, Container container) {
        for( var nested : container.nested ) {
            if( nested.contains(comment) ) {
                attach(comment, nested);
                return;
            }
        }

        Slot preceding = null;
        Slot following = null;
        Slot enclosing = null;
        for( var child : container.children ) {
            if( child.end <= comment.start() ) {
                if( preceding == null || child.end >= preceding.end )
                    preceding = child;
            }
            else if( child.start >= comment.end() ) {
                if( following == null || child.start < following.start )
                    following = child;
            }
            else if( child.start <= comment.start() && comment.end() <= child.end ) {
                // innermost enclosing child
                if( enclosing == null || child.start >= enclosing.start )
                    enclosing = child;
            }
        }

        if( !comment.ownLine() && preceding != null && preceding.lastLine == comment.line() ) {
            add(trailing, preceding.key, comment);
        }
        else if( !comment.ownLine() && enclosing != null && enclosing.trailing != null
                && enclosing.trailingLastLine == comment.line() ) {
            add(trailing, enclosing.trailing, comment);
        }
        else if( enclosing != null ) {
            add(leading, enclosing.key, comment);
        }
        else if( following != null ) {
            add(leading, following.key, comment);
        }
        else if( !comment.ownLine() && preceding != null ) {
            add(trailing, preceding.key, comment);
        }
        else if( container.hoist ) {
            add(leading, container.key, comment);
        }
        else {
            add(dangling, container.key, comment);
        }
    }

    /**
     * A child of a container: a node together with the source range in which
     * a comment belongs to it. The range is usually the node's own extent,
     * but for a method-chain link it is the gap between the receiver and the
     * method name, where the formatter can break the line.
     *
     * @param lastLine the last line of the node
     * @param trailing the node that an end-of-line comment in the range trails,
     *     i.e. the receiver of a chain link
     */
    private record Slot(Object key, int start, int end, int lastLine, Object trailing, int trailingLastLine) {}

    /**
     * A construct that can own comments which belong to no slot.
     */
    private static class Container {
        final Object key;
        final int start;
        final int end;
        /** emit leftover comments as leading on the node instead of dangling */
        final boolean hoist;
        final List<Slot> children = new ArrayList<>();
        final List<Container> nested = new ArrayList<>();

        Container(Object key, int start, int end, boolean hoist) {
            this.key = key;
            this.start = start;
            this.end = end;
            this.hoist = hoist;
        }

        boolean contains(Comment comment) {
            return start <= comment.start() && comment.end() <= end;
        }
    }

    private Container container(Object key, Span span, Container parent) {
        return container(key, span.start(), span.end(), parent, false);
    }

    private Container container(Object key, int start, int end, Container parent, boolean hoist) {
        var result = new Container(key, start, end, hoist);
        parent.nested.add(result);
        return result;
    }

    private void addChild(Container container, Object key, Span span) {
        if( span != null )
            container.children.add(new Slot(key, span.start(), span.end(), layout.line(span.end()), null, 0));
    }

    private void addChild(Container container, Object key, int start, int end, int lastLine, Object trailing, int trailingLastLine) {
        if( start < end )
            container.children.add(new Slot(key, start, end, lastLine, trailing, trailingLastLine));
    }

    /// SCRIPT DECLARATIONS

    private void script(ScriptFile file, Container root) {
        var snippet = isSnippet(file);
        for( var decl : file.decls() ) {
            // statements mixed with declarations are not printed
            if( decl instanceof Decl.Snippet s ) {
                if( snippet )
                    statements(s.body().stmts(), root);
                continue;
            }
            if( decl instanceof Decl.Error )
                continue;
            addChild(root, decl, decl.span());
            declaration(decl, root);
        }
    }

    /**
     * Whether a script is a code snippet: statements without declarations.
     */
    static boolean isSnippet(ScriptFile file) {
        var decls = file.decls();
        return !decls.isEmpty() && decls.stream().allMatch(d -> d instanceof Decl.Snippet || d instanceof Decl.Error);
    }

    private void declaration(Decl decl, Container parent) {
        // TODO(java21): pattern switch
        if( decl instanceof Decl.EnumType d ) {
            var container = container(d, d.span(), parent);
            for( var constant : d.constants() )
                addChild(container, constant, constant.span());
        }
        else if( decl instanceof Decl.Agent d ) {
            var container = container(d, d.span(), parent);
            statements(d.directives(), container);
            if( d.input() != null ) {
                for( var input : d.input().inputs() )
                    addChild(container, input, input.span());
            }
            if( d.output() != null )
                statements(outputItems(d.output()), container);
            if( d.prompt() != null )
                statements(d.prompt().body().stmts(), container);
        }
        else if( decl instanceof Decl.Function d ) {
            statements(d.body().stmts(), container(d, d.span(), parent));
        }
        else if( decl instanceof Decl.Output d ) {
            var container = container(d, d.span(), parent);
            for( var output : d.outputs() ) {
                addChild(container, output, output.span());
                statements(output.body().stmts(), container(output, output.span(), container));
            }
        }
        else if( decl instanceof Decl.Params d ) {
            var container = container(d, d.span(), parent);
            for( var param : d.params() )
                addChild(container, param, param.span());
        }
        else if( decl instanceof Decl.Process d ) {
            var container = container(d, d.span(), parent);
            statements(d.directives(), container);
            if( d.input() instanceof Section.LegacyInput s )
                statements(s.inputs(), container);
            if( d.input() instanceof Section.Input s ) {
                for( var input : s.inputs() )
                    addChild(container, input, input.span());
            }
            if( d.stage() != null )
                statements(d.stage().calls(), container);
            if( d.output() != null )
                statements(outputItems(d.output()), container);
            if( d.topic() != null )
                statements(d.topic().topics(), container);
            if( d.when() != null )
                statements(List.of(d.when()), container);
            if( d.body() != null )
                statements(d.body().body().stmts(), container);
            if( d.stub() != null )
                statements(d.stub().body().stmts(), container);
        }
        else if( decl instanceof Decl.RecordType d ) {
            var container = container(d, d.span(), parent);
            for( var field : d.fields() )
                addChild(container, field, field.span());
        }
        else if( decl instanceof Decl.Workflow d ) {
            var container = container(d, d.span(), parent);
            if( d.take() != null ) {
                for( var take : d.take().params() )
                    addChild(container, take, take.span());
            }
            statements(d.main().body().stmts(), container);
            if( d.emit() != null )
                statements(emitItems(d.emit()), container);
        }
        else if( decl instanceof Decl.UnnamedWorkflow d ) {
            var container = container(d, d.span(), parent);
            statements(d.main().body().stmts(), container);
            if( d.publish() != null )
                statements(d.publish().outputs(), container);
            if( d.onComplete() != null )
                statements(d.onComplete().body().stmts(), container);
            if( d.onError() != null )
                statements(d.onError().body().stmts(), container);
        }
    }

    /**
     * The statements of a process or agent {@code output:} section: one
     * per named output, or the section itself for a single value.
     */
    static List<? extends Node> outputItems(Section.Output output) {
        // TODO(java21): pattern switch
        if( output instanceof Section.OutputNamed s )
            return s.outputs();
        if( output instanceof Section.OutputValue s )
            return List.of(s);
        if( output instanceof Section.OutputLegacy s )
            return s.outputs();
        return List.of();
    }

    static List<? extends Node> emitItems(Section.Emit emit) {
        if( emit instanceof Section.EmitNamed s )
            return s.outputs();
        return List.of(emit);
    }

    /// STATEMENTS

    /**
     * Add each statement of a list to a container. A statement is a
     * {@link Stmt}, a directive, a named output, a single output value, a
     * {@code stage:} call, or a {@code topic:} statement.
     */
    private void statements(List<? extends Node> items, Container container) {
        for( var item : items ) {
            var node = item instanceof Stmt s ? unlabel(s) : item;
            addChild(container, node, statementSpan(item));
            statement(node, container);
        }
    }

    static Node unlabel(Stmt stmt) {
        while( stmt instanceof Stmt.Labeled l )
            stmt = l.stmt();
        return stmt;
    }

    Span statementSpan(Node item) {
        if( item instanceof Stmt s )
            return Layout.span(s);
        if( item instanceof Section.EmitValue s )
            return s.value().span();
        if( item instanceof Section.OutputValue s )
            return s.value().span();
        if( item instanceof Section.When s )
            return layout.span(s.condition());
        return item.span();
    }

    private void statement(Node node, Container parent) {
        if( node instanceof Stmt.If s ) {
            ifElse(s, parent);
        }
        else if( node instanceof Stmt.Try s ) {
            tryCatch(s, parent);
        }
        else {
            var chain = chainRoot(node);
            var container = parent;
            if( chain != null ) {
                var span = statementSpan(node);
                container = container(node, span.start(), span.end(), parent, true);
                chainSlots(chain, container);
            }
            new ExpressionWalker(container).statement(node);
        }
    }

    private void ifElse(Stmt.If s, Container parent) {
        var then = s.then();
        var orElse = s.orElse();
        var elseSpan = orElse instanceof Stmt.If i ? i.span() : orElse instanceof Block b ? blockSpan(b) : null;
        var boundary = elseSpan != null
            ? boundary(then, elseSpan.start())
            : s.span().end();
        var thenContainer = container(then, s.span().start(), boundary, parent, false);
        statements(then.stmts(), thenContainer);
        new ExpressionWalker(thenContainer).expr(s.cond());
        if( elseSpan != null ) {
            // the `else` keyword divides the branches: a comment before it
            // leads the branch it introduces, a comment after it belongs to
            // that branch's body
            var elseOffset = layout.elseOffset(s);
            addChild(parent, orElse, boundary, elseOffset, layout.line(elseSpan.end()), null, 0);
            if( orElse instanceof Stmt.If i )
                statement(i, parent);
            else
                statements(((Block) orElse).stmts(), container(orElse, elseOffset, s.span().end(), parent, false));
        }
    }

    private void tryCatch(Stmt.Try s, Container parent) {
        var catches = s.catches();
        var body = s.body();
        var boundary = !catches.isEmpty()
            ? boundary(body, catches.get(0).span().start())
            : s.span().end();
        statements(body.stmts(), container(body, s.span().start(), boundary, parent, false));
        for( int i = 0; i < catches.size(); i++ ) {
            var clause = catches.get(i);
            var end = i + 1 < catches.size()
                ? catches.get(i + 1).span().start()
                : s.span().end();
            statements(clause.body().stmts(), container(clause.body(), clause.span().start(), end, parent, false));
        }
    }

    /**
     * The span of a block, including its braces.
     */
    private Span blockSpan(Block block) {
        return layout.isBraced(block) ? block.span() : layout.span(block);
    }

    /**
     * Where a block ends and the next one begins. The braces and keywords
     * between them are not in the tree, so the split is made at the end of
     * the line that closes the first block: an end-of-line comment stays with
     * the block it follows, an own-line comment leads the next block.
     */
    private int boundary(Block block, int next) {
        var span = layout.span(block);
        if( span == null )
            return next;
        var line = layout.line(span.end()) + 1;
        var lineStart = line <= layout.source.lineCount() ? layout.source.lineStart(line) : Integer.MAX_VALUE;
        return Math.min(lineStart, next);
    }

    /**
     * The root method chain of a statement, if the formatter is able to wrap
     * it: only a chain at the root of a statement or assignment value is
     * wrapped, and only when it has at least two links.
     */
    static Expr chainRoot(Node node) {
        var root = unparen(rootExpr(node));
        if( !(root instanceof Expr.Call || root instanceof Expr.Invoke) )
            return null;
        var expr = root;
        int depth = 0;
        while( isLink(expr) ) {
            expr = unparen(receiver(expr));
            depth++;
        }
        return depth >= 2 ? root : null;
    }

    /**
     * The expression of a statement whose method chain can be wrapped: the
     * expression of an expression statement or return, or the value of an
     * assignment or declaration.
     */
    static Expr rootExpr(Node node) {
        // TODO(java21): pattern switch
        if( node instanceof Stmt.ExprStmt s )
            return s.expr();
        if( node instanceof Stmt.Assign s )
            return s.value();
        if( node instanceof Stmt.VarDecl s )
            return s.init();
        if( node instanceof Stmt.MultiAssign s )
            return s.value();
        if( node instanceof Stmt.Return s )
            return s.value();
        if( node instanceof Param p )
            return isBareOutput(p) ? null : p.value();
        if( node instanceof Section.EmitValue s )
            return s.value();
        if( node instanceof Section.OutputValue s )
            return s.value();
        return null;
    }

    /**
     * Whether a named output is a bare name, i.e. its value is its name.
     */
    static boolean isBareOutput(Param p) {
        return p.value() instanceof Expr.Ident i && i.span().equals(p.name().span());
    }

    /**
     * Whether an expression is a link of a method chain, i.e. a call with a
     * receiver.
     */
    static boolean isLink(Expr expr) {
        return expr instanceof Expr.Call c ? c.receiver() != null : isCallMethod(expr);
    }

    /**
     * Whether an expression is a call of a value, {@code f(x)(y)}, which is a
     * call of its {@code call} method, {@code f(x).call(y)}. A string is a
     * method name, {@code "m"()}.
     */
    static boolean isCallMethod(Expr expr) {
        return expr instanceof Expr.Invoke i && !(i.target() instanceof Expr.StrLit);
    }

    /**
     * The receiver of a link of a method chain.
     */
    static Expr receiver(Expr link) {
        return link instanceof Expr.Call c ? c.receiver() : ((Expr.Invoke) link).target();
    }

    /**
     * Register a slot for each link of a method chain: the gap between the
     * end of the receiver and the start of the method name, which is where
     * the formatter breaks the line when the chain is wrapped. A comment
     * there leads the link, or trails the receiver if it is on the same line.
     */
    private void chainSlots(Expr root, Container container) {
        var expr = root;
        while( isLink(expr) ) {
            var receiver = unparen(receiver(expr));
            // the `call` method of a call of a value has no name to break before
            if( expr instanceof Expr.Call call ) {
                var receiverEnd = layout.span(receiver).end();
                var receiverLastLine = layout.line(receiverEnd);
                addChild(container, call, receiverEnd, call.name().span().start(), layout.line(layout.span(call).end()), receiver, receiverLastLine);
            }
            expr = receiver;
        }
    }

    /// EXPRESSIONS

    /**
     * The arguments of a call, split as the formatter prints them: the
     * arguments in parentheses, and a closure printed after them.
     *
     * @param named the named arguments
     * @param positional the positional arguments in parentheses
     * @param closure the last closure argument, or null
     */
    record CallArgs(List<Expr.NamedArg> named, List<Expr> positional, Expr closure) {

        /**
         * Split call arguments. The last closure argument -- the trailing
         * closure, or else the last positional argument if it is a closure --
         * is printed after the parentheses.
         *
         * @param args
         * @param trailing the trailing closure, or null
         */
        static CallArgs of(List<Arg> args, Expr trailing) {
            var named = new ArrayList<Expr.NamedArg>();
            var positional = new ArrayList<Expr>();
            for( var arg : args ) {
                if( arg instanceof Expr.NamedArg na )
                    named.add(na);
                else
                    positional.add((Expr) arg);
            }
            Expr closure = trailing;
            if( closure == null && !positional.isEmpty() && unparen(positional.get(positional.size() - 1)) instanceof Expr.Closure )
                closure = positional.remove(positional.size() - 1);
            return new CallArgs(named, positional, closure);
        }

        boolean isEmpty() {
            return named.isEmpty() && positional.isEmpty();
        }
    }

    /**
     * Walk an expression tree, creating a container for each construct
     * that is printed with its own set of brackets.
     */
    private class ExpressionWalker {

        private Container current;

        ExpressionWalker(Container current) {
            this.current = current;
        }

        void statement(Node node) {
            // TODO(java21): pattern switch
            if( node instanceof Stmt.ExprStmt s ) {
                expr(s.expr());
            }
            else if( node instanceof Stmt.Assign s ) {
                expr(s.target());
                expr(s.value());
            }
            else if( node instanceof Stmt.VarDecl s ) {
                if( s.init() != null )
                    expr(s.init());
            }
            else if( node instanceof Stmt.MultiAssign s ) {
                expr(s.value());
            }
            else if( node instanceof Stmt.Return s ) {
                if( s.value() != null )
                    expr(s.value());
            }
            else if( node instanceof Stmt.Assert s ) {
                expr(s.cond());
                if( s.message() != null )
                    expr(s.message());
            }
            else if( node instanceof Stmt.Throw s ) {
                expr(s.value());
            }
            else if( node instanceof Directive d ) {
                call(callKey(d), d.span(), null, d.args(), null);
            }
            else if( node instanceof Expr.Call c ) {
                // a `stage:` call, as a directive
                var args = new ArrayList<Arg>(c.args());
                if( c.trailing() != null )
                    args.add(c.trailing());
                call(callKey(c), c.span(), null, args, null);
            }
            else if( node instanceof Param p ) {
                if( !isBareOutput(p) && p.value() != null )
                    expr(p.value());
            }
            else if( node instanceof Section.EmitValue s ) {
                expr(s.value());
            }
            else if( node instanceof Section.OutputValue s ) {
                expr(s.value());
            }
            else if( node instanceof Section.When s ) {
                expr(s.condition());
            }
            else if( node instanceof Expr e ) {
                expr(e);
            }
        }

        void expr(Expr outer) {
            var node = unparen(outer);
            // TODO(java21): pattern switch
            if( node instanceof Expr.Closure e ) {
                var prev = current;
                current = container(e, layout.span(e), prev);
                statements(e.body().stmts(), current);
                current = prev;
            }
            else if( node instanceof Expr.ListLit e ) {
                var prev = current;
                current = container(e, layout.span(e), prev);
                for( var element : e.elements() ) {
                    addChild(current, unparen(element), layout.span(element));
                    expr(element);
                }
                current = prev;
            }
            else if( node instanceof Expr.MapLit e ) {
                var prev = current;
                current = container(e, layout.span(e), prev);
                for( var entry : e.entries() ) {
                    addChild(current, entry, entry.span());
                    expr(entry.value());
                }
                current = prev;
            }
            else if( node instanceof Expr.Call e ) {
                var args = CallArgs.of(e.args(), e.trailing());
                var from = e.receiver() != null ? e.name().span().start() : layout.span(e).start();
                call(e, new Span(from, layout.span(e).end()), e.receiver(), args);
            }
            else if( node instanceof Expr.Invoke e ) {
                var args = CallArgs.of(e.args(), null);
                call(e, layout.span(e), e.target(), args);
            }
            else if( node instanceof Expr.New e ) {
                for( var arg : e.args() ) {
                    if( arg instanceof Expr.NamedArg na ) {
                        addChild(current, na, na.span());
                        expr(na.value());
                    }
                }
                for( var arg : e.args() ) {
                    if( arg instanceof Expr ex )
                        expr(ex);
                }
            }
            else if( node instanceof Expr.Binary e ) {
                expr(e.left());
                expr(e.right());
            }
            else if( node instanceof Expr.Unary e ) {
                expr(e.operand());
            }
            else if( node instanceof Expr.Ternary e ) {
                expr(e.cond());
                expr(e.then());
                expr(e.orElse());
            }
            else if( node instanceof Expr.Cast e ) {
                expr(e.expr());
            }
            else if( node instanceof Expr.InstanceOf e ) {
                expr(e.expr());
            }
            else if( node instanceof Expr.Index e ) {
                expr(e.receiver());
                expr(e.index());
            }
            else if( node instanceof Expr.Property e ) {
                expr(e.receiver());
            }
            else if( node instanceof Expr.InterpStr e ) {
                for( var part : e.parts() ) {
                    if( part instanceof Expr.Interp i )
                        expr(i.expr());
                }
            }
        }

        private void call(Object key, Span span, Expr receiver, List<Arg> args, Expr trailing) {
            call(key, span, receiver, CallArgs.of(args, trailing));
        }

        /**
         * A call has a container for the arguments in parentheses, which
         * begins at the method name: the receiver has its own containers,
         * and the gap before the method name belongs to the method chain.
         */
        private void call(Object key, Span span, Expr receiver, CallArgs args) {
            if( receiver != null )
                expr(receiver);
            var prev = current;
            if( !args.isEmpty() )
                current = container(key, span.start(), span.end(), prev, false);
            for( var na : args.named() ) {
                addChild(current, na, na.span());
                expr(na.value());
            }
            for( var arg : args.positional() ) {
                addChild(current, unparen(arg), layout.span(arg));
                expr(arg);
            }
            if( args.closure() != null )
                expr(args.closure());
            current = prev;
        }
    }

    /// CONFIG STATEMENTS

    private void configStatements(List<ConfigStmt> stmts, Container parent) {
        for( var stmt : stmts ) {
            if( stmt instanceof ConfigStmt.Error )
                continue;
            addChild(parent, stmt, stmt.span());
            // TODO(java21): pattern switch
            if( stmt instanceof ConfigStmt.Plugins s ) {
                var container = container(s, s.span(), parent);
                for( var plugin : s.body() )
                    addChild(container, plugin, plugin.span());
            }
            else if( stmt instanceof ConfigStmt.Assign s ) {
                new ExpressionWalker(parent).expr(s.value());
            }
            else if( stmt instanceof ConfigStmt.Scope s ) {
                configStatements(s.body(), container(s, s.span(), parent));
            }
            else if( stmt instanceof ConfigStmt.Selector s ) {
                configStatements(s.body(), container(s, s.span(), parent));
            }
            else if( stmt instanceof ConfigStmt.Include s ) {
                new ExpressionWalker(parent).expr(s.path());
            }
        }
    }

}
