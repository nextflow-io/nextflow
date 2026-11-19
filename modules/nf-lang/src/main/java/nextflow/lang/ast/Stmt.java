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
package nextflow.lang.ast;

import java.util.List;
import nextflow.lang.source.Span;

/**
 * A statement of a script.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public sealed interface Stmt extends Node {

    /**
     * {@code def x: T = init} or {@code def (a, b) = init}. Each name is a
     * {@link Param} with an optional type and no value. {@code tuple} is true
     * for the parenthesized form, even with one name. {@code init} is null
     * for {@code def x} without a value, which starts as {@code null}. The
     * Groovy-style {@code [def] Type x = init} of an untyped script has one
     * name with a {@link Param#legacyType()}; {@code def} was written if the
     * span starts before the type.
     */
    record VarDecl(int id, Span span, List<Param> names, boolean tuple, Expr init) implements Stmt {
        public VarDecl { names = List.copyOf(names); }
    }

    /** {@code target op value}. The target is an Ident, Property, or Index. */
    record Assign(int id, Span span, Expr target, AssignOp op, Expr value) implements Stmt {}

    /**
     * {@code orElse} is null, a {@link Block}, or an {@link If} for
     * {@code else if}.
     */
    record If(int id, Span span, Expr cond, Block then, ElseBranch orElse) implements Stmt, ElseBranch {}

    sealed interface ElseBranch extends Node permits If, Block {}

    /**
     * {@code (a, b) = value}: a tuple assignment. Each target is a name, which
     * is declared by the assignment if it is not declared yet, as in
     * {@code x = v}.
     */
    record MultiAssign(int id, Span span, List<Expr.Ident> targets, Expr value) implements Stmt {
        public MultiAssign { targets = List.copyOf(targets); }
    }

    /**
     * {@code label: stmt}, a statement label in a trailing closure, as in
     * {@code branch { small: v < 10 }}. The statement may be labeled too.
     */
    record Labeled(int id, Span span, Name label, Stmt stmt) implements Stmt {}

    /** {@code value} is null for a bare {@code return}. */
    record Return(int id, Span span, Expr value) implements Stmt {}

    record ExprStmt(int id, Span span, Expr expr) implements Stmt {}

    /** {@code assert cond : message}. {@code message} is null if omitted. */
    record Assert(int id, Span span, Expr cond, Expr message) implements Stmt {}

    /** {@code try body catch (...) body ...}, with zero or more catches. */
    record Try(int id, Span span, Block body, List<Catch> catches) implements Stmt {
        public Try { catches = List.copyOf(catches); }
    }

    /**
     * {@code catch (e: T1 | T2) body}. {@code types} is empty for
     * {@code catch (e)}. The legacy form {@code catch (T e)} has the same
     * node. Not a statement.
     */
    record Catch(int id, Span span, Param variable, List<TypeRef> types, Block body) implements Node {
        public Catch { types = List.copyOf(types); }
    }

    record Throw(int id, Span span, Expr value) implements Stmt {}

    /** A statement that could not be parsed. */
    record Error(int id, Span span) implements Stmt {}

    /**
     * True if every path through the statements ends with a value: an
     * expression, a {@code return}, a {@code throw}, or an {@code if} or
     * {@code try} whose branches all do.
     */
    static boolean endsWithValue(List<Stmt> stmts) {
        if (stmts.isEmpty())
            return false;
        var last = stmts.get(stmts.size() - 1);
        while (last instanceof Labeled l)
            last = l.stmt();
        if (last instanceof If i)
            return endsWithValue(i);
        if (last instanceof Try t)
            return endsWithValue(t.body().stmts()) && t.catches().stream().allMatch(c -> endsWithValue(c.body().stmts()));
        return last instanceof ExprStmt || last instanceof Return || last instanceof Throw || last instanceof Error;
    }

    private static boolean endsWithValue(If stmt) {
        if (!endsWithValue(stmt.then().stmts()))
            return false;
        if (stmt.orElse() instanceof Block b)
            return endsWithValue(b.stmts());
        return stmt.orElse() instanceof If i && endsWithValue(i);
    }

    /**
     * {@code =}, or a compound assignment {@code x op= v}, which is
     * {@code x = x op v} for its {@link #binary} operator.
     */
    enum AssignOp {
        ASSIGN("=", null),
        ADD("+=", Expr.BinaryOp.ADD), SUB("-=", Expr.BinaryOp.SUB), MUL("*=", Expr.BinaryOp.MUL),
        DIV("/=", Expr.BinaryOp.DIV), MOD("%=", Expr.BinaryOp.MOD), POWER("**=", Expr.BinaryOp.POWER),
        BIT_AND("&=", Expr.BinaryOp.BIT_AND), BIT_OR("|=", Expr.BinaryOp.BIT_OR), BIT_XOR("^=", Expr.BinaryOp.BIT_XOR),
        LEFT_SHIFT("<<=", Expr.BinaryOp.LEFT_SHIFT), RIGHT_SHIFT(">>=", Expr.BinaryOp.RIGHT_SHIFT),
        UNSIGNED_RIGHT_SHIFT(">>>=", Expr.BinaryOp.UNSIGNED_RIGHT_SHIFT),
        ELVIS("?=", Expr.BinaryOp.ELVIS);

        public final String text;
        public final Expr.BinaryOp binary;

        AssignOp(String text, Expr.BinaryOp binary) {
            this.text = text;
            this.binary = binary;
        }
    }
}
