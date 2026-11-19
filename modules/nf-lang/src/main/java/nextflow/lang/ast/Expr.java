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
 * An expression. The verbatim text of a literal (quotes, escapes, digit
 * separators) is {@code source.text(span)}, so it is not stored.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public sealed interface Expr extends Arg {

    record IntLit(int id, Span span, long value) implements Expr {}

    record FloatLit(int id, Span span, double value) implements Expr {}

    record BoolLit(int id, Span span, boolean value) implements Expr {}

    record NullLit(int id, Span span) implements Expr {}

    /** A string without interpolation. {@code value} has escapes decoded. */
    record StrLit(int id, Span span, String value) implements Expr {}

    /** A double-quoted string with at least one {@code ${...}}. */
    record InterpStr(int id, Span span, List<Part> parts) implements Expr {
        public InterpStr { parts = List.copyOf(parts); }
    }

    /** A part of an interpolated string. Not a node. */
    sealed interface Part {
        Span span();
    }

    /** Literal text, with escapes decoded. */
    record Text(Span span, String value) implements Part {}

    /** {@code ${expr}}. The span includes {@code ${} and {@code }}. */
    record Interp(Span span, Expr expr) implements Part {}

    record Ident(int id, Span span, String name) implements Expr {}

    /** Kept so that the formatter can preserve the user's parentheses. */
    record Paren(int id, Span span, Expr expr) implements Expr {}

    record ListLit(int id, Span span, List<Expr> elements) implements Expr {
        public ListLit { elements = List.copyOf(elements); }
    }

    record MapLit(int id, Span span, List<MapEntry> entries) implements Expr {
        public MapLit { entries = List.copyOf(entries); }
    }

    /**
     * {@code key: value}. A bare or quoted key is a {@link StrLit}; a computed
     * key {@code (expr)} is a {@link Paren}.
     */
    record MapEntry(int id, Span span, Expr key, Expr value) implements Node {}

    /**
     * {@code { a, b: T -> body }}. {@code arrow} is true if the params are
     * declared with {@code ->}: {@code { -> x }} takes no argument, while
     * {@code { x }} has the implicit param {@code it} in an untyped script.
     */
    record Closure(int id, Span span, List<Param> params, boolean arrow, Block body) implements Expr {
        public Closure { params = List.copyOf(params); }
    }

    /** {@code receiver.name}, {@code receiver?.name}, or {@code receiver*.name}. */
    record Property(int id, Span span, Expr receiver, Access access, Name name) implements Expr {}

    /**
     * {@code name(args)} or {@code receiver.name(args) { trailing }}.
     * {@code receiver} is null for a call on a plain name; {@code trailing}
     * is null without a trailing closure. A call of any other expression is
     * an {@link Invoke}.
     */
    record Call(int id, Span span, Expr receiver, Access access, Name name, List<Arg> args, Closure trailing) implements Expr {
        public Call { args = List.copyOf(args); }
    }

    /**
     * {@code target(args)}: a call of a value that is not a name or member,
     * such as {@code { x -> x }(1)} or {@code f(x)(y)}, which calls the
     * {@code call} method of the value.
     */
    record Invoke(int id, Span span, Expr target, List<Arg> args) implements Expr {
        public Invoke { args = List.copyOf(args); }
    }

    record NamedArg(int id, Span span, Name name, Expr value) implements Arg {}

    record Index(int id, Span span, Expr receiver, Expr index) implements Expr {}

    record Unary(int id, Span span, UnaryOp op, Expr operand) implements Expr {}

    record Binary(int id, Span span, BinaryOp op, Expr left, Expr right) implements Expr {}

    /** {@code cond ? then : orElse} */
    record Ternary(int id, Span span, Expr cond, Expr then, Expr orElse) implements Expr {}

    /** {@code expr as Type} */
    record Cast(int id, Span span, Expr expr, TypeRef type) implements Expr {}

    /** {@code expr instanceof Type} or {@code expr !instanceof Type}. */
    record InstanceOf(int id, Span span, Expr expr, TypeRef type, boolean negated) implements Expr {}

    /** {@code new T(args)}. */
    record New(int id, Span span, TypeRef type, List<Arg> args) implements Expr {
        public New { args = List.copyOf(args); }
    }

    /** An expression that could not be parsed, or is missing. */
    record Error(int id, Span span) implements Expr {}

    /**
     * How a member is accessed: {@code .}, null-safe {@code ?.}, or spread
     * {@code *.} (the member of each element of an iterable, as a list).
     */
    enum Access {
        DOT("."), SAFE("?."), SPREAD("*.");

        public final String text;

        Access(String text) { this.text = text; }
    }

    enum UnaryOp {
        NOT("!"), NEG("-"), POS("+"), BIT_NOT("~");

        public final String text;

        UnaryOp(String text) { this.text = text; }
    }

    /**
     * Binary operators, with their binding power from the grammar (1 is
     * lowest). {@code instanceof} and {@code as}, which take a type, and the
     * prefix operators are not here. In the output
     * block and a {@code topic:} section, a {@code RIGHT_SHIFT} statement
     * publishes or sends a value.
     */
    enum BinaryOp {
        ELVIS("?:", 1), OR("||", 2), AND("&&", 3),
        BIT_OR("|", 4), BIT_XOR("^", 5), BIT_AND("&", 6),
        FIND("=~", 7), MATCH("==~", 7),
        EQ("==", 8), NE("!=", 8), COMPARE("<=>", 8),
        LT("<", 9), LE("<=", 9), GT(">", 9), GE(">=", 9), IN("in", 9), NOT_IN("!in", 9),
        RANGE("..", 12), RANGE_EXCLUSIVE("..<", 12), LEFT_SHIFT("<<", 12), RIGHT_SHIFT(">>", 12),
        UNSIGNED_RIGHT_SHIFT(">>>", 12),
        ADD("+", 13), SUB("-", 13),
        MUL("*", 14), DIV("/", 14), MOD("%", 14),
        POWER("**", 15);

        public final String text;
        public final int precedence;

        BinaryOp(String text, int precedence) {
            this.text = text;
            this.precedence = precedence;
        }
    }
}
