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

import java.util.ArrayList;
import java.util.List;
import nextflow.lang.ast.Arg;
import nextflow.lang.ast.AstDump;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.Stmt;

/**
 * A one-line S-expression for an expression, for tables of parser cases.
 * Parentheses in the source are written {@code (() e)}.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
final class Sexpr {

    private Sexpr() {}

    static String of(Arg arg) {
        // TODO(java21): pattern switch
        if (arg instanceof Expr.NamedArg a)
            return a.name().text() + ": " + of(a.value());
        if (arg instanceof Expr.IntLit e)
            return Long.toUnsignedString(e.value());
        if (arg instanceof Expr.FloatLit e)
            return String.valueOf(e.value());
        if (arg instanceof Expr.BoolLit e)
            return String.valueOf(e.value());
        if (arg instanceof Expr.NullLit e)
            return "null";
        if (arg instanceof Expr.StrLit e)
            return "'" + e.value() + "'";
        if (arg instanceof Expr.InterpStr e) {
            var parts = new ArrayList<String>();
            for (var part : e.parts())
                parts.add(part instanceof Expr.Text t ? "'" + t.value() + "'" : of(((Expr.Interp) part).expr()));
            return "(str " + String.join(" ", parts) + ")";
        }
        if (arg instanceof Expr.Ident e)
            return e.name();
        if (arg instanceof Expr.Paren e)
            return "(() " + of(e.expr()) + ")";
        if (arg instanceof Expr.ListLit e)
            return "[" + all(e.elements()) + "]";
        if (arg instanceof Expr.MapLit e)
            return e.entries().isEmpty() ? "[:]"
                : "[" + String.join(" ", e.entries().stream().map(m -> of(m.key()) + ": " + of(m.value())).toList()) + "]";
        if (arg instanceof Expr.Closure e) {
            var params = String.join(" ", e.params().stream().map(Sexpr::param).toList());
            var stmts = String.join("; ", e.body().stmts().stream().map(Sexpr::stmt).toList());
            return "{" + (params.isEmpty() ? "" : params + " -> ") + stmts + "}";
        }
        if (arg instanceof Expr.Property e)
            return "(" + e.access().text + " " + of(e.receiver()) + " " + e.name().text() + ")";
        if (arg instanceof Expr.Call e) {
            var parts = new ArrayList<String>();
            parts.add("call");
            if (e.receiver() != null)
                parts.add(e.access().text + of(e.receiver()));
            parts.add(e.name().text());
            for (var a : e.args())
                parts.add(of(a));
            if (e.trailing() != null)
                parts.add(of(e.trailing()));
            return "(" + String.join(" ", parts) + ")";
        }
        if (arg instanceof Expr.Index e)
            return "(index " + of(e.receiver()) + " " + of(e.index()) + ")";
        if (arg instanceof Expr.Unary e)
            return "(" + e.op().text + " " + of(e.operand()) + ")";
        if (arg instanceof Expr.Binary e)
            return "(" + e.op().text + " " + of(e.left()) + " " + of(e.right()) + ")";
        if (arg instanceof Expr.Ternary e)
            return "(? " + of(e.cond()) + " " + of(e.then()) + " " + of(e.orElse()) + ")";
        if (arg instanceof Expr.Cast e)
            return "(as " + of(e.expr()) + " " + AstDump.type(e.type()) + ")";
        if (arg instanceof Expr.InstanceOf e)
            return "(" + (e.negated() ? "!instanceof " : "instanceof ") + of(e.expr()) + " " + AstDump.type(e.type()) + ")";
        if (arg instanceof Expr.New e)
            return "(new " + AstDump.type(e.type()) + (e.args().isEmpty() ? "" : " " + all(e.args())) + ")";
        if (arg instanceof Expr.Error e)
            return "<error>";
        if (arg instanceof Expr.Invoke e)
            return "(invoke " + of(e.target()) + (e.args().isEmpty() ? "" : " " + all(e.args())) + ")";
        throw new IllegalArgumentException(arg.toString());
    }

    private static String all(List<? extends Arg> args) {
        return String.join(" ", args.stream().map(Sexpr::of).toList());
    }

    private static String param(Param p) {
        return p.name().text() + (p.type() != null ? ": " + AstDump.type(p.type()) : "");
    }

    private static String stmt(Stmt stmt) {
        // TODO(java21): pattern switch
        if (stmt instanceof Stmt.ExprStmt s)
            return of(s.expr());
        if (stmt instanceof Stmt.Assign s)
            return "(" + s.op().text + " " + of(s.target()) + " " + of(s.value()) + ")";
        if (stmt instanceof Stmt.Return s)
            return "(return" + (s.value() != null ? " " + of(s.value()) : "") + ")";
        return stmt.getClass().getSimpleName();
    }
}
