/*
 * Copyright 2026, Seqera Labs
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

import java.util.ArrayList;
import java.util.List;

/**
 * A stable, readable dump of an AST, for golden tests: one node per line,
 * indented by two spaces per level, without spans or ids.
 *
 * @author Ben Sherman <ben.sherman@seqera.io>
 */
public final class AstDump {

    private final StringBuilder out = new StringBuilder();
    private final boolean stripScripts;
    private Expr scriptString;

    private AstDump(boolean stripScripts) {
        this.stripScripts = stripScripts;
    }

    public static String dump(Node node) {
        return dump(node, false);
    }

    /**
     * With {@code stripScripts}, the string that ends a {@code script:} or
     * {@code stub:} section is dumped after {@code stripIndent}, as the runtime renders it,
     * so that dumps compare equal when only the script's indentation differs.
     */
    public static String dump(Node node, boolean stripScripts) {
        var dump = new AstDump(stripScripts);
        dump.node(node, 0, null);
        return dump.out.toString();
    }

    private void script(Block body, int depth) {
        if (stripScripts && !body.stmts().isEmpty() && body.stmts().get(body.stmts().size() - 1) instanceof Stmt.ExprStmt s
                && (s.expr() instanceof Expr.StrLit || s.expr() instanceof Expr.InterpStr))
            scriptString = s.expr();
        all(body.stmts(), depth);
    }

    private void node(Node node, int depth, String role) {
        indent(depth);
        if (role != null)
            out.append(role).append(": ");
        if (node == scriptString) {
            scriptString(depth);
            return;
        }
        out.append(label(node)).append('\n');
        children(node, depth + 1);
    }

    /**
     * The script string as one stripped template, with {@code ${}} for each
     * interpolation, then the interpolated expressions.
     */
    private void scriptString(int depth) {
        var template = new StringBuilder();
        var exprs = new ArrayList<Expr>();
        if (scriptString instanceof Expr.StrLit n) {
            template.append(n.value());
        }
        else if (scriptString instanceof Expr.InterpStr n) {
            for (var part : n.parts()) {
                if (part instanceof Expr.Text t) {
                    template.append(t.value());
                }
                else if (part instanceof Expr.Interp i) {
                    template.append("${}");
                    exprs.add(i.expr());
                }
            }
        }
        out.append("Script ").append(quote(stripIndent(template.toString()))).append('\n');
        all(exprs, depth + 1);
    }

    /**
     * Removes from each line the leading whitespace of the least indented
     * non-blank line. Blank lines become empty.
     */
    private static String stripIndent(String s) {
        var lines = s.split("\n", -1);
        var indent = Integer.MAX_VALUE;
        for (var line : lines) {
            if (!line.isBlank())
                indent = Math.min(indent, line.length() - line.stripLeading().length());
        }
        var sb = new StringBuilder();
        for (int i = 0; i < lines.length; i++) {
            if (i > 0)
                sb.append('\n');
            if (!lines[i].isBlank())
                sb.append(lines[i], indent, lines[i].length());
        }
        return sb.toString();
    }

    private StringBuilder indent(int depth) {
        return out.append(" ".repeat(depth * 2));
    }

    private void all(List<? extends Node> nodes, int depth) {
        for (var n : nodes)
            node(n, depth, null);
    }

    private void opt(Node n, int depth, String role) {
        if (n != null)
            node(n, depth, role);
    }

    private static String label(Node node) {
        // TODO(java21): pattern switch
        if (node instanceof ScriptFile n)
            return "ScriptFile" + (n.shebang() != null ? " shebang" : "") + (n.typed() ? "" : " untyped");
        if (node instanceof ConfigFile n)
            return "ConfigFile";
        if (node instanceof Decl.FeatureFlag n)
            return "FeatureFlag " + name(n.name());
        if (node instanceof Decl.Include n)
            return "Include from " + quote(n.source().value());
        if (node instanceof Decl.IncludeName n)
            return "IncludeName " + name(n.name()) + (n.alias() != null ? " as " + name(n.alias()) : "");
        if (node instanceof Decl.Function n)
            return n.legacyReturnType()
                ? "Function " + type(n.returnType()) + " " + name(n.name())
                : "Function " + name(n.name()) + (n.returnType() != null ? " -> " + type(n.returnType()) : "");
        if (node instanceof Decl.Process n)
            return "Process " + name(n.name());
        if (node instanceof Decl.Agent n)
            return "Agent " + name(n.name());
        if (node instanceof Decl.Workflow n)
            return "Workflow " + name(n.name());
        if (node instanceof Decl.Params n)
            return "Params";
        if (node instanceof Decl.UnnamedWorkflow n)
            return "UnnamedWorkflow";
        if (node instanceof Decl.Output n)
            return "OutputBlock";
        if (node instanceof Decl.WorkflowOutput n)
            return "WorkflowOutput " + name(n.name()) + (n.type() != null ? ": " + type(n.type()) : "");
        if (node instanceof Decl.OutputIndex n)
            return "OutputIndex";
        if (node instanceof Decl.RecordType n)
            return "Record " + name(n.name());
        if (node instanceof Decl.EnumType n)
            return "Enum " + name(n.name());
        if (node instanceof Decl.EnumConstant n)
            return "Constant " + name(n.name());
        if (node instanceof Decl.LegacyParam n)
            return "LegacyParam";
        if (node instanceof Decl.Snippet n)
            return "Snippet";
        if (node instanceof Decl.Error n)
            return "Decl.Error";
        if (node instanceof Section.Take n)
            return "Take";
        if (node instanceof Section.Main n)
            return "Main";
        if (node instanceof Section.EmitValue n)
            return "EmitValue";
        if (node instanceof Section.EmitNamed n)
            return "EmitNamed";
        if (node instanceof Section.Publish n)
            return "Publish";
        if (node instanceof Section.Input n)
            return "Input";
        if (node instanceof Section.Destructure n)
            return "Destructure " + n.kind().name().toLowerCase();
        if (node instanceof Section.Stage n)
            return "Stage";
        if (node instanceof Section.OutputValue n)
            return "OutputValue";
        if (node instanceof Section.OutputNamed n)
            return "OutputNamed";
        if (node instanceof Section.LegacyInput n)
            return "LegacyInput";
        if (node instanceof Section.OutputLegacy n)
            return "OutputLegacy";
        if (node instanceof Section.Topic n)
            return "Topic";
        if (node instanceof Section.Script n)
            return "Script";
        if (node instanceof Section.Exec n)
            return "Exec";
        if (node instanceof Section.Shell n)
            return "Shell";
        if (node instanceof Section.When n)
            return "When";
        if (node instanceof Section.Stub n)
            return "Stub";
        if (node instanceof Section.OnComplete n)
            return "OnComplete";
        if (node instanceof Section.OnError n)
            return "OnError";
        if (node instanceof Section.Prompt n)
            return "Prompt";
        if (node instanceof Directive n)
            return "Directive " + name(n.name());
        if (node instanceof Param n)
            return n.legacyType()
                ? "Param " + type(n.type()) + " " + name(n.name())
                : "Param " + name(n.name()) + (n.type() != null ? ": " + type(n.type()) : "");
        if (node instanceof Block n)
            return "Block";
        if (node instanceof Stmt.VarDecl n)
            return n.tuple() ? "VarDecl tuple" : "VarDecl";
        if (node instanceof Stmt.Assign n)
            return "Assign " + n.op().text;
        if (node instanceof Stmt.MultiAssign n)
            return "MultiAssign";
        if (node instanceof Stmt.Labeled n)
            return "Labeled " + name(n.label());
        if (node instanceof Stmt.If n)
            return "If";
        if (node instanceof Stmt.Return n)
            return "Return";
        if (node instanceof Stmt.ExprStmt n)
            return "ExprStmt";
        if (node instanceof Stmt.Assert n)
            return "Assert";
        if (node instanceof Stmt.Try n)
            return "Try";
        if (node instanceof Stmt.Catch n)
            return "Catch";
        if (node instanceof Stmt.Throw n)
            return "Throw";
        if (node instanceof Stmt.Error n)
            return "Stmt.Error";
        if (node instanceof Expr.IntLit n)
            return "Int " + Long.toUnsignedString(n.value());
        if (node instanceof Expr.FloatLit n)
            return "Float " + n.value();
        if (node instanceof Expr.BoolLit n)
            return "Bool " + n.value();
        if (node instanceof Expr.NullLit n)
            return "Null";
        if (node instanceof Expr.StrLit n)
            return "Str " + quote(n.value());
        if (node instanceof Expr.InterpStr n)
            return "InterpStr";
        if (node instanceof Expr.Ident n)
            return "Ident " + n.name();
        if (node instanceof Expr.Paren n)
            return "Paren";
        if (node instanceof Expr.ListLit n)
            return "List";
        if (node instanceof Expr.MapLit n)
            return "Map";
        if (node instanceof Expr.MapEntry n)
            return "MapEntry";
        if (node instanceof Expr.Closure n)
            return "Closure";
        if (node instanceof Expr.Property n)
            return "Property " + n.access().text + name(n.name());
        if (node instanceof Expr.Call n)
            return "Call " + (n.receiver() == null ? "" : n.access().text) + name(n.name());
        if (node instanceof Expr.Invoke n)
            return "Invoke";
        if (node instanceof Expr.NamedArg n)
            return "NamedArg " + name(n.name());
        if (node instanceof Expr.Index n)
            return "Index";
        if (node instanceof Expr.Unary n)
            return "Unary " + n.op().text;
        if (node instanceof Expr.Binary n)
            return "Binary " + n.op().text;
        if (node instanceof Expr.Ternary n)
            return "Ternary";
        if (node instanceof Expr.Cast n)
            return "Cast " + type(n.type());
        if (node instanceof Expr.InstanceOf n)
            return (n.negated() ? "NotInstanceOf " : "InstanceOf ") + type(n.type());
        if (node instanceof Expr.New n)
            return "New " + type(n.type());
        if (node instanceof Expr.Error n)
            return "Expr.Error";
        if (node instanceof TypeRef n)
            return "Type " + type(n);
        if (node instanceof ConfigStmt.Include n)
            return "IncludeConfig";
        if (node instanceof ConfigStmt.Assign n)
            return "Assign " + String.join(".", n.path().stream().map(AstDump::name).toList());
        if (node instanceof ConfigStmt.Scope n)
            return "Scope " + name(n.name());
        if (node instanceof ConfigStmt.Plugins n)
            return "Plugins";
        if (node instanceof ConfigStmt.Selector n)
            return "Selector " + name(n.kind()) + " " + name(n.pattern());
        if (node instanceof ConfigStmt.Error n)
            return "ConfigStmt.Error";
        throw new IllegalStateException(node.toString());
    }

    private void children(Node node, int depth) {
        // TODO(java21): pattern switch
        if (node instanceof ScriptFile n) {
            all(n.decls(), depth);
        }
        else if (node instanceof ConfigFile n) {
            all(n.stmts(), depth);
        }
        else if (node instanceof Decl.FeatureFlag n) {
            node(n.value(), depth, null);
        }
        else if (node instanceof Decl.Include n) {
            all(n.names(), depth);
        }
        else if (node instanceof Decl.Function n) {
            all(n.params(), depth);
            node(n.body(), depth, null);
        }
        else if (node instanceof Decl.Process n) {
            all(n.directives(), depth);
                opt(n.input(), depth, null);
                opt(n.stage(), depth, null);
                opt(n.output(), depth, null);
                opt(n.topic(), depth, null);
                opt(n.when(), depth, null);
                node(n.body(), depth, null);
                opt(n.stub(), depth, null);
        }
        else if (node instanceof Decl.Agent n) {
            all(n.directives(), depth);
                opt(n.input(), depth, null);
                opt(n.output(), depth, null);
                node(n.prompt(), depth, null);
        }
        else if (node instanceof Decl.Workflow n) {
            opt(n.take(), depth, null);
            node(n.main(), depth, null);
            opt(n.emit(), depth, null);
        }
        else if (node instanceof Decl.Params n) {
            all(n.params(), depth);
        }
        else if (node instanceof Decl.UnnamedWorkflow n) {
            node(n.main(), depth, null);
                opt(n.publish(), depth, null);
                opt(n.onComplete(), depth, null);
                opt(n.onError(), depth, null);
        }
        else if (node instanceof Decl.Output n) {
            all(n.outputs(), depth);
        }
        else if (node instanceof Decl.WorkflowOutput n) {
            all(n.directives(), depth);
        }
        else if (node instanceof Decl.OutputIndex n) {
            all(n.directives(), depth);
        }
        else if (node instanceof Decl.RecordType n) {
            all(n.fields(), depth);
        }
        else if (node instanceof Decl.EnumType n) {
            all(n.constants(), depth);
        }
        else if (node instanceof Decl.LegacyParam n) {
            node(n.target(), depth, null);
            node(n.value(), depth, null);
        }
        else if (node instanceof Decl.Snippet n) {
            all(n.body().stmts(), depth);
        }
        else if (node instanceof Section.Take n) {
            all(n.params(), depth);
        }
        else if (node instanceof Section.Main n) {
            all(n.body().stmts(), depth);
        }
        else if (node instanceof Section.EmitValue n) {
            node(n.value(), depth, null);
        }
        else if (node instanceof Section.EmitNamed n) {
            all(n.outputs(), depth);
        }
        else if (node instanceof Section.Publish n) {
            all(n.outputs(), depth);
        }
        else if (node instanceof Section.Input n) {
            all(n.inputs(), depth);
        }
        else if (node instanceof Section.Destructure n) {
            all(n.fields(), depth);
        }
        else if (node instanceof Section.Stage n) {
            all(n.calls(), depth);
        }
        else if (node instanceof Section.OutputValue n) {
            node(n.value(), depth, null);
        }
        else if (node instanceof Section.OutputNamed n) {
            all(n.outputs(), depth);
        }
        else if (node instanceof Section.LegacyInput n) {
            all(n.inputs(), depth);
        }
        else if (node instanceof Section.OutputLegacy n) {
            all(n.outputs(), depth);
        }
        else if (node instanceof Section.Topic n) {
            all(n.topics(), depth);
        }
        else if (node instanceof Section.Script n) {
            script(n.body(), depth);
        }
        else if (node instanceof Section.Exec n) {
            all(n.body().stmts(), depth);
        }
        else if (node instanceof Section.Shell n) {
            script(n.body(), depth);
        }
        else if (node instanceof Section.When n) {
            node(n.condition(), depth, null);
        }
        else if (node instanceof Section.Stub n) {
            script(n.body(), depth);
        }
        else if (node instanceof Section.OnComplete n) {
            all(n.body().stmts(), depth);
        }
        else if (node instanceof Section.OnError n) {
            all(n.body().stmts(), depth);
        }
        else if (node instanceof Section.Prompt n) {
            script(n.body(), depth);
        }
        else if (node instanceof Directive n) {
            all(n.args(), depth);
        }
        else if (node instanceof Param n) {
            opt(n.value(), depth, null);
        }
        else if (node instanceof Block n) {
            all(n.stmts(), depth);
        }
        else if (node instanceof Stmt.VarDecl n) {
            all(n.names(), depth);
            opt(n.init(), depth, null);
        }
        else if (node instanceof Stmt.Assign n) {
            node(n.target(), depth, null);
            node(n.value(), depth, null);
        }
        else if (node instanceof Stmt.MultiAssign n) {
            all(n.targets(), depth);
            node(n.value(), depth, null);
        }
        else if (node instanceof Stmt.Labeled n) {
            node(n.stmt(), depth, null);
        }
        else if (node instanceof Stmt.If n) {
            node(n.cond(), depth, null);
            node(n.then(), depth, null);
            opt(n.orElse(), depth, "else");
        }
        else if (node instanceof Stmt.Return n) {
            opt(n.value(), depth, null);
        }
        else if (node instanceof Stmt.ExprStmt n) {
            node(n.expr(), depth, null);
        }
        else if (node instanceof Stmt.Assert n) {
            node(n.cond(), depth, null);
            opt(n.message(), depth, "message");
        }
        else if (node instanceof Stmt.Try n) {
            node(n.body(), depth, null);
            all(n.catches(), depth);
        }
        else if (node instanceof Stmt.Catch n) {
            node(n.variable(), depth, null);
            all(n.types(), depth);
            node(n.body(), depth, null);
        }
        else if (node instanceof Stmt.Throw n) {
            node(n.value(), depth, null);
        }
        else if (node instanceof Expr.InterpStr n) {
            for (var part : n.parts()) {
                if (part instanceof Expr.Text t) {
                    indent(depth).append("Text ").append(quote(t.value())).append('\n');
                }
                else if (part instanceof Expr.Interp i) {
                    indent(depth).append("Interp\n");
                    node(i.expr(), depth + 1, null);
                }
            }
        }
        else if (node instanceof Expr.Paren n) {
            node(n.expr(), depth, null);
        }
        else if (node instanceof Expr.ListLit n) {
            all(n.elements(), depth);
        }
        else if (node instanceof Expr.MapLit n) {
            all(n.entries(), depth);
        }
        else if (node instanceof Expr.MapEntry n) {
            node(n.key(), depth, null);
            node(n.value(), depth, null);
        }
        else if (node instanceof Expr.Closure n) {
            all(n.params(), depth);
            all(n.body().stmts(), depth);
        }
        else if (node instanceof Expr.Property n) {
            node(n.receiver(), depth, null);
        }
        else if (node instanceof Expr.Call n) {
            opt(n.receiver(), depth, "receiver");
            all(n.args(), depth);
            opt(n.trailing(), depth, "trailing");
        }
        else if (node instanceof Expr.Invoke n) {
            node(n.target(), depth, null);
            all(n.args(), depth);
        }
        else if (node instanceof Expr.NamedArg n) {
            node(n.value(), depth, null);
        }
        else if (node instanceof Expr.Index n) {
            node(n.receiver(), depth, null);
            node(n.index(), depth, null);
        }
        else if (node instanceof Expr.Unary n) {
            node(n.operand(), depth, null);
        }
        else if (node instanceof Expr.Binary n) {
            node(n.left(), depth, null);
            node(n.right(), depth, null);
        }
        else if (node instanceof Expr.Ternary n) {
            node(n.cond(), depth, null);
            node(n.then(), depth, null);
            node(n.orElse(), depth, null);
        }
        else if (node instanceof Expr.Cast n) {
            node(n.expr(), depth, null);
        }
        else if (node instanceof Expr.InstanceOf n) {
            node(n.expr(), depth, null);
        }
        else if (node instanceof Expr.New n) {
            all(n.args(), depth);
        }
        else if (node instanceof ConfigStmt.Include n) {
            node(n.path(), depth, null);
        }
        else if (node instanceof ConfigStmt.Assign n) {
            node(n.value(), depth, null);
        }
        else if (node instanceof ConfigStmt.Scope n) {
            all(n.body(), depth);
        }
        else if (node instanceof ConfigStmt.Plugins n) {
            all(n.body(), depth);
        }
        else if (node instanceof ConfigStmt.Selector n) {
            all(n.body(), depth);
        }
    }

    /** A type as written, e.g. {@code Map<String, List<Path>>?}. */
    public static String type(TypeRef type) {
        // TODO(java21): pattern switch
        if (type instanceof TypeRef.Named t) {
            // a qualified name (`a.b.C`) is one name, written as is
            var sb = new StringBuilder(t.name().isMissing() ? name(t.name()) : t.name().text());
            if (!t.args().isEmpty())
                sb.append('<').append(String.join(", ", t.args().stream().map(AstDump::type).toList())).append('>');
            if (t.nullable())
                sb.append('?');
            return sb.toString();
        }
        if (type instanceof TypeRef.Array t)
            return type(t.element()) + "[]";
        if (type instanceof TypeRef.Wildcard)
            return "?";
        return "<error>";
    }

    private static String name(Name name) {
        if (name.isMissing())
            return "<missing>";
        var text = name.text();
        for (int i = 0; i < text.length(); i++) {
            var c = text.charAt(i);
            var ok = c == '_' || (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (i > 0 && c >= '0' && c <= '9');
            if (!ok)
                return quote(text);
        }
        return text;
    }

    /** A Java-style double-quoted string. */
    static String quote(String value) {
        var sb = new StringBuilder("\"");
        for (int i = 0; i < value.length(); i++) {
            var c = value.charAt(i);
            switch (c) {
                case '"' -> sb.append("\\\"");
                case '\\' -> sb.append("\\\\");
                case '\n' -> sb.append("\\n");
                case '\t' -> sb.append("\\t");
                case '\r' -> sb.append("\\r");
                default -> {
                    if (c < 0x20 || c == 0x7f)
                        sb.append(String.format("\\u%04x", (int) c));
                    else
                        sb.append(c);
                }
            }
        }
        return sb.append('"').toString();
    }
}
