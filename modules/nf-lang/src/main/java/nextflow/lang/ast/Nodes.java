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

import java.util.function.Consumer;
import java.util.function.Predicate;

/**
 * Generic traversal, for passes that visit every node. A new node type must
 * be added to {@link #forEachChild}.
 *
 * @author Ben Sherman <ben.sherman@seqera.io>
 */
public final class Nodes {

    private Nodes() {}

    /** Call {@code action} on each direct child, in source order. */
    public static void forEachChild(Node node, Consumer<Node> action) {
        // TODO(java21): pattern switch
        if (node instanceof ScriptFile n) {
            n.decls().forEach(action);
        }
        else if (node instanceof ConfigFile n) {
            n.stmts().forEach(action);
        }
        else if (node instanceof Decl.FeatureFlag n) {
            action.accept(n.value());
        }
        else if (node instanceof Decl.Include n) {
            n.names().forEach(action);
            action.accept(n.source());
        }
        else if (node instanceof Decl.Function n) {
            n.params().forEach(action);
            opt(n.returnType(), action);
            action.accept(n.body());
        }
        else if (node instanceof Decl.Process n) {
            n.directives().forEach(action);
                opt(n.input(), action);
                opt(n.stage(), action);
                opt(n.output(), action);
                opt(n.topic(), action);
                opt(n.when(), action);
                action.accept(n.body());
                opt(n.stub(), action);
        }
        else if (node instanceof Decl.Agent n) {
            n.directives().forEach(action);
                opt(n.input(), action);
                opt(n.output(), action);
                action.accept(n.prompt());
        }
        else if (node instanceof Decl.Workflow n) {
            opt(n.take(), action);
            action.accept(n.main());
            opt(n.emit(), action);
        }
        else if (node instanceof Decl.Params n) {
            n.params().forEach(action);
        }
        else if (node instanceof Decl.UnnamedWorkflow n) {
            action.accept(n.main());
                opt(n.publish(), action);
                opt(n.onComplete(), action);
                opt(n.onError(), action);
        }
        else if (node instanceof Decl.Output n) {
            n.outputs().forEach(action);
        }
        else if (node instanceof Decl.WorkflowOutput n) {
            opt(n.type(), action);
            n.directives().forEach(action);
        }
        else if (node instanceof Decl.OutputIndex n) {
            n.directives().forEach(action);
        }
        else if (node instanceof Decl.RecordType n) {
            n.fields().forEach(action);
        }
        else if (node instanceof Decl.EnumType n) {
            n.constants().forEach(action);
        }
        else if (node instanceof Decl.LegacyParam n) {
            action.accept(n.target());
            action.accept(n.value());
        }
        else if (node instanceof Decl.Snippet n) {
            action.accept(n.body());
        }
        else if (node instanceof Section.Take n) {
            n.params().forEach(action);
        }
        else if (node instanceof Section.Main n) {
            action.accept(n.body());
        }
        else if (node instanceof Section.EmitValue n) {
            action.accept(n.value());
        }
        else if (node instanceof Section.EmitNamed n) {
            n.outputs().forEach(action);
        }
        else if (node instanceof Section.Publish n) {
            n.outputs().forEach(action);
        }
        else if (node instanceof Section.Input n) {
            n.inputs().forEach(action);
        }
        else if (node instanceof Section.Destructure n) {
            n.fields().forEach(action);
        }
        else if (node instanceof Section.Stage n) {
            n.calls().forEach(action);
        }
        else if (node instanceof Section.OutputValue n) {
            action.accept(n.value());
        }
        else if (node instanceof Section.OutputNamed n) {
            n.outputs().forEach(action);
        }
        else if (node instanceof Section.LegacyInput n) {
            n.inputs().forEach(action);
        }
        else if (node instanceof Section.OutputLegacy n) {
            n.outputs().forEach(action);
        }
        else if (node instanceof Section.Topic n) {
            n.topics().forEach(action);
        }
        else if (node instanceof Section.Script n) {
            action.accept(n.body());
        }
        else if (node instanceof Section.Exec n) {
            action.accept(n.body());
        }
        else if (node instanceof Section.Shell n) {
            action.accept(n.body());
        }
        else if (node instanceof Section.When n) {
            action.accept(n.condition());
        }
        else if (node instanceof Section.Stub n) {
            action.accept(n.body());
        }
        else if (node instanceof Section.OnComplete n) {
            action.accept(n.body());
        }
        else if (node instanceof Section.OnError n) {
            action.accept(n.body());
        }
        else if (node instanceof Section.Prompt n) {
            action.accept(n.body());
        }
        else if (node instanceof Directive n) {
            n.args().forEach(action);
        }
        else if (node instanceof Param n) {
            opt(n.type(), action);
            opt(n.value(), action);
        }
        else if (node instanceof Block n) {
            n.stmts().forEach(action);
        }
        else if (node instanceof Stmt.VarDecl n) {
            n.names().forEach(action);
            opt(n.init(), action);
        }
        else if (node instanceof Stmt.Assign n) {
            action.accept(n.target());
            action.accept(n.value());
        }
        else if (node instanceof Stmt.MultiAssign n) {
            n.targets().forEach(action);
            action.accept(n.value());
        }
        else if (node instanceof Stmt.Labeled n) {
            action.accept(n.stmt());
        }
        else if (node instanceof Stmt.If n) {
            action.accept(n.cond());
            action.accept(n.then());
            opt(n.orElse(), action);
        }
        else if (node instanceof Stmt.Return n) {
            opt(n.value(), action);
        }
        else if (node instanceof Stmt.ExprStmt n) {
            action.accept(n.expr());
        }
        else if (node instanceof Stmt.Assert n) {
            action.accept(n.cond());
            opt(n.message(), action);
        }
        else if (node instanceof Stmt.Try n) {
            action.accept(n.body());
            n.catches().forEach(action);
        }
        else if (node instanceof Stmt.Catch n) {
            action.accept(n.variable());
            n.types().forEach(action);
            action.accept(n.body());
        }
        else if (node instanceof Stmt.Throw n) {
            action.accept(n.value());
        }
        else if (node instanceof Expr.InterpStr n) {
            for (var part : n.parts()) {
                if (part instanceof Expr.Interp interp)
                    action.accept(interp.expr());
            }
        }
        else if (node instanceof Expr.Paren n) {
            action.accept(n.expr());
        }
        else if (node instanceof Expr.ListLit n) {
            n.elements().forEach(action);
        }
        else if (node instanceof Expr.MapLit n) {
            n.entries().forEach(action);
        }
        else if (node instanceof Expr.MapEntry n) {
            action.accept(n.key());
            action.accept(n.value());
        }
        else if (node instanceof Expr.Closure n) {
            n.params().forEach(action);
            action.accept(n.body());
        }
        else if (node instanceof Expr.Property n) {
            action.accept(n.receiver());
        }
        else if (node instanceof Expr.Call n) {
            opt(n.receiver(), action);
            n.args().forEach(action);
            opt(n.trailing(), action);
        }
        else if (node instanceof Expr.Invoke n) {
            action.accept(n.target());
            n.args().forEach(action);
        }
        else if (node instanceof Expr.NamedArg n) {
            action.accept(n.value());
        }
        else if (node instanceof Expr.Index n) {
            action.accept(n.receiver());
            action.accept(n.index());
        }
        else if (node instanceof Expr.Unary n) {
            action.accept(n.operand());
        }
        else if (node instanceof Expr.Binary n) {
            action.accept(n.left());
            action.accept(n.right());
        }
        else if (node instanceof Expr.Ternary n) {
            action.accept(n.cond());
            action.accept(n.then());
            action.accept(n.orElse());
        }
        else if (node instanceof Expr.Cast n) {
            action.accept(n.expr());
            action.accept(n.type());
        }
        else if (node instanceof Expr.InstanceOf n) {
            action.accept(n.expr());
            action.accept(n.type());
        }
        else if (node instanceof Expr.New n) {
            action.accept(n.type());
            n.args().forEach(action);
        }
        else if (node instanceof TypeRef.Named n) {
            n.args().forEach(action);
        }
        else if (node instanceof TypeRef.Array n) {
            action.accept(n.element());
        }
        else if (node instanceof ConfigStmt.Include n) {
            action.accept(n.path());
        }
        else if (node instanceof ConfigStmt.Assign n) {
            action.accept(n.value());
        }
        else if (node instanceof ConfigStmt.Scope n) {
            n.body().forEach(action);
        }
        else if (node instanceof ConfigStmt.Plugins n) {
            n.body().forEach(action);
        }
        else if (node instanceof ConfigStmt.Selector n) {
            n.body().forEach(action);
        }
    }

    /**
     * Pre-order walk. Children are visited only if {@code enter} returns true.
     */
    public static void walk(Node node, Predicate<Node> enter) {
        if (enter.test(node))
            forEachChild(node, child -> walk(child, enter));
    }

    /** The parent of every node in a tree, indexed by node id. */
    public static NodeMap<Node> parents(Node root, int nodeCount) {
        var parents = new NodeMap<Node>(nodeCount);
        walk(root, parent -> {
            forEachChild(parent, child -> parents.put(child, parent));
            return true;
        });
        return parents;
    }

    /**
     * The innermost node whose span contains {@code offset}, descending from
     * {@code root}.
     */
    public static Node nodeAt(Node root, int offset) {
        var current = root;
        while (true) {
            var next = new Node[1];
            forEachChild(current, child -> {
                var s = child.span();
                if (next[0] == null && s.start() <= offset && offset < s.end())
                    next[0] = child;
            });
            if (next[0] == null)
                return current;
            current = next[0];
        }
    }

    private static void opt(Node node, Consumer<Node> action) {
        if (node != null)
            action.accept(node);
    }
}
