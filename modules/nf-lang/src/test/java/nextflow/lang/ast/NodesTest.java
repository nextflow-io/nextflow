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

import static org.assertj.core.api.Assertions.assertThat;

import java.util.ArrayList;
import nextflow.lang.parse.Parser;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;

/**
 * Specifies generic traversal and side tables keyed by node id.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class NodesTest {

    static ScriptFile parse(String source) {
        return Parser.parseScript(new SourceFile("test.nf", source)).root();
    }

    @Nested
    class Traversal {

        @Test
        void walkVisitsNodesInSourceOrder() {
            var root = parse("def f() {\n    a + b\n}");
            var idents = new ArrayList<String>();
            Nodes.walk(root, node -> {
                if (node instanceof Expr.Ident ident)
                    idents.add(ident.name());
                return true;
            });
            assertThat(idents).containsExactly("a", "b");
        }

        @Test
        void walkSkipsChildrenWhenEnterIsFalse() {
            var root = parse("def f() {\n    a + b\n}");
            var count = new int[1];
            Nodes.walk(root, node -> {
                count[0]++;
                return !(node instanceof Decl.Function);
            });
            assertThat(count[0]).isEqualTo(2);
        }

        @Test
        void parentsMapEveryNodeToItsParent() {
            var root = parse("def f() {\n    a + b\n}");
            var parents = Nodes.parents(root, root.nodeCount());
            var binary = (Expr.Binary) ((Stmt.ExprStmt) ((Decl.Function) root.decls().get(0)).body().stmts().get(0)).expr();
            assertThat(parents.get(binary.left())).isSameAs(binary);
            assertThat(parents.get(root)).isNull();
        }

        @Test
        void nodeAtFindsTheInnermostNodeAtAnOffset() {
            var root = parse("def f() {\n    a + bc\n}");
            assertThat(Nodes.nodeAt(root, 19)).isInstanceOf(Expr.Ident.class);
            assertThat(((Expr.Ident) Nodes.nodeAt(root, 19)).name()).isEqualTo("bc");
            assertThat(Nodes.nodeAt(root, 16)).isInstanceOf(Expr.Binary.class);
        }
    }

    @Nested
    class SideTables {

        @Test
        void nodeMapStoresValuesByIdAndGrows() {
            var map = new NodeMap<String>(1);
            var a = new Expr.NullLit(0, Span.NONE);
            var b = new Expr.NullLit(5, Span.NONE);
            map.put(a, "a");
            map.put(b, "b");
            assertThat(map.get(a)).isEqualTo("a");
            assertThat(map.get(b)).isEqualTo("b");
            assertThat(map.get(new Expr.NullLit(3, Span.NONE))).isNull();
            assertThat(map.get(new Expr.NullLit(99, Span.NONE))).isNull();
        }
    }
}
