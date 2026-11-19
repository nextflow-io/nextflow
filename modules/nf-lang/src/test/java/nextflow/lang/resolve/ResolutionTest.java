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
package nextflow.lang.resolve;

import java.util.ArrayList;
import java.util.List;
import java.util.function.Predicate;

import nextflow.lang.analysis.ScriptAnalysis;
import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.Nodes;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.Stmt;
import nextflow.lang.ast.TypeRef;
import nextflow.lang.types.Type;
import nextflow.lang.types.TypeDecl;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.Test;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * Specifies the side tables of a {@link Resolution}.
 */
class ResolutionTest {

    private static ScriptAnalysis analysis;
    private static Module main;
    private static Resolution resolution;

    @BeforeAll
    static void analyze() {
        analysis = Scripts.analyze(
            "main.nf", """
            include { BAR } from './bar'

            record Rec {
                x: Integer
            }

            enum Color { RED, GREEN }

            def f(p) {
                def v = p
                v
            }

            workflow {
                w = f(1)
                [1].each { println it }
                BAR(w)
                println Color.RED
                def r: Rec = null
                def l: List<String> = []
                println nextflow.util.Duration.of('1h')
                println Math.max(1, 2)
                println r ; println l
            }
            """,
            "bar.nf", """
            process BAR {
                input:
                val x

                script:
                'x'
            }
            """);
        main = Scripts.main(analysis);
        resolution = analysis.resolution(main);
        assertThat(analysis.diagnostics(main)).filteredOn(d -> d.isError()).isEmpty();
    }

    private static <T extends Node> T find(Class<T> type, Predicate<T> predicate) {
        var result = new ArrayList<T>();
        Nodes.walk(main.root(), node -> {
            if( type.isInstance(node) && predicate.test(type.cast(node)) )
                result.add(type.cast(node));
            return true;
        });
        assertThat(result).as("nodes of " + type.getSimpleName()).isNotEmpty();
        return result.get(0);
    }

    private static Expr.Ident ident(String name) {
        return find(Expr.Ident.class, i -> i.name().equals(name));
    }

    @Test
    void localVariablesAndParams() {
        var param = find(Param.class, p -> p.name().text().equals("p"));
        var local = (Symbol.Local) resolution.refs().get(ident("p"));
        assertThat(local.kind()).isEqualTo(Symbol.LocalKind.PARAM);
        assertThat(local.binder()).isSameAs(param);
        assertThat(resolution.decls().get(param)).isSameAs(local);

        var v = (Symbol.Local) resolution.refs().get(ident("v"));
        assertThat(v.kind()).isEqualTo(Symbol.LocalKind.VARIABLE);
    }

    @Test
    void implicitDeclaration() {
        var assign = find(Stmt.Assign.class, s -> s.target() instanceof Expr.Ident i && i.name().equals("w"));
        var local = (Symbol.Local) resolution.decls().get(assign);
        assertThat(local.name()).isEqualTo("w");
        assertThat(local.binder()).isSameAs(assign.target());
        var use = find(Expr.Ident.class, i -> i.name().equals("w") && i != assign.target());
        assertThat(resolution.refs().get(use)).isSameAs(local);
    }

    @Test
    void implicitClosureParam() {
        var it = (Symbol.Local) resolution.refs().get(ident("it"));
        assertThat(it.kind()).isEqualTo(Symbol.LocalKind.IMPLICIT_IT);
        assertThat(it.binder()).isInstanceOf(Expr.Closure.class);
        assertThat(resolution.decls().get(it.binder())).isSameAs(it);
    }

    @Test
    void callsOfScriptDeclarationsAndIncludes() {
        var f = (Symbol.TopLevel) resolution.refs().get(find(Expr.Call.class, c -> c.name().text().equals("f")));
        assertThat(f.isFunction()).isTrue();
        assertThat(f.module()).isSameAs(main);

        var bar = (Symbol.TopLevel) resolution.refs().get(find(Expr.Call.class, c -> c.name().text().equals("BAR")));
        assertThat(bar.isProcess()).isTrue();
        assertThat(bar.module().path().getFileName()).hasToString("bar.nf");

        var include = find(Decl.IncludeName.class, n -> true);
        assertThat(resolution.refs().get(include)).isEqualTo(bar);

        var println = (Symbol.Builtin) resolution.refs().get(find(Expr.Call.class, c -> c.name().text().equals("println")));
        assertThat(println.methods()).isNotEmpty().allMatch(m -> m.name().equals("println"));
    }

    @Test
    void typesAndEnumConstants() {
        var color = (Symbol.TopLevel) resolution.refs().get(ident("Color"));
        assertThat(color.type().kind()).isEqualTo(TypeDecl.Kind.ENUM);
        var red = find(Decl.EnumConstant.class, c -> c.name().text().equals("RED"));
        assertThat(resolution.decls().get(red)).isInstanceOf(Symbol.EnumConstant.class);

        var rec = (Type.ClassType) resolution.typeRefs().get(find(TypeRef.Named.class, t -> t.name().text().equals("Rec")));
        assertThat(rec.decl().kind()).isEqualTo(TypeDecl.Kind.RECORD);
        assertThat(rec.decl().properties()).extracting(p -> p.name() + ": " + p.type().display()).containsExactly("x: Integer");

        var list = resolution.typeRefs().get(find(TypeRef.Named.class, t -> t.name().text().equals("List")));
        assertThat(list.display()).isEqualTo("List<String>");

        var math = (Symbol.Builtin) resolution.refs().get(ident("Math"));
        assertThat(math.type().qualifiedName()).isEqualTo("java.lang.Math");
    }

    @Test
    void qualifiedClassName() {
        var property = find(Expr.Property.class, p -> p.name().text().equals("Duration"));
        var symbol = (Symbol.Builtin) resolution.refs().get(property);
        assertThat(symbol.type().kind()).isEqualTo(TypeDecl.Kind.OPAQUE);
        assertThat(symbol.type().qualifiedName()).isEqualTo("nextflow.util.Duration");
        // `nextflow` is still the namespace
        assertThat(((Symbol.Builtin) resolution.refs().get(ident("nextflow"))).isConstant()).isTrue();
    }

    @Test
    void topLevelNames() {
        assertThat(resolution.topLevel()).containsKeys("BAR", "Rec", "Color", "f");
        assertThat(resolution.topLevel().get("f")).hasSize(1);
        assertThat(List.copyOf(analysis.modules())).extracting(m -> m.path().getFileName().toString()).containsExactly("main.nf", "bar.nf");
    }

    /**
     * {@code file} in an agent output resolves to the declaration of a process
     * output (FileOutputDsl), not to the driver-side {@code ScriptDsl.file},
     * which also matches by name.
     */
    @Test
    void resolveFileInAgentAndProcessOutputs() {
        var analysis = Scripts.analyze("main.nf", """
            nextflow.enable.types = true

            process CHECK {
                input:
                x: String
                output:
                file('report.md')
                script:
                "true"
            }

            agent qa {
                input:
                x: String
                output:
                file('report.md')
                prompt: "go"
            }
            """);
        var module = Scripts.main(analysis);
        var owners = new ArrayList<String>();
        Nodes.walk(module.root(), node -> {
            if( node instanceof Expr.Call call && "file".equals(call.name().text()) && analysis.resolution(module).refs().get(call) instanceof Symbol.Builtin b )
                owners.add(b.methods().get(0).owner().qualifiedName());
            return true;
        });
        assertThat(owners).containsExactly("nextflow.script.dsl.FileOutputDsl", "nextflow.script.dsl.FileOutputDsl");
    }
}
