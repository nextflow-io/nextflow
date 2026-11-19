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

import nextflow.config.dsl.ConfigDsl;
import nextflow.lang.ast.Directive;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.NodeMap;
import nextflow.lang.ast.Nodes;
import nextflow.lang.types.MethodDecl;
import nextflow.lang.types.Stdlib;
import nextflow.script.dsl.EntryWorkflowDsl;
import nextflow.script.dsl.ProcessDsl;
import nextflow.script.dsl.ScriptDsl;
import nextflow.script.dsl.WorkflowDsl;
import org.junit.jupiter.api.Test;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * Specifies the scopes that a resolution keeps for completion.
 */
class ScopeTest {

    private record Scopes(Resolution resolution, Node root, NodeMap<Node> parents, String text) {

        Scope at(Node node) {
            return resolution.scopeAt(parents, node);
        }
    }

    private static Scopes script(String text) {
        var analysis = Scripts.analyze(text);
        var module = Scripts.main(analysis);
        return new Scopes(analysis.resolution(module), module.root(), Nodes.parents(module.root(), module.root().nodeCount()), module.source().text());
    }

    private static Scopes config(String text) {
        var config = ConfigModule.parse(Configs.ROOT.resolve("nextflow.config"), text);
        var resolution = new ConfigResolver(Stdlib.standard(), new FileSourceLoader(), config).resolve();
        return new Scopes(resolution, config.root(), Nodes.parents(config.root(), config.root().nodeCount()), text);
    }

    private static <T extends Node> T find(Node root, Class<T> type, Predicate<T> filter) {
        var result = new ArrayList<T>();
        Nodes.walk(root, node -> {
            if( type.isInstance(node) && filter.test(type.cast(node)) )
                result.add(type.cast(node));
            return true;
        });
        assertThat(result).isNotEmpty();
        return result.get(0);
    }

    private static Expr.Ident ident(Scopes scopes, String name) {
        return find(scopes.root(), Expr.Ident.class, i -> i.name().equals(name));
    }

    /** The names of the variables of a scope and its parents, innermost first. */
    private static List<List<String>> variables(Scope scope) {
        var result = new ArrayList<List<String>>();
        for( var s = scope; s != null; s = s.parent() )
            result.add(s.variables().stream().map(Symbol.Local::name).toList());
        return result;
    }

    private static Class<?> dsl(Scope scope) {
        for( var s = scope; s != null; s = s.parent() ) {
            if( s.dsl() != null )
                return s.dsl().javaClass();
        }
        return null;
    }

    @Test
    void closureScopes() {
        var scopes = script("""
            workflow {
                def xs = [1, 2]
                xs.each { v -> println v }
                xs.each { println it }
            }
            """);
        var v = scopes.at(ident(scopes, "v"));
        // closure body, closure params, main body, workflow, script
        assertThat(variables(v)).containsExactly(List.of(), List.of("v"), List.of("xs"), List.of("xs"), List.of());
        assertThat(v.parent().variables()).singleElement().satisfies(local -> assertThat(local.kind()).isEqualTo(Symbol.LocalKind.CLOSURE_PARAM));

        var it = scopes.at(ident(scopes, "it"));
        assertThat(it.parent().variables()).singleElement().satisfies(local -> {
            assertThat(local.name()).isEqualTo("it");
            assertThat(local.kind()).isEqualTo(Symbol.LocalKind.IMPLICIT_IT);
        });
        assertThat(dsl(it)).isEqualTo(EntryWorkflowDsl.class);
    }

    @Test
    void variablesInDeclarationOrder() {
        var scopes = script("""
            def f(a, b) {
                def z = 1
                def y = 2
                println z + y + a + b
            }
            """);
        var scope = scopes.at(ident(scopes, "z"));
        assertThat(variables(scope)).containsExactly(List.of("z", "y"), List.of("a", "b"), List.of());
        assertThat(scope.parent().dsl()).isNull();
        assertThat(scope.parent().parent().dsl().javaClass()).isEqualTo(ScriptDsl.class);
        assertThat(scope.parent().parent().parent()).isNull();
    }

    @Test
    void workflowSections() {
        var scopes = script("""
            workflow HELLO {
                take:
                input

                main:
                result = input.map { v -> v }

                emit:
                out = result
            }
            """);
        // takes and variables of the main body are visible to the emits
        var emit = scopes.at(find(scopes.root(), Expr.Ident.class, i -> i.name().equals("result") && scopes.resolution().decls().get(i) == null));
        assertThat(emit.variables()).extracting(Symbol.Local::name).containsExactly("input", "result");
        assertThat(emit.dsl().javaClass()).isEqualTo(WorkflowDsl.class);
        // the operators of an untyped workflow can be called as functions
        assertThat(emit.extraMethods()).extracting(MethodDecl::name).contains("map", "view");

        var v = scopes.at(find(scopes.root(), Expr.Ident.class, i -> i.name().equals("v")));
        assertThat(variables(v)).containsExactly(List.of(), List.of("v"), List.of(), List.of("input", "result"), List.of());
        assertThat(dsl(v)).isEqualTo(WorkflowDsl.class);
    }

    @Test
    void typedWorkflowHasNoOperatorsAsFunctions() {
        var scopes = script("""
            nextflow.enable.types = true
            workflow {
                println 'x'
            }
            """);
        var scope = scopes.at(find(scopes.root(), Expr.StrLit.class, s -> true));
        assertThat(dsl(scope)).isEqualTo(EntryWorkflowDsl.class);
        for( var s = scope; s != null; s = s.parent() )
            assertThat(s.extraMethods()).isEmpty();
    }

    @Test
    void processSections() {
        var scopes = script("""
            process HELLO {
                cpus 2
                cp

                input:
                val x

                output:
                path 'out.txt'

                script:
                "echo ${x}"
            }
            """);
        var root = scopes.root();
        var cpus = scopes.at(find(root, Directive.class, d -> d.name().text().equals("cpus")));
        assertThat(cpus.dsl().javaClass()).isEqualTo(ProcessDsl.DirectiveDsl.class);
        assertThat(cpus.parent().dsl().javaClass()).isEqualTo(ProcessDsl.class);
        // an incomplete directive has the directive scope too
        var cp = scopes.at(find(root, Directive.class, d -> d.name().text().equals("cp")));
        assertThat(cp.dsl().javaClass()).isEqualTo(ProcessDsl.DirectiveDsl.class);

        var input = scopes.at(find(root, Directive.class, d -> d.name().text().equals("val")));
        assertThat(input.dsl().javaClass()).isEqualTo(ProcessDsl.InputDslV1.class);
        var output = scopes.at(find(root, Directive.class, d -> d.name().text().equals("path")));
        assertThat(output.dsl().javaClass()).isEqualTo(ProcessDsl.OutputDslV1.class);

        // the inputs are declared in the process scope
        var x = scopes.at(find(root, Expr.Ident.class, i -> i.name().equals("x") && i.span().start() > scopes.text().indexOf("script:")));
        assertThat(variables(x)).containsExactly(List.of(), List.of("x"), List.of());
        assertThat(dsl(x)).isEqualTo(ProcessDsl.class);
    }

    @Test
    void typedProcessSections() {
        var scopes = script("""
            nextflow.enable.types = true
            process HELLO {
                input:
                x: String

                stage:
                stageAs x, 'x.txt'

                output:
                y = x

                topic:
                x >> 'xs'

                script:
                "echo ${x}"
            }
            """);
        var root = scopes.root();
        var stage = scopes.at(find(root, Expr.Call.class, c -> c.name().text().equals("stageAs")));
        assertThat(stage.dsl().javaClass()).isEqualTo(ProcessDsl.StageDsl.class);
        var output = scopes.at(find(root, Expr.Ident.class, i -> i.name().equals("x") && i.span().start() > scopes.text().indexOf("y = ")));
        assertThat(output.dsl().javaClass()).isEqualTo(ProcessDsl.OutputDslV2.class);
        var topic = scopes.at(find(root, Expr.StrLit.class, s -> s.value().equals("xs")));
        assertThat(topic.dsl().javaClass()).isEqualTo(ProcessDsl.OutputDslV2.class);
        assertThat(variables(topic)).containsExactly(List.of(), List.of("x"), List.of());
    }

    @Test
    void scopesOfMalformedScript() {
        var analysis = Scripts.analyze("""
            workflow {
                def xs = [1]
                xs.each { v ->
                    v.
                }
            }
            """);
        var module = Scripts.main(analysis);
        assertThat(module.isWellFormed()).isFalse();
        var scopes = new Scopes(analysis.resolution(module), module.root(), Nodes.parents(module.root(), module.root().nodeCount()), module.source().text());
        var v = scopes.at(find(module.root(), Expr.Ident.class, i -> i.name().equals("v")));
        assertThat(variables(v)).containsExactly(List.of(), List.of("v"), List.of("xs"), List.of("xs"), List.of());
    }

    @Test
    void configScopes() {
        var scopes = config("""
            params.n = 1
            process {
                cpus = { def k = 2; k * task.attempt }
                withLabel: 'big' {
                    memory = { 2.GB * task.attempt }
                }
            }
            workflow.onComplete = { -> println 'done' }
            plugins {
                id 'nf-schema'
            }
            """);
        var root = scopes.root();
        var setting = scopes.at(find(root, Expr.IntLit.class, i -> i.value() == 1));
        assertThat(setting.dsl().javaClass()).isEqualTo(ConfigDsl.class);
        assertThat(setting.parent()).isNull();

        // a process setting: closure body, closure (implicit `it`), ProcessDsl, ScriptDsl, ConfigDsl
        var k = scopes.at(find(root, Expr.Ident.class, i -> i.name().equals("k")));
        assertThat(variables(k)).containsExactly(List.of("k"), List.of("it"), List.of(), List.of(), List.of());
        assertThat(k.parent().parent().dsl().javaClass()).isEqualTo(ProcessDsl.class);
        assertThat(k.parent().parent().parent().dsl().javaClass()).isEqualTo(ScriptDsl.class);
        assertThat(k.parent().parent().parent().parent().dsl().javaClass()).isEqualTo(ConfigDsl.class);

        var memory = scopes.at(find(root, Expr.Ident.class, i -> i.name().equals("task") && i.span().start() > scopes.text().indexOf("memory")));
        assertThat(dsl(memory)).isEqualTo(ProcessDsl.class);

        // another setting: closure body, closure (implicit `it`, also with `->`), ScriptDsl, ConfigDsl
        var println = scopes.at(find(root, Expr.Call.class, c -> c.name().text().equals("println")));
        assertThat(variables(println)).containsExactly(List.of(), List.of("it"), List.of(), List.of());
        assertThat(dsl(println)).isEqualTo(ScriptDsl.class);

        var plugin = scopes.at(find(root, Directive.class, d -> d.name().text().equals("id")));
        assertThat(plugin.dsl().findMethods("id")).isNotEmpty();
        assertThat(plugin.parent().dsl().javaClass()).isEqualTo(ConfigDsl.class);
    }
}
