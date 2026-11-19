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
package nextflow.lang.analysis;

import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.function.Function;
import java.util.function.Predicate;

import nextflow.lang.ast.Directive;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.Nodes;
import nextflow.lang.ast.Param;
import nextflow.lang.resolve.FileSourceLoader;
import nextflow.lang.resolve.LibIndex;
import nextflow.lang.resolve.Module;
import nextflow.lang.resolve.Symbol;
import nextflow.lang.types.Stdlib;
import org.junit.jupiter.api.Test;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * Specifies the on-demand member targets of {@link ScriptAnalysis}.
 */
class TargetsTest {

    private static final Path ROOT = Path.of("/nf-test").toAbsolutePath();

    private record Analyzed(ScriptAnalysis analysis, Module module) {}

    private static Analyzed analyze(String text) {
        var module = Module.parse(ROOT.resolve("main.nf"), text);
        var analysis = new ScriptAnalysis(Stdlib.standard(), new FileSourceLoader(), ROOT, LibIndex.EMPTY);
        analysis.add(List.of(module));
        analysis.analyze();
        return new Analyzed(analysis, module);
    }

    private static <T extends Node> T find(Module module, Class<T> type, Predicate<T> filter) {
        var result = new ArrayList<T>();
        Nodes.walk(module.root(), node -> {
            if( type.isInstance(node) && filter.test(type.cast(node)) )
                result.add(type.cast(node));
            return true;
        });
        assertThat(result).isNotEmpty();
        return result.get(0);
    }

    private static Expr.Call call(Module module, String name) {
        return find(module, Expr.Call.class, c -> c.name().text().equals(name));
    }

    private static Expr.Property property(Module module, String name) {
        return find(module, Expr.Property.class, p -> p.name().text().equals(name));
    }

    private static Expr.NamedArg namedArg(Module module, String name) {
        return find(module, Expr.NamedArg.class, na -> na.name().text().equals(name));
    }

    private static Symbol.Local local(Analyzed a, String name) {
        var param = find(a.module(), Param.class, p -> p.name().text().equals(name));
        return (Symbol.Local) a.analysis().resolution(a.module()).decls().get(param);
    }

    @Test
    void targetsOfUntypedScript() {
        var a = analyze("""
            process HELLO {
                cpus 2

                script:
                "echo hello"
            }

            workflow {
                file('*.fq', hidden: true)
                println workflow.failOnIgnore
                'abc'.toUpperCase()
                channel.of(1, 2).map { v -> v }
                HELLO()
            }
            """);
        var analysis = a.analysis();
        var module = a.module();
        assertThat(analysis.typing(module)).isNull();

        var file = analysis.methodTarget(module, call(module, "file"));
        assertThat(file.name()).isEqualTo("file");
        var hidden = analysis.namedParam(module, namedArg(module, "hidden"));
        assertThat(hidden.name()).isEqualTo("hidden");
        assertThat(hidden.type().display()).isEqualTo("Boolean");

        var failOnIgnore = analysis.propertyTarget(module, property(module, "failOnIgnore"));
        assertThat(failOnIgnore.name()).isEqualTo("failOnIgnore");
        assertThat(failOnIgnore.type().display()).isEqualTo("Boolean");

        assertThat(analysis.methodTarget(module, call(module, "toUpperCase")).returnType().display()).isEqualTo("String");
        assertThat(analysis.methodTarget(module, call(module, "println")).name()).isEqualTo("println");
        assertThat(analysis.methodTarget(module, call(module, "map")).name()).isEqualTo("map");

        var cpus = find(module, Directive.class, d -> d.name().text().equals("cpus"));
        assertThat(analysis.methodTarget(module, cpus).name()).isEqualTo("cpus");

        // a process call has no method target, only its symbol
        assertThat(analysis.methodTarget(module, call(module, "HELLO"))).isNull();
        assertThat(analysis.resolution(module).refs().get(call(module, "HELLO"))).isInstanceOf(Symbol.TopLevel.class);
    }

    @Test
    void targetsOfMalformedScript() {
        var a = analyze("""
            workflow {
                println workflow.failOnIgnore
                file('x', hidden: true)
                workflow.
            }
            """);
        var analysis = a.analysis();
        var module = a.module();
        assertThat(module.isWellFormed()).isFalse();

        assertThat(analysis.propertyTarget(module, property(module, "failOnIgnore")).name()).isEqualTo("failOnIgnore");
        assertThat(analysis.methodTarget(module, call(module, "file")).name()).isEqualTo("file");
        assertThat(analysis.namedParam(module, namedArg(module, "hidden")).name()).isEqualTo("hidden");
        // the receiver of an incomplete property access has a type
        var incomplete = find(module, Expr.Property.class, p -> p.name().isMissing());
        assertThat(analysis.typeOf(module, incomplete.receiver()).display()).isEqualTo("WorkflowNamespace");
    }

    @Test
    void targetsOfTypedScriptAreThoseOfTheTypeChecker() {
        var a = analyze("""
            nextflow.enable.types = true

            workflow {
                def xs = [1, 2]
                def ys = xs.collect { v -> v * 2 }
                println ys
            }
            """);
        var analysis = a.analysis();
        var module = a.module();
        var typing = analysis.typing(module);
        assertThat(typing).isNotNull();

        var collect = call(module, "collect");
        assertThat(analysis.methodTarget(module, collect)).isSameAs(typing.targets().get(collect));
        assertThat(analysis.methodTarget(module, collect).returnType().display()).isEqualTo("Iterable<Integer>");

        assertThat(analysis.typeOf(module, local(a, "v")).display()).isEqualTo("Integer");
        assertThat(analysis.typeOf(module, local(a, "xs")).display()).isEqualTo("List<Integer>");
    }

    @Test
    void typesOfLocalsOfUntypedScript() {
        var a = analyze("""
            def greet(String name, count) {
                def s: String = name
                [1].each { println it }
            }
            """);
        var analysis = a.analysis();
        var module = a.module();
        // only declared types: a Groovy-style type is no type
        assertThat(analysis.typeOf(module, local(a, "name")).display()).isEqualTo("?");
        assertThat(analysis.typeOf(module, local(a, "count")).display()).isEqualTo("?");
        assertThat(analysis.typeOf(module, local(a, "s")).display()).isEqualTo("String");

        var closure = find(module, Expr.Closure.class, c -> true);
        var it = (Symbol.Local) analysis.resolution(module).decls().get(closure);
        assertThat(it.kind()).isEqualTo(Symbol.LocalKind.IMPLICIT_IT);
        assertThat(analysis.typeOf(module, it).display()).isEqualTo("?");
    }

    @Test
    void implicitItIsNotTypedAsItsClosure() {
        for( var header : List.of("", "nextflow.enable.types = true\n") ) {
            var a = analyze(header + """
                workflow {
                    [1].each { println it }
                }
                """);
            var analysis = a.analysis();
            var module = a.module();
            var closure = find(module, Expr.Closure.class, c -> true);
            var it = (Symbol.Local) analysis.resolution(module).decls().get(closure);
            // type the closure first, as a query of the call's target does
            assertThat(analysis.methodTarget(module, call(module, "each")).name()).isEqualTo("each");
            assertThat(analysis.typeOf(module, closure).display()).isEqualTo("Closure");
            assertThat(analysis.typeOf(module, it).display()).isEqualTo("?");
        }
    }

    @Test
    void queriesDoNotChangeTheTypingOfTheAnalysis() {
        var a = analyze("""
            nextflow.enable.types = true

            def greet(name: String) -> String {
                return name.toUpperCase()
            }

            workflow {
                def xs = [1, 2]
                def ys = xs.collect { v -> v * 2 }
                println ys
                println greet('a')
                file('x', hidden: true)
            }
            """);
        var analysis = a.analysis();
        var module = a.module();
        var typing = analysis.typing(module);
        assertThat(typing).isNotNull();
        var nodes = new ArrayList<Node>();
        Nodes.walk(module.root(), node -> nodes.add(node));
        Function<Node,List<Object>> row = node -> Arrays.asList(
            typing.types().get(node), typing.targets().get(node), typing.properties().get(node),
            typing.namedParams().get(node), typing.returnTypes().get(node), typing.callees().get(node));
        var before = nodes.stream().map(row).toList();

        var computed = 0;
        for( var node : nodes ) {
            if( node instanceof Expr e && typing.types().get(e) == null && analysis.typeOf(module, e) != null )
                computed++;
            if( node instanceof Expr.Call || node instanceof Expr.Invoke || node instanceof Directive )
                analysis.methodTarget(module, node);
            if( node instanceof Expr.Property p )
                analysis.propertyTarget(module, p);
            if( node instanceof Expr.NamedArg na )
                analysis.namedParam(module, na);
        }

        assertThat(computed).as("types computed on demand").isPositive();
        assertThat(nodes.stream().map(row).toList()).isEqualTo(before);
        // the results of the queries are cached
        var greet = call(module, "greet");
        assertThat(analysis.methodTarget(module, greet)).isSameAs(analysis.methodTarget(module, greet));
    }

    @Test
    void paramsOfScriptThatIsNotCheckedHaveTheTypesOfTheParamsBlock() {
        var a = analyze("""
            nextflow.enable.types = true

            params {
                input: Path
                count: Integer = 3
            }

            workflow {
                main:
                println params.input.name
                println params.count
                println(
            }
            """);
        var analysis = a.analysis();
        var module = a.module();
        assertThat(module.isWellFormed()).isFalse();
        var input = property(module, "input");
        assertThat(analysis.typeOf(module, input.receiver()).display()).isEqualTo("ParamsMap");
        assertThat(analysis.typeOf(module, input).display()).isEqualTo("Path");
        assertThat(analysis.typeOf(module, property(module, "name")).display()).isEqualTo("String");
        assertThat(analysis.typeOf(module, property(module, "count")).display()).isEqualTo("Integer");
    }
}
