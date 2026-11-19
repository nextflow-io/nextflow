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
import java.util.List;

import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Nodes;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.resolve.LibIndex;
import nextflow.lang.resolve.Module;
import nextflow.lang.resolve.PluginFunctions;
import nextflow.lang.resolve.Symbol;
import nextflow.lang.types.MethodDecl;
import nextflow.lang.types.ParamDecl;
import nextflow.lang.types.Stdlib;
import nextflow.lang.types.Type;
import nextflow.lang.types.TypeDecl;
import org.junit.jupiter.api.Test;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.tuple;

/**
 * Specifies the functions of plugins given to {@link ScriptAnalysis}.
 */
class PluginFunctionsTest {

    private static final Stdlib STDLIB = Stdlib.standard();

    private static final Path ROOT = Path.of("/nf-plugins").toAbsolutePath();

    private static final TypeDecl OWNER = TypeDecl.ofScript("nf-hello");

    /** {@code sayHello(String) -> String} and {@code sayHello(Integer) -> Integer} of {@code nf-hello}. */
    private static final PluginFunctions PLUGINS = (includer, pluginId, name) ->
        pluginId.equals("nf-hello") && name.equals("sayHello")
            ? List.of(method(name, String.class), method(name, Integer.class))
            : pluginId.equals("nf-hello") && name.equals("goodbye")
            ? List.of(method(name, String.class))
            : List.of();

    private static MethodDecl method(String name, Class<?> type) {
        var t = STDLIB.typeOf(type);
        return new MethodDecl(OWNER, name, List.of(), List.of(new ParamDecl("value", t)), t, null, false, false, false);
    }

    private record Analyzed(ScriptAnalysis analysis, Module module) {
        List<Diagnostic> diagnostics() {
            return analysis.diagnostics(module);
        }
    }

    private static Analyzed analyze(String text, PluginFunctions plugins) {
        var analysis = new ScriptAnalysis(STDLIB, path -> null, ROOT, LibIndex.EMPTY, plugins);
        var module = Module.parse(ROOT.resolve("main.nf"), text);
        analysis.add(List.of(module));
        analysis.analyze();
        return new Analyzed(analysis, module);
    }

    private static List<Expr.Call> calls(Module module, String name) {
        var result = new ArrayList<Expr.Call>();
        Nodes.walk(module.root(), node -> {
            if( node instanceof Expr.Call c && c.name().text().equals(name) )
                result.add(c);
            return true;
        });
        return result;
    }

    @Test
    void typeCheckCallsOfPluginFunctions() {
        var result = analyze("""
            nextflow.enable.types = true
            include { sayHello ; goodbye as bye } from 'plugin/nf-hello'
            workflow {
                println sayHello('world')
                println sayHello(42)
                sayHello(true)
                bye(1, 2)
            }
            """, PLUGINS);
        assertThat(result.diagnostics())
            .extracting(Diagnostic::code, Diagnostic::message)
            .containsExactly(
                tuple(ErrorCode.E0320, "Function `sayHello` (with multiple signatures) was called with incorrect number of arguments and/or incorrect argument types"),
                tuple(ErrorCode.E0319, "Function `bye` expects 1 argument(s) but received 2"));
        var calls = calls(result.module(), "sayHello");
        assertThat(result.analysis().typeOf(result.module(), calls.get(0)).display()).isEqualTo("String");
        assertThat(result.analysis().typeOf(result.module(), calls.get(1)).display()).isEqualTo("Integer");
        assertThat(result.analysis().resolution(result.module()).refs().get(calls.get(0)))
            .isInstanceOfSatisfying(Symbol.Builtin.class, b -> assertThat(b.methods()).hasSize(2));
    }

    @Test
    void lookUpIncludedNameWithItsIncluder() throws Exception {
        var lookups = new ArrayList<String>();
        PluginFunctions plugins = (includer, pluginId, name) -> {
            lookups.add(includer.path().getFileName() + " " + pluginId + " " + name);
            return PLUGINS.lookup(includer, pluginId, name);
        };
        var analysis = new ScriptAnalysis(STDLIB, path -> null, ROOT, LibIndex.EMPTY, plugins);
        var main = Module.parse(ROOT.resolve("main.nf"), "include { greet } from './greet'\nworkflow { greet() }\n");
        var greet = Module.parse(ROOT.resolve("greet.nf"), """
            include { goodbye as bye } from 'plugin/nf-hello'
            def greet() { bye('world') }
            """);
        analysis.add(List.of(main, greet));
        analysis.analyze();
        assertThat(lookups).containsExactly("greet.nf nf-hello goodbye");
        var call = calls(greet, "bye").get(0);
        assertThat(analysis.resolution(greet).refs().get(call))
            .isInstanceOfSatisfying(Symbol.Builtin.class, b -> assertThat(b.name()).isEqualTo("bye"));
    }

    @Test
    void unknownPluginFunctionsAreNotChecked() {
        var text = """
            nextflow.enable.types = true
            include { sayHello } from 'plugin/nf-other'
            include { other } from 'plugin/nf-hello'
            workflow {
                sayHello(true)
                other(1, 2, 3)
            }
            """;
        for( var plugins : List.of(PluginFunctions.NONE, PLUGINS) ) {
            var result = analyze(text, plugins);
            assertThat(result.diagnostics()).isEmpty();
            var call = calls(result.module(), "sayHello").get(0);
            assertThat(result.analysis().resolution(result.module()).refs().get(call)).isInstanceOf(Symbol.Unknown.class);
            assertThat(result.analysis().typeOf(result.module(), call)).isEqualTo(Type.UNKNOWN);
        }
    }

    @Test
    void doNotCheckPluginFunctionsInUntypedScripts() {
        var result = analyze("""
            include { sayHello } from 'plugin/nf-hello'
            workflow {
                sayHello(true)
                sayHello(1, 2)
            }
            """, PLUGINS);
        assertThat(result.diagnostics()).isEmpty();
    }
}
