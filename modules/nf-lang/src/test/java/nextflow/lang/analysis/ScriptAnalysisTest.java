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

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.Nodes;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.diag.Severity;
import nextflow.lang.resolve.FileSourceLoader;
import nextflow.lang.resolve.LibIndex;
import nextflow.lang.resolve.Module;
import nextflow.lang.resolve.PluginFunctions;
import nextflow.lang.resolve.Symbol;
import nextflow.lang.types.Stdlib;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.assertThatThrownBy;

/**
 * Specifies the {@link ScriptAnalysis} facade.
 */
class ScriptAnalysisTest {

    @TempDir
    Path root;

    private Path file(String name, String contents) throws IOException {
        var result = root.resolve(name);
        Files.createDirectories(result.getParent());
        Files.writeString(result, contents);
        return result;
    }

    private ScriptAnalysis analysis() {
        return new ScriptAnalysis(Stdlib.standard(), new FileSourceLoader(), root);
    }

    private static List<String> codes(List<Diagnostic> diagnostics) {
        return diagnostics.stream().map(d -> d.code().name()).toList();
    }

    @Test
    void loadIncludesTransitively() throws IOException {
        var main = file("main.nf", "include { A } from './a'\nworkflow { A() }\n");
        file("a.nf", "include { B } from './sub/b'\nworkflow A { B() }\n");
        file("sub/b.nf", "workflow B { }\n");
        var analysis = analysis();
        analysis.add(main);
        assertThat(analysis.modules()).extracting(m -> root.relativize(m.path()).toString())
            .containsExactly("main.nf", "a.nf", "sub/b.nf");
        analysis.analyze();
        for( var module : analysis.modules() )
            assertThat(analysis.diagnostics(module)).isEmpty();
    }

    @Test
    void resolveScriptWithSyntaxErrorsOnDemand() throws IOException {
        var main = file("main.nf", """
            nextflow.enable.types = true
            workflow {
                def s: String = 'hello'
                println s.length()
                println y
                foo(
            }
            """);
        var analysis = analysis();
        var module = analysis.add(main);
        analysis.analyze();
        assertThat(module.isWellFormed()).isFalse();
        // only the syntax errors are reported, not the undefined `y`;
        // the types of variables are the declared types, as the module is not checked
        assertThat(analysis.diagnostics(module)).isNotEmpty().allMatch(module.parse()::isSyntaxError);
        assertThat(analysis.analysisDiagnostics(module)).isEmpty();
        assertThat(analysis.typing(module)).isNull();

        var resolution = analysis.resolution(module);
        assertThat(resolution).isNotNull();
        var s = find(module, Expr.Ident.class, "s");
        assertThat(resolution.refs().get(s)).isInstanceOf(Symbol.Local.class);
        var length = find(module, Expr.Call.class, "length");
        assertThat(analysis.typeOf(module, length).display()).isEqualTo("Integer");
        assertThat(analysis.typeOf(module, s).display()).isEqualTo("String");
    }

    @Test
    void reportIncludeOfScriptWithSyntaxErrors() throws IOException {
        var main = file("main.nf", "include { A } from './a'\nworkflow { A() }\n");
        file("a.nf", "workflow A { foo( }\n");
        var analysis = analysis();
        var module = analysis.add(main);
        analysis.analyze();
        assertThat(codes(analysis.diagnostics(module))).containsExactly("E0202", "E0220");
        assertThat(analysis.resolution(analysis.module(root.resolve("a.nf")))).isNotNull();
    }

    @Test
    void analyzeParsedScripts() throws IOException {
        // the text given to the analysis is not the text on disk
        file("main.nf", "workflow { }\n");
        file("a.nf", "workflow A { }\n");
        file("b.nf", "workflow B { }\n");
        var main = Module.parse(root.resolve("main.nf"), "include { A } from './a'\nworkflow { A() }\n");
        var a = Module.parse(root.resolve("sub/../a.nf"), "include { B } from './b'\nworkflow A { B() }\n");
        var analysis = analysis();
        analysis.add(List.of(main, a));
        // b.nf is loaded through the loader
        assertThat(analysis.modules()).extracting(m -> root.relativize(m.path()).toString())
            .containsExactly("main.nf", "a.nf", "b.nf");
        assertThat(analysis.module(root.resolve("main.nf"))).isSameAs(main);
        assertThat(analysis.module(root.resolve("a.nf"))).isSameAs(a);
        analysis.analyze();
        for( var module : analysis.modules() )
            assertThat(analysis.diagnostics(module)).isEmpty();
        assertThatThrownBy(() -> analysis().add(List.of(main, Module.parse(main.path(), "")))).isInstanceOf(IllegalArgumentException.class);
    }

    @Test
    void doNotResolveScriptOfAnotherAnalysis() throws IOException {
        // e.g. the module of a previous build of the same file
        for( var text : List.of("workflow { println x }\n", "workflow { println x ; foo( }\n") ) {
            var module = Module.parse(root.resolve("main.nf"), text);
            var other = Module.parse(root.resolve("main.nf"), text);
            var analysis = analysis();
            analysis.add(List.of(module));
            analysis.analyze();
            var x = find(other, Expr.Ident.class, "x");
            assertThatThrownBy(() -> analysis.resolution(other)).isInstanceOf(IllegalArgumentException.class);
            assertThatThrownBy(() -> analysis.typeOf(other, x)).isInstanceOf(IllegalArgumentException.class);
        }
    }

    @Test
    void doNotRetryFailedResolutionOfScriptWithSyntaxErrors() {
        var lookups = new int[1];
        PluginFunctions plugins = (includer, pluginId, name) -> {
            lookups[0]++;
            throw new IllegalStateException("registry failure");
        };
        var analysis = new ScriptAnalysis(Stdlib.standard(), path -> null, root, LibIndex.EMPTY, plugins);
        var module = Module.parse(root.resolve("main.nf"), "include { hello } from 'plugin/nf-hello'\nworkflow { hello( }\n");
        analysis.add(List.of(module));
        analysis.analyze();
        assertThat(lookups[0]).isZero();
        assertThatThrownBy(() -> analysis.resolution(module)).hasMessage("registry failure");
        assertThatThrownBy(() -> analysis.resolution(module)).isInstanceOf(IllegalStateException.class).hasMessageContaining("could not be resolved");
        assertThat(lookups[0]).isEqualTo(1);
    }

    @Test
    void reanalyzeParsedScripts() throws IOException {
        var main = Module.parse(root.resolve("main.nf"), """
            nextflow.enable.types = true
            include { HELLO ; greet } from './hello'
            workflow {
                ch = channel.of('a', 'b').map { s -> greet(s) }
                HELLO(ch)
                println undefined
            }
            """);
        var hello = Module.parse(root.resolve("hello.nf"), """
            nextflow.enable.types = true
            def greet(name: String) -> String {
                return "Hello ${name}!"
            }
            process HELLO {
                input:
                msg: String
                output:
                result: String = msg.toUpperCase()
                exec:
                println msg
            }
            """);
        var broken = Module.parse(root.resolve("broken.nf"), "workflow { def x = 1 ; println x.\n");
        var modules = List.of(main, hello, broken);
        var first = fingerprint(modules);
        assertThat(first).anyMatch(line -> line.contains("E0220"));
        assertThat(first).anyMatch(line -> line.contains("TopLevel greet"));
        assertThat(fingerprint(modules)).isEqualTo(first);
    }

    /**
     * The results of a new analysis of the given modules, with each symbol
     * described by the ids of its nodes rather than its identity.
     */
    private List<String> fingerprint(List<Module> modules) {
        var analysis = analysis();
        analysis.add(modules);
        analysis.analyze();
        var result = new ArrayList<String>();
        for( var module : modules ) {
            for( var d : analysis.diagnostics(module) )
                result.add(module + ": " + d.code() + " " + d.span() + " " + d.message());
            var resolution = analysis.resolution(module);
            Nodes.walk(module.root(), node -> {
                var ref = resolution.refs().get(node);
                if( ref != null )
                    result.add(node.id() + " ref " + describe(ref));
                var decl = resolution.decls().get(node);
                if( decl != null )
                    result.add(node.id() + " decl " + describe(decl));
                if( node instanceof Expr expr )
                    result.add(node.id() + " type " + analysis.typeOf(module, expr).display());
                return true;
            });
        }
        return result;
    }

    private static String describe(Symbol symbol) {
        if( symbol instanceof Symbol.Local l )
            return "Local " + l.name() + " " + l.binder().id();
        if( symbol instanceof Symbol.TopLevel tl )
            return "TopLevel " + tl.name() + " " + tl.module() + " " + tl.decl().id();
        return symbol.toString();
    }

    private static <T extends Node> T find(Module module, Class<T> type, String name) {
        var result = new ArrayList<T>();
        Nodes.walk(module.root(), node -> {
            if( type.isInstance(node) && (node instanceof Expr.Ident i && i.name().equals(name) || node instanceof Expr.Call c && c.name().text().equals(name)) )
                result.add(type.cast(node));
            return true;
        });
        assertThat(result).isNotEmpty();
        return result.get(0);
    }

    @Test
    void mergeDiagnosticsByPosition() throws IOException {
        var main = file("main.nf", """
            nextflow.enable.types = true
            process P {
                when:
                x
                exec:
                println y
            }
            """);
        var analysis = analysis();
        var module = analysis.add(main);
        analysis.analyze();
        // the `when` warning of the parser comes before the undefined `y`
        assertThat(codes(analysis.diagnostics(module))).containsExactly("W0100", "E0220");
        assertThat(codes(analysis.analysisDiagnostics(module))).containsExactly("E0220");
    }

    @Test
    void checkCallArityOnlyForUntypedScriptsWithoutErrors() throws IOException {
        var untyped = file("untyped/main.nf", "process P { input: val x ; script: 'x' }\nworkflow { P() }\n");
        var invalid = file("invalid/main.nf", "process P { input: val x ; script: 'x' }\nworkflow { P() ; println z }\n");
        var analysis = analysis();
        var a = analysis.add(untyped);
        var b = analysis.add(invalid);
        analysis.analyze();
        assertThat(codes(analysis.diagnostics(a))).containsExactly("E0240");
        assertThat(codes(analysis.diagnostics(b))).containsExactly("E0220");
    }

    @Test
    void reportUnresolvableRemoteModule() throws IOException {
        var main = file("main.nf", "include { FASTQC } from 'nf-core/fastqc'\nworkflow { FASTQC() }\n");
        var analysis = analysis();
        var module = analysis.add(main);
        analysis.analyze();
        var diagnostics = analysis.diagnostics(module);
        assertThat(diagnostics).extracting(Diagnostic::code).containsExactly(ErrorCode.E0200, ErrorCode.E0220);
        assertThat(diagnostics.get(0).message()).contains("nf-core/fastqc");
    }

    @Test
    void hintsAreNotWarnings() throws IOException {
        var main = file("main.nf", "params.x = 1\nworkflow { println baseDir }\n");
        var analysis = analysis();
        var module = analysis.add(main);
        analysis.analyze();
        assertThat(analysis.diagnostics(module)).extracting(Diagnostic::severity).containsOnly(Severity.HINT);
    }

    @Test
    void requireAnalysisBeforeResults() throws IOException {
        var main = file("main.nf", "workflow { }\n");
        var analysis = analysis();
        var module = analysis.add(main);
        assertThatThrownBy(() -> analysis.diagnostics(module)).isInstanceOf(IllegalStateException.class);
        analysis.analyze();
        assertThatThrownBy(() -> analysis.add(main)).isInstanceOf(IllegalStateException.class);
    }
}
