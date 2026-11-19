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
import java.util.List;

import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.diag.Severity;
import nextflow.lang.resolve.FileSourceLoader;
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
    void doNotResolveScriptWithSyntaxErrors() throws IOException {
        var main = file("main.nf", "workflow { println x ; foo( }\n");
        var analysis = analysis();
        var module = analysis.add(main);
        analysis.analyze();
        assertThat(analysis.resolution(module)).isNull();
        assertThat(analysis.diagnostics(module)).isNotEmpty().allMatch(d -> d.code().name().startsWith("E01") || d.code().name().startsWith("E00"));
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
