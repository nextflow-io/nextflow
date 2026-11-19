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
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;
import java.util.stream.Stream;

import nextflow.lang.Golden;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Nodes;
import nextflow.lang.resolve.LibIndex;
import nextflow.lang.resolve.Module;
import nextflow.lang.types.Stdlib;
import org.junit.jupiter.api.Test;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * Analyzes the scripts of the test corpora truncated at many offsets
 * (deterministic), as the language server does while a file is edited: the
 * analysis, the resolution and the type of every expression must not fail.
 */
class MalformedModuleFuzzTest {

    private static final int OFFSETS_PER_FILE = 300;

    private static final Path ROOT = Path.of("/nf-fuzz").toAbsolutePath();

    @Test
    void analyzeTruncatedScripts() {
        var random = new Random(42);
        var failures = new ArrayList<String>();
        var count = 0;
        for( var file : corpus() ) {
            var text = Golden.read(file);
            var offsets = new ArrayList<Integer>();
            offsets.add(text.length());
            for( int i = 0; i < OFFSETS_PER_FILE && text.length() > 0; i++ )
                offsets.add(random.nextInt(text.length()));
            for( var offset : offsets ) {
                count++;
                try {
                    analyze(text.substring(0, offset));
                }
                catch( RuntimeException | StackOverflowError e ) {
                    failures.add(file + " @ " + offset + ": " + e + " at " + origin(e));
                }
            }
        }
        assertThat(count).isGreaterThan(1000);
        assertThat(failures).isEmpty();
    }

    private static void analyze(String text) {
        var analysis = new ScriptAnalysis(Stdlib.standard(), path -> null, ROOT, LibIndex.EMPTY);
        var module = Module.parse(ROOT.resolve("main.nf"), text);
        analysis.add(List.of(module));
        analysis.analyze();
        var diagnostics = analysis.diagnostics(module);
        assertThat(analysis.resolution(module)).isNotNull();
        if( !module.isWellFormed() ) {
            assertThat(analysis.typing(module)).isNull();
            assertThat(diagnostics).allMatch(module.parse()::isSyntaxError);
        }
        Nodes.walk(module.root(), node -> {
            if( node instanceof Expr expr )
                analysis.typeOf(module, expr);
            return true;
        });
    }

    /** The innermost frame of the analysis, to tell failures apart. */
    private static StackTraceElement origin(Throwable e) {
        for( var frame : e.getStackTrace() ) {
            if( frame.getClassName().startsWith("nextflow.lang.") && !frame.getClassName().startsWith("nextflow.lang.source.") )
                return frame;
        }
        return null;
    }

    private static List<Path> corpus() {
        try( Stream<Path> files = Stream.concat(Files.walk(Golden.ROOT.resolve("parse")), Stream.concat(Files.walk(Path.of("../../tests")), Files.walk(Path.of("../../tests-v1")))) ) {
            return files.filter(p -> p.toString().endsWith(".nf") && Files.isRegularFile(p)).sorted().toList();
        }
        catch( IOException e ) {
            throw new UncheckedIOException(e);
        }
    }
}
