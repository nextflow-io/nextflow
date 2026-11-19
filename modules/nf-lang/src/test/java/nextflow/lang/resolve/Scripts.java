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

import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import nextflow.lang.analysis.ScriptAnalysis;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.Severity;
import nextflow.lang.types.Stdlib;
import org.assertj.core.groups.Tuple;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * Helpers to analyze scripts and collect their diagnostics.
 */
final class Scripts {

    private Scripts() {}

    /** The directory of in-memory scripts. */
    static final Path ROOT = Path.of("/nf-test").toAbsolutePath();

    /**
     * Analyze in-memory scripts, given as name and contents pairs.
     */
    static ScriptAnalysis analyze(String... namesAndContents) {
        var files = new HashMap<Path,String>();
        for( int i = 0; i < namesAndContents.length; i += 2 )
            files.put(ROOT.resolve(namesAndContents[i]), namesAndContents[i + 1]);
        var analysis = new ScriptAnalysis(Stdlib.standard(), new MemoryLoader(files), ROOT, LibIndex.EMPTY);
        for( int i = 0; i < namesAndContents.length; i += 2 )
            analysis.add(ROOT.resolve(namesAndContents[i]));
        analysis.analyze();
        return analysis;
    }

    /** Analyze an in-memory script named main.nf. */
    static ScriptAnalysis analyze(String contents) {
        return analyze("main.nf", contents);
    }

    static Module main(ScriptAnalysis analysis) {
        return analysis.module(ROOT.resolve("main.nf"));
    }

    /** The errors of an in-memory script named main.nf. */
    static List<Diagnostic> check(String contents) {
        var analysis = analyze(contents);
        return errors(analysis.diagnostics(main(analysis)));
    }

    /** The errors of the given files, in order of the files. */
    static List<Diagnostic> check(Path projectDir, Path... files) {
        var analysis = new ScriptAnalysis(Stdlib.standard(), new FileSourceLoader(), projectDir);
        for( var file : files )
            analysis.add(file);
        analysis.analyze();
        return Arrays.stream(files)
            .flatMap(file -> errors(analysis.diagnostics(analysis.module(file))).stream())
            .toList();
    }

    /** The warnings of an in-memory script named main.nf. */
    static List<String> warnings(String contents) {
        var analysis = analyze(contents);
        return analysis.diagnostics(main(analysis)).stream()
            .filter(d -> d.severity() == Severity.WARNING)
            .map(Scripts::message)
            .toList();
    }

    static List<Diagnostic> errors(List<Diagnostic> diagnostics) {
        return diagnostics.stream()
            .filter(Diagnostic::isError)
            .sorted(Comparator.comparingInt((Diagnostic d) -> line(d)).thenComparingInt(Scripts::column))
            .toList();
    }

    /** The message as lint shows it, with the hint. */
    static String message(Diagnostic d) {
        return d.hint() != null ? d.message() + " -- " + d.hint() : d.message();
    }

    static int line(Diagnostic d) {
        return d.source().line(d.span().start());
    }

    static int column(Diagnostic d) {
        return d.source().column(d.span().start());
    }

    /**
     * Assert the diagnostics by line, column and message, in order.
     */
    static void assertErrors(List<Diagnostic> diagnostics, Tuple... expected) {
        assertThat(diagnostics)
            .extracting(Scripts::line, Scripts::column, Scripts::message)
            .containsExactly(expected);
    }

    /**
     * Assert the diagnostics by range ({@code L:C-L:C}) and message, in order.
     */
    static void assertRanges(List<Diagnostic> diagnostics, String... expected) {
        assertThat(diagnostics)
            .extracting(d -> range(d) + " " + message(d))
            .containsExactly(expected);
    }

    static String range(Diagnostic d) {
        var s = d.source();
        var span = d.span();
        return s.line(span.start()) + ":" + s.column(span.start()) + "-" + s.line(span.end()) + ":" + s.column(span.end());
    }

    private record MemoryLoader(Map<Path,String> files) implements SourceLoader {
        @Override
        public String read(Path path) throws IOException {
            return files.get(path);
        }
    }
}
