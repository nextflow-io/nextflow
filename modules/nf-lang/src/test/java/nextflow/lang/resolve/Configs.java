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
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import nextflow.lang.analysis.ConfigAnalysis;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.Severity;
import nextflow.lang.types.Stdlib;

/**
 * Helpers to analyze config files and collect their diagnostics.
 */
final class Configs {

    private Configs() {}

    /** The directory of in-memory config files. */
    static final Path ROOT = Path.of("/nf-test").toAbsolutePath();

    /**
     * Analyze in-memory config files, given as name and contents pairs.
     */
    static ConfigAnalysis analyze(String... namesAndContents) {
        var files = new HashMap<Path,String>();
        for( int i = 0; i < namesAndContents.length; i += 2 )
            files.put(ROOT.resolve(namesAndContents[i]), namesAndContents[i + 1]);
        var analysis = new ConfigAnalysis(Stdlib.standard(), new MemoryLoader(files));
        for( int i = 0; i < namesAndContents.length; i += 2 )
            analysis.add(ROOT.resolve(namesAndContents[i]));
        analysis.analyze();
        return analysis;
    }

    /** The diagnostics of an in-memory config file named nextflow.config. */
    static List<Diagnostic> diagnostics(String contents) {
        var analysis = analyze("nextflow.config", contents);
        return analysis.diagnostics(analysis.config(ROOT.resolve("nextflow.config")));
    }

    /** The errors of an in-memory config file named nextflow.config. */
    static List<Diagnostic> check(String contents) {
        return Scripts.errors(diagnostics(contents));
    }

    /** The errors of the given files, in order of the files. */
    static List<Diagnostic> check(Path... files) {
        var analysis = new ConfigAnalysis(Stdlib.standard(), new FileSourceLoader());
        for( var file : files )
            analysis.add(file);
        analysis.analyze();
        var result = new ArrayList<Diagnostic>();
        for( var file : files )
            result.addAll(Scripts.errors(analysis.diagnostics(analysis.config(file))));
        return result;
    }

    /**
     * The errors ({@code error L:C-L:C message}) and warnings
     * ({@code warning L:C+width message}) of a config file as lint reports
     * them, sorted as text.
     */
    static List<String> lint(String contents) {
        var lines = new ArrayList<String>();
        for( var d : diagnostics(contents) ) {
            if( d.severity() == Severity.HINT )
                continue;
            var s = d.source();
            var span = d.span();
            var position = d.isError()
                ? Scripts.range(d)
                : s.line(span.start()) + ":" + s.column(span.start()) + "+" + span.length();
            lines.add((d.isError() ? "error " : "warning ") + position + " " + Scripts.message(d));
        }
        Collections.sort(lines);
        return lines;
    }

    private record MemoryLoader(Map<Path,String> files) implements SourceLoader {
        @Override
        public String read(Path path) throws IOException {
            return files.get(path);
        }

        @Override
        public boolean exists(Path path) {
            return files.containsKey(path);
        }
    }
}
