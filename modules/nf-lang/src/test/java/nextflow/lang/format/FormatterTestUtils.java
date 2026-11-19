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
package nextflow.lang.format;

import java.io.IOException;
import java.nio.file.Path;
import java.util.Map;

import nextflow.lang.analysis.ConfigAnalysis;
import nextflow.lang.analysis.ScriptAnalysis;
import nextflow.lang.resolve.LibIndex;
import nextflow.lang.resolve.SourceLoader;
import nextflow.lang.types.Stdlib;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * Helpers to format a script or config file and compare it with the
 * expected output.
 */
final class FormatterTestUtils {

    static final FormattingOptions DEFAULT = new FormattingOptions(4, true);

    private static final Path ROOT = Path.of("/nf-test").toAbsolutePath();

    private FormatterTestUtils() {}

    /**
     * Format a script. Analysis errors are allowed, but syntax errors are
     * not. Every comment must be printed once, unchanged.
     */
    static String format(String contents, FormattingOptions options) {
        var path = ROOT.resolve("main.nf");
        var analysis = new ScriptAnalysis(Stdlib.standard(), new MemoryLoader(Map.of(path, contents)), ROOT, LibIndex.EMPTY);
        var module = analysis.add(path);
        analysis.analyze();
        assertThat(module.parse().diagnostics()).filteredOn(d -> module.parse().isSyntaxError(d)).isEmpty();
        var result = Formatter.format(module.root(), analysis.resolution(module), options);
        assertThat(result.missingComments()).isEmpty();
        assertThat(result.syntaxErrors()).as("formatted code parses").isEmpty();
        assertThat(Comments.textsOf(result.text(), true)).as("comments are preserved").isEqualTo(Comments.textsOf(contents, true));
        return result.text();
    }

    static String format(String contents) {
        return format(contents, DEFAULT);
    }

    /**
     * Format a config file, as {@link #format(String, FormattingOptions)}.
     */
    static String formatConfig(String contents, FormattingOptions options) {
        var path = ROOT.resolve("nextflow.config");
        var analysis = new ConfigAnalysis(Stdlib.standard(), new MemoryLoader(Map.of(path, contents)));
        var config = analysis.add(path);
        analysis.analyze();
        assertThat(config.parse().diagnostics()).filteredOn(d -> d.isError()).isEmpty();
        var result = Formatter.format(config.root(), analysis.resolution(config), options);
        assertThat(result.missingComments()).isEmpty();
        assertThat(result.syntaxErrors()).as("formatted code parses").isEmpty();
        assertThat(Comments.textsOf(result.text(), false)).as("comments are preserved").isEqualTo(Comments.textsOf(contents, false));
        return result.text();
    }

    static String formatConfig(String contents) {
        return formatConfig(contents, DEFAULT);
    }

    /**
     * Assert that {@code input} is formatted as {@code expected}, and that
     * {@code expected} is already formatted.
     */
    static void assertFormat(String input, String expected, FormattingOptions options) {
        assertThat(format(input, options)).isEqualTo(expected);
        assertThat(format(expected, options)).as("formatting is idempotent").isEqualTo(expected);
    }

    static void assertFormat(String input, String expected) {
        assertFormat(input, expected, DEFAULT);
    }

    static void assertFormatted(String source) {
        assertThat(format(source)).isEqualTo(source);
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
