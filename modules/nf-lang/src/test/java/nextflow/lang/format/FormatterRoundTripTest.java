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
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.stream.Stream;

import nextflow.lang.analysis.ConfigAnalysis;
import nextflow.lang.analysis.ScriptAnalysis;
import nextflow.lang.resolve.FileSourceLoader;
import nextflow.lang.resolve.LibIndex;
import nextflow.lang.resolve.SourceLoader;
import nextflow.lang.types.Stdlib;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.MethodSource;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * Format the scripts and config files of the repository's {@code tests} and
 * {@code docs/snippets} directories with each formatting option: every
 * comment is printed once and unchanged, the output parses, and formatting
 * is idempotent.
 */
class FormatterRoundTripTest {

    private static final Path REPO = Path.of("../..").toAbsolutePath().normalize();

    private static final List<FormattingOptions> OPTIONS = List.of(
        new FormattingOptions(4, true),
        new FormattingOptions(2, false),
        new FormattingOptions(4, true, true, false, false),
        new FormattingOptions(4, true, false, true, false),
        new FormattingOptions(4, true, false, false, true)
    );

    static Stream<Path> files() throws IOException {
        var result = Stream.<Path>empty();
        for( var dir : new String[] { "tests", "docs/snippets" } ) {
            var root = REPO.resolve(dir);
            assertThat(root).isDirectory();
            result = Stream.concat(result, Files.walk(root)
                .filter(Files::isRegularFile)
                .filter(p -> p.toString().endsWith(".nf") || p.toString().endsWith(".config"))
                .sorted()
                .toList()
                .stream());
        }
        return result;
    }

    @ParameterizedTest
    @MethodSource("files")
    void preservesCommentsAndIsIdempotent(Path file) throws IOException {
        var script = file.toString().endsWith(".nf");
        var text = Files.readString(file);
        for( var options : OPTIONS ) {
            var first = format(file, new FileSourceLoader(), script, options);
            if( first == null )
                return;
            assertThat(first.missingComments()).as("missing comments").isEmpty();
            assertThat(first.syntaxErrors()).as("syntax errors").isEmpty();
            assertThat(Comments.textsOf(first.text(), script)).as("comments").isEqualTo(Comments.textsOf(text, script));
            var second = format(file, path -> path.equals(file) ? first.text() : null, script, options);
            assertThat(second).as("formatted output is well-formed").isNotNull();
            assertThat(second.text()).as("formatting is idempotent with %s", options).isEqualTo(first.text());
        }
    }

    /**
     * Format a file, or return null if it has syntax errors.
     */
    private static Formatter.Result format(Path file, SourceLoader loader, boolean script, FormattingOptions options) {
        if( script ) {
            var analysis = new ScriptAnalysis(Stdlib.standard(), loader, file.getParent(), LibIndex.EMPTY);
            var module = analysis.add(file);
            analysis.analyze();
            return module.isWellFormed() ? Formatter.format(module.root(), analysis.resolution(module), options) : null;
        }
        var analysis = new ConfigAnalysis(Stdlib.standard(), loader);
        var config = analysis.add(file);
        analysis.analyze();
        return config.isWellFormed() ? Formatter.format(config.root(), analysis.resolution(config), options) : null;
    }

}
