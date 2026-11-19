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
package nextflow.config.control;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import nextflow.lang.format.FormattingOptions;
import nextflow.script.control.LintSource;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class ConfigLinterTest {

    @TempDir
    Path root;

    private ConfigLinter linter(String... namesAndContents) throws IOException {
        var linter = new ConfigLinter();
        for( int i = 0; i < namesAndContents.length; i += 2 ) {
            var file = root.resolve(namesAndContents[i]);
            Files.writeString(file, namesAndContents[i + 1]);
            linter.add(file.toFile());
        }
        linter.analyze();
        return linter;
    }

    private LintSource source(ConfigLinter linter, String name) {
        return linter.source(root.resolve(name).toUri());
    }

    private static List<String> errors(LintSource source) {
        var result = new ArrayList<String>();
        for( var e : source.errors() )
            result.add(e.startLine() + ":" + e.startColumn() + "-" + e.endLine() + ":" + e.endColumn() + " " + e.message());
        return result;
    }

    private static List<String> warnings(LintSource source) {
        var result = new ArrayList<String>();
        for( var w : source.warnings() )
            result.add(w.startLine() + ":" + w.startColumn() + "+" + (w.endColumn() - w.startColumn()) + " " + w.message());
        return result;
    }

    @Test
    void reportsAnalysisDiagnostics() throws IOException {
        var linter = linter("nextflow.config", """
            params.x = foo
            params.y = { def unused = baseDir }
            workflow.onComplete = { println 'done' }
            """);
        var source = source(linter, "nextflow.config");
        assertThat(errors(source)).containsExactly("1:12-1:15 `foo` is not defined");
        // the deprecation of `baseDir` is a hint, which lint does not report
        assertThat(warnings(source)).containsExactly(
            "3:1+19 The use of workflow handlers in the config is deprecated -- use the entry workflow or a plugin instead",
            "2:18+6 Variable was declared but not used");
    }

    @Test
    void reportsOnlySyntaxErrorsOfMalformedFiles() throws IOException {
        var linter = linter("nextflow.config", """
            params.x = foo
            process.cpus 2
            """);
        assertThat(errors(source(linter, "nextflow.config")))
            .containsExactly("2:14-2:15 expected '=', found number '2'");
    }

    @Test
    void reportsEachFileInItsOwnSource() throws IOException {
        var linter = linter(
            "a.config", "params.x = foo\n",
            "b.config", "params.y = bar\n");
        assertThat(linter.sources()).hasSize(2);
        assertThat(errors(source(linter, "a.config"))).containsExactly("1:12-1:15 `foo` is not defined");
        assertThat(errors(source(linter, "b.config"))).containsExactly("1:12-1:15 `bar` is not defined");
        assertThat(linter.source(root.resolve("c.config").toUri())).isNull();
    }

    @Test
    void formatsAConfigFile() throws IOException {
        var linter = linter("nextflow.config", """
            process {
            withName: 'FOO' { ext.args = { "--x ${meta.id}" } }
            }
            """);
        var result = linter.format(root.resolve("nextflow.config").toUri(), new FormattingOptions(4, true, false, false, false));
        assertThat(result.missingComments()).isEmpty();
        assertThat(result.text()).isEqualTo("""
            process {
                withName: FOO {
                    ext.args = { "--x ${meta.id}" }
                }
            }
            """);
    }
}
