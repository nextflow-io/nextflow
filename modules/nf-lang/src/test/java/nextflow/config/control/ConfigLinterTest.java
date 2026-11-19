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

import nextflow.config.formatter.ConfigFormattingVisitor;
import nextflow.script.control.ParanoidWarning;
import nextflow.script.formatter.FormattingOptions;
import org.codehaus.groovy.control.SourceUnit;
import org.codehaus.groovy.control.messages.SyntaxErrorMessage;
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

    private SourceUnit source(ConfigLinter linter, String name) {
        return linter.source(root.resolve(name).toUri());
    }

    private static List<String> errors(SourceUnit source) {
        var result = new ArrayList<String>();
        var errors = source.getErrorCollector().getErrors();
        if( errors != null ) {
            for( var message : errors ) {
                var cause = ((SyntaxErrorMessage) message).getCause();
                result.add(cause.getStartLine() + ":" + cause.getStartColumn() + "-" + cause.getEndLine() + ":" + cause.getEndColumn() + " " + cause.getOriginalMessage());
            }
        }
        return result;
    }

    private static List<String> warnings(SourceUnit source) {
        var result = new ArrayList<String>();
        var warnings = source.getErrorCollector().getWarnings();
        if( warnings != null ) {
            for( var warning : warnings ) {
                var token = warning.getContext().getRoot();
                var kind = warning instanceof ParanoidWarning ? "paranoid " : "";
                result.add(kind + token.getStartLine() + ":" + token.getStartColumn() + "+" + token.getText().length() + " " + warning.getMessage());
            }
        }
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
        assertThat(warnings(source)).containsExactly(
            "paranoid 2:27+0 `baseDir` is deprecated and will be removed in a future version",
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
    void formatsTheGroovyAst() throws IOException {
        var linter = linter("nextflow.config", """
            process {
            withName: 'FOO' { ext.args = { "--x ${meta.id}" } }
            }
            """);
        var formatter = new ConfigFormattingVisitor(linter.formattingSource(root.resolve("nextflow.config").toUri()), new FormattingOptions(4, true, false, false, false));
        formatter.visit();
        assertThat(formatter.toString()).isEqualTo("""
            process {
                withName: FOO {
                    ext.args = { "--x ${meta.id}" }
                }
            }
            """);
    }
}
