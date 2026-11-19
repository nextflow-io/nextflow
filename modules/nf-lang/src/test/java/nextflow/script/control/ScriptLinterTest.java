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
package nextflow.script.control;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import groovy.lang.GroovyClassLoader;
import nextflow.script.formatter.FormattingOptions;
import nextflow.script.formatter.ScriptFormattingVisitor;
import org.codehaus.groovy.control.SourceUnit;
import org.codehaus.groovy.control.messages.SyntaxErrorMessage;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class ScriptLinterTest {

    @TempDir
    Path projectDir;

    private ScriptLinter linter(String main) throws IOException {
        var file = projectDir.resolve("main.nf");
        Files.writeString(file, main);
        var linter = new ScriptLinter(projectDir, new GroovyClassLoader());
        linter.add(file.toFile());
        linter.analyze();
        return linter;
    }

    private SourceUnit source(ScriptLinter linter) {
        return linter.source(projectDir.resolve("main.nf").toUri());
    }

    private List<String> errors(String main) throws IOException {
        return errors(source(linter(main)));
    }

    private static List<String> errors(SourceUnit source) {
        var result = new ArrayList<String>();
        var errors = source.getErrorCollector().getErrors();
        if( errors != null ) {
            for( var message : errors ) {
                var cause = ((SyntaxErrorMessage) message).getCause();
                result.add(cause.getStartLine() + ":" + cause.getStartColumn() + " " + cause.getOriginalMessage());
            }
        }
        return result;
    }

    private static List<String> warnings(SourceUnit source) {
        var result = new ArrayList<String>();
        var warnings = source.getErrorCollector().getWarnings();
        if( warnings != null ) {
            for( var warning : warnings ) {
                if( warning instanceof ParanoidWarning )
                    continue;
                var token = warning.getContext().getRoot();
                result.add(token.getStartLine() + ":" + token.getStartColumn() + "+" + token.getText().length() + " " + warning.getMessage());
            }
        }
        return result;
    }

    @Test
    void reportsDiagnosticsOfTheAnalysis() throws IOException {
        var errors = errors("""
            workflow {
                println(x)
            }
            """);
        assertThat(errors).containsExactly("2:13 `x` is not defined");
    }

    @Test
    void reportsOnlySyntaxErrorsOfAMalformedScript() throws IOException {
        var errors = errors("""
            workflow {
                println(x
            }
            """);
        assertThat(errors).isNotEmpty();
        assertThat(errors).noneMatch(e -> e.contains("not defined"));
    }

    @Test
    void reportsTypeErrors() throws IOException {
        var errors = errors("""
            nextflow.enable.types = true

            workflow {
                main:
                def x: Integer = 'hello'
                println(x)
            }
            """);
        assertThat(errors).containsExactly("5:5 Assignment target with type Integer cannot be assigned to value with type String");
    }

    @Test
    void doesNotReportQualifiedClassesOutsideTheJdk() throws IOException {
        var errors = errors("""
            nextflow.enable.types = true

            workflow {
                main:
                def k = (1 as foo.bar.Qux).y
                println(k)
            }
            """);
        assertThat(errors).isEmpty();
    }

    @Test
    void reportsSoftTypeErrorsAsWarnings() throws IOException {
        var source = source(linter("""
            nextflow.enable.types = true

            workflow {
                main:
                ch = channel.of(1).flatten()
                ch.view()
            }
            """));
        assertThat(errors(source)).isEmpty();
        assertThat(warnings(source)).containsExactly("5:24+7 Operator `flatten` is discouraged from use with static typing");
    }

    @Test
    void reportsDiagnosticsOfIncludedScripts() throws IOException {
        Files.writeString(projectDir.resolve("mod.nf"), """
            nextflow.enable.types = true

            def f(x: Integer) -> String {
                return x
            }
            """);
        var linter = linter("""
            include { f } from './mod.nf'

            workflow {
                println(f(1))
            }
            """);
        assertThat(errors(source(linter))).isEmpty();
        assertThat(linter.sources()).hasSize(2);
        var included = linter.source(projectDir.resolve("mod.nf").toUri());
        assertThat(errors(included)).containsExactly("4:5 Return value with type Integer does not match the declared return type (String)");
    }

    @Test
    void reportsAnInvalidRemoteInclude() throws IOException {
        var errors = errors("""
            include { X } from 'nf-core/missing'

            workflow {
                X()
            }
            """);
        assertThat(errors).hasSize(2);
        assertThat(errors.get(0)).contains("nf-core/missing");
        assertThat(errors.get(1)).isEqualTo("4:5 `X` is not defined");
    }

    @Test
    void formatsWithTheGroovyAst() throws IOException {
        var linter = linter("""
            workflow {
              channel.of(1).view()
            }
            """);
        var source = linter.formattingSource(projectDir.resolve("main.nf").toUri());
        var formatter = new ScriptFormattingVisitor(source, new FormattingOptions(4, true));
        formatter.visit();
        assertThat(formatter.toString()).isEqualTo("""
            workflow {
                channel.of(1).view()
            }
            """);
    }
}
