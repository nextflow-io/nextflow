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
import org.codehaus.groovy.control.messages.SyntaxErrorMessage;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class HybridScriptParserTest {

    @TempDir
    Path projectDir;

    private List<String> lint(String main) throws IOException {
        var file = projectDir.resolve("main.nf");
        Files.writeString(file, main);
        var parser = new HybridScriptParser(projectDir, new GroovyClassLoader());
        var source = parser.parse(file.toFile());
        parser.analyze();
        var result = new ArrayList<String>();
        var errors = source.getErrorCollector().getErrors();
        if( errors != null ) {
            for( var message : errors )
                result.add(((SyntaxErrorMessage) message).getCause().getOriginalMessage());
        }
        return result;
    }

    @Test
    void reportsDiagnosticsOfTheNewAnalysis() throws IOException {
        var errors = lint("""
            workflow {
                println(x)
            }
            """);
        assertThat(errors).containsExactly("`x` is not defined");
    }

    /**
     * The new analysis treats a qualified class outside the JDK as opaque,
     * whereas the Groovy-based resolution reports it, so the type checker,
     * which would report errors on the unresolved class, does not run.
     */
    @Test
    void doesNotTypeCheckNamesThatOnlyTheNewAnalysisResolves() throws IOException {
        var errors = lint("""
            nextflow.enable.types = true

            workflow {
                main:
                def k = (1 as foo.bar.Qux).y
            }
            """);
        assertThat(errors).isEmpty();
    }

    @Test
    void typeChecksOtherwise() throws IOException {
        var errors = lint("""
            nextflow.enable.types = true

            workflow {
                main:
                def x: Integer = 'hello'
            }
            """);
        assertThat(errors).hasSize(1);
    }

    @Test
    void reportsAnInvalidRemoteInclude() throws IOException {
        var errors = lint("""
            include { X } from 'nf-core/missing'

            workflow {
                X()
            }
            """);
        assertThat(errors).hasSize(2);
        assertThat(errors.get(0)).contains("nf-core/missing");
        assertThat(errors.get(1)).isEqualTo("`X` is not defined");
    }
}
