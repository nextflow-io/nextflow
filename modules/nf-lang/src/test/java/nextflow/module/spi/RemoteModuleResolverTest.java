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
package nextflow.module.spi;

import java.io.IOException;
import java.net.URI;
import java.nio.file.Files;
import java.nio.file.Path;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class RemoteModuleResolverTest {

    @TempDir
    Path projectDir;

    @Test
    void resolveIncludeInModuleAgainstModuleDirectory() {
        var moduleDir = projectDir.resolve("modules/nf-core/my-workflow");
        var nestedDir = moduleDir.resolve("modules/nf-core/star/align");

        assertThat(RemoteModuleResolver.resolveBaseDir(moduleDir.resolve("main.nf"), projectDir)).isEqualTo(moduleDir);
        // at any depth
        assertThat(RemoteModuleResolver.resolveBaseDir(nestedDir.resolve("main.nf"), projectDir)).isEqualTo(nestedDir);
    }

    @Test
    void resolveIncludeInNonModuleAgainstProjectDirectory() {
        // an entry script in a subdirectory, as with a nested manifest.mainScript
        var scriptDir = projectDir.resolve("workflows");

        assertThat(RemoteModuleResolver.resolveBaseDir(scriptDir.resolve("main.nf"), projectDir)).isEqualTo(projectDir);
        assertThat(RemoteModuleResolver.resolveBaseDir(projectDir.resolve("main.nf"), projectDir)).isEqualTo(projectDir);
    }

    @Test
    void fallBackToProjectDirectoryWhenIncludingScriptIsUnknown() {
        assertThat(RemoteModuleResolver.resolveBaseDir((Path) null, projectDir)).isEqualTo(projectDir);
        assertThat(RemoteModuleResolver.resolveBaseDir((URI) null, projectDir)).isEqualTo(projectDir);
        // a script outside the project is not treated as a vendored module
        assertThat(RemoteModuleResolver.resolveBaseDir(Path.of("/elsewhere/modules/a/b/main.nf"), projectDir)).isEqualTo(projectDir);
    }

    @Test
    void useIncludingScriptDirectoryWhenProjectDirectoryIsUnknown() {
        // as when generating a spec for a module that has no spec yet
        var moduleDir = projectDir.resolve("my-workflow");

        assertThat(RemoteModuleResolver.resolveBaseDir(moduleDir.resolve("main.nf"), null)).isEqualTo(moduleDir);
    }

    @Test
    void resolveScriptIdentifiedByUri() throws IOException {
        var moduleDir = projectDir.resolve("modules/nf-core/my-workflow");
        Files.createDirectories(moduleDir);

        assertThat(RemoteModuleResolver.resolveBaseDir(moduleDir.resolve("main.nf").toUri(), projectDir)).isEqualTo(moduleDir);
        // a uri that does not denote a file has no directory of its own
        assertThat(RemoteModuleResolver.resolveBaseDir(URI.create("untitled:Untitled-1"), projectDir)).isEqualTo(projectDir);
    }

}
