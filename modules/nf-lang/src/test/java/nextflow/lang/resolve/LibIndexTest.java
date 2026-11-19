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

import java.nio.file.Path;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static nextflow.lang.resolve.Scripts.assertErrors;
import static nextflow.lang.resolve.Scripts.check;
import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.tuple;

/**
 * Specifies how the classes of {@code lib/} are found by name.
 */
class LibIndexTest {

    @Test
    void indexDeclarationsOfDefaultPackage() {
        var index = LibIndex.ofSources(List.of(
            """
            import groovy.json.JsonOutput

            @CompileStatic
            public class Utils {
                static class Nested { }
            }
            final class Other { }
            interface Shape { }
            enum Color { RED }
            trait Named { }
            record Point(int x) { }
            """,
            """
            package my.pkg

            class Packaged { }
            """));
        assertThat(index.names()).containsExactlyInAnyOrder("Utils", "Nested", "Other", "Shape", "Color", "Named", "Point");
    }

    @Test
    void useDeclaredNamesNotFileNames(@TempDir Path root) {
        // as in nf-core/flexlmm, where lib/WorkflowFLexlmm.groovy declares WorkflowFlexlmm
        ScriptResolverTest.tempFile(root, "lib/WorkflowFLexlmm.groovy", "class WorkflowFlexlmm { }\n");
        ScriptResolverTest.tempFile(root, "lib/Utils.groovy", "class Utils { }\nclass Helper { }\n");
        ScriptResolverTest.tempFile(root, "lib/sub/Nested.groovy", "class Nested { }\n");
        ScriptResolverTest.tempFile(root, "lib/Packaged.groovy", "package my.pkg\nclass Packaged { }\n");
        var main = ScriptResolverTest.tempFile(root, "main.nf", """
            workflow {
                WorkflowFlexlmm.initialise()
                WorkflowFLexlmm.initialise()
                Utils.foo()
                Helper.bar()
                Nested.baz()
                Packaged.qux()
                my.pkg.Packaged.qux()
            }
            """);
        assertErrors(check(root, main),
            tuple(3, 5, "`WorkflowFLexlmm` is not defined"),
            tuple(7, 5, "`Packaged` is not defined"));
    }

    @Test
    void emptyWithoutLibDirectory(@TempDir Path root) {
        assertThat(LibIndex.of(root).names()).isEmpty();
        assertThat(LibIndex.of(null).names()).isEmpty();
    }
}
