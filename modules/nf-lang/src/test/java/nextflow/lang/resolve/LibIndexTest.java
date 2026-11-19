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

import nextflow.lang.analysis.ScriptAnalysis;
import nextflow.lang.types.ClassResolver;
import nextflow.lang.types.Stdlib;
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
    void indexQualifiedNamesOfPackages(@TempDir Path root) {
        ScriptResolverTest.tempFile(root, "lib/my/pkg/Util.groovy", "package my.pkg\nclass Util { static class Inner { } }\n");
        var index = LibIndex.of(root);
        assertThat(index.mayDeclare("my.pkg.Util")).isTrue();
        assertThat(index.mayDeclare("my.pkg.Util.Inner")).isTrue();
        assertThat(index.mayDeclare("my.pkg.Utils")).isFalse();
        assertThat(index.mayDeclare("other.Util")).isFalse();
        // a jar file can declare any class
        ScriptResolverTest.tempFile(root, "lib/dep.jar", "");
        assertThat(LibIndex.of(root).mayDeclare("other.Util")).isTrue();
    }

    /**
     * When the runtime classes are known, a qualified name that is not in
     * the JDK is a class if the runtime has it, or (in lint, whose runtime
     * classes do not include lib/) if lib/ may declare it.
     */
    @Test
    void checkQualifiedNamesAgainstRuntimeClassesAndLib(@TempDir Path root) {
        ScriptResolverTest.tempFile(root, "lib/my/pkg/Util.groovy", "package my.pkg\nclass Util { }\n");
        var main = ScriptResolverTest.tempFile(root, "main.nf", """
            workflow {
                nextflow.util.Duration.of('1h')
                foo.bar.Baz.x()
                my.pkg.Util.two()
                def x = 1 as foo.bar.Qux
            }
            """);
        ClassResolver runtime = name -> "nextflow.util.Duration".equals(name) ? Object.class : null;

        var lint = new ScriptAnalysis(Stdlib.standard(), new FileSourceLoader(), root, LibIndex.of(root), runtime, false);
        var module = lint.add(main);
        lint.analyze();
        assertErrors(Scripts.errors(lint.diagnostics(module)),
            tuple(3, 5, "`foo` is not defined"),
            tuple(5, 13, "`foo.bar.Qux` is not defined"));

        var run = new ScriptAnalysis(Stdlib.standard(), new FileSourceLoader(), root, LibIndex.of(root), runtime, true);
        module = run.add(main);
        run.analyze();
        assertErrors(Scripts.errors(run.diagnostics(module)),
            tuple(3, 5, "`foo` is not defined"),
            tuple(4, 5, "`my` is not defined"),
            tuple(5, 13, "`foo.bar.Qux` is not defined"));

        // without the runtime classes, a qualified name is an opaque class
        assertErrors(check(root, main));
    }

    /**
     * The runtime also finds the lib/ classes that the index does not have,
     * e.g. a class of the default package in a jar, or in a lib directory
     * given with `-lib`. Lint does not (see simpleNamesMayBeClassesOfAJar
     * for a jar in lib/).
     */
    @Test
    void findSimpleNamesInRuntimeClasses(@TempDir Path root) {
        var main = ScriptResolverTest.tempFile(root, "main.nf", """
            workflow {
                JarUtil.hi()
                Missing.hi()
            }
            """);
        ClassResolver runtime = name -> "JarUtil".equals(name) ? Object.class : null;

        var run = new ScriptAnalysis(Stdlib.standard(), new FileSourceLoader(), root, LibIndex.of(root), runtime, true);
        var module = run.add(main);
        run.analyze();
        assertErrors(Scripts.errors(run.diagnostics(module)),
            tuple(3, 5, "`Missing` is not defined"));

        var lint = new ScriptAnalysis(Stdlib.standard(), new FileSourceLoader(), root, LibIndex.of(root), runtime, false);
        module = lint.add(main);
        lint.analyze();
        assertErrors(Scripts.errors(lint.diagnostics(module)),
            tuple(2, 5, "`JarUtil` is not defined"),
            tuple(3, 5, "`Missing` is not defined"));
    }

    /**
     * A jar in lib/ may have classes in the default package, which the
     * runtime finds. Lint does not index jars, so a class-like name that
     * is not otherwise defined is an opaque class, as a qualified name is.
     */
    @Test
    void simpleNamesMayBeClassesOfAJar(@TempDir Path root) {
        var main = ScriptResolverTest.tempFile(root, "main.nf", """
            workflow {
                JarUtil.hi()
                def x: JarType = null
                println(lowercase)
            }
            """);
        assertErrors(check(root, main),
            tuple(2, 5, "`JarUtil` is not defined"),
            tuple(3, 9, "`JarType` is not defined"),
            tuple(4, 13, "`lowercase` is not defined"));

        ScriptResolverTest.tempFile(root, "lib/dep.jar", "");
        var index = LibIndex.of(root);
        assertThat(index.mayDeclareSimple("JarUtil")).isTrue();
        assertThat(index.mayDeclareSimple("lowercase")).isFalse();
        assertErrors(check(root, main),
            tuple(4, 13, "`lowercase` is not defined"));

        var lint = new ScriptAnalysis(Stdlib.standard(), new FileSourceLoader(), root, LibIndex.of(root), name -> null, false);
        var module = lint.add(main);
        lint.analyze();
        assertErrors(Scripts.errors(lint.diagnostics(module)),
            tuple(4, 13, "`lowercase` is not defined"));
    }

    @Test
    void emptyWithoutLibDirectory(@TempDir Path root) {
        assertThat(LibIndex.of(root).names()).isEmpty();
        assertThat(LibIndex.of(null).names()).isEmpty();
    }
}
