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
package nextflow.lang.parse;

import static org.assertj.core.api.Assertions.assertThat;
import static org.junit.jupiter.api.DynamicContainer.dynamicContainer;
import static org.junit.jupiter.api.DynamicTest.dynamicTest;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.lang.reflect.Method;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.EnumSet;
import java.util.HashSet;
import java.util.List;
import java.util.function.Consumer;
import java.util.regex.Pattern;
import java.util.stream.Stream;
import nextflow.lang.Golden;
import nextflow.lang.ast.AstDump;
import nextflow.lang.ast.ConfigFile;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.Nodes;
import nextflow.lang.ast.ScriptFile;
import nextflow.lang.diag.DiagnosticRenderer;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.source.SourceFile;
import org.junit.jupiter.api.DynamicTest;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.DynamicContainer;
import org.junit.jupiter.api.TestFactory;

/**
 * Specifies the parser with a golden corpus under {@code src/test/resources/parse},
 * with one directory per group of productions.
 * Each input {@code foo.nf} or {@code foo.config} has an AST dump {@code foo.ast},
 * and a rendered {@code foo.diag} if it has diagnostics.
 *
 * @author Ben Sherman <ben.sherman@seqera.io>
 */
class CorpusTest {

    static final String CORPUS = "parse";

    static ParseResult<? extends Node> parse(String path, String text) {
        var source = new SourceFile(path, text);
        return path.endsWith(".config") ? Parser.parseConfig(source) : Parser.parseScript(source);
    }

    static ParseResult<? extends Node> parse(Path file) {
        return parse(Golden.relative(file), Golden.read(file));
    }

    static Stream<DynamicTest> golden(String dir) {
        return Golden.inputs(CORPUS + "/" + dir, ".nf", ".config").stream()
            .map(input -> dynamicTest(input.getFileName().toString(), input.toUri(), () -> {
                var result = parse(input);
                Golden.check(Golden.sibling(input, ".ast"), AstDump.dump(result.root()));
                var diag = result.diagnostics().isEmpty() ? null : DiagnosticRenderer.render(result.diagnostics());
                Golden.check(Golden.sibling(input, ".diag"), diag);
            }));
    }

    @TestFactory
    Stream<DynamicTest> lexical() {
        return golden("lexical");
    }

    @TestFactory
    Stream<DynamicTest> script() {
        return golden("script");
    }

    @TestFactory
    Stream<DynamicTest> include() {
        return golden("include");
    }

    @TestFactory
    Stream<DynamicTest> function() {
        return golden("function");
    }

    @TestFactory
    Stream<DynamicTest> record() {
        return golden("record");
    }

    @TestFactory
    Stream<DynamicTest> enumType() {
        return golden("enum");
    }

    @TestFactory
    Stream<DynamicTest> agent() {
        return golden("agent");
    }

    @TestFactory
    Stream<DynamicTest> workflow() {
        return golden("workflow");
    }

    @TestFactory
    Stream<DynamicTest> params() {
        return golden("params");
    }

    @TestFactory
    Stream<DynamicTest> output() {
        return golden("output");
    }

    @TestFactory
    Stream<DynamicTest> process() {
        return golden("process");
    }

    @TestFactory
    Stream<DynamicTest> stmt() {
        return golden("stmt");
    }

    @TestFactory
    Stream<DynamicTest> expr() {
        return golden("expr");
    }

    @TestFactory
    Stream<DynamicTest> type() {
        return golden("type");
    }

    @TestFactory
    Stream<DynamicTest> config() {
        return golden("config");
    }

    @TestFactory
    Stream<DynamicTest> examples() {
        return golden("examples");
    }

    /** Untyped (legacy DSL2) scripts, one directory per group of productions. */
    @TestFactory
    Stream<DynamicContainer> untyped() {
        return Stream.of("script", "process", "workflow", "function", "stmt", "expr")
            .map(dir -> dynamicContainer(dir, golden("untyped/" + dir)));
    }

    @Test
    void everyCorpusDirectoryHasAFactory() throws IOException {
        List<String> dirs;
        try (var files = Files.list(Golden.ROOT.resolve(CORPUS))) {
            dirs = files.filter(Files::isDirectory).map(p -> p.getFileName().toString()).toList();
        }
        var factories = Arrays.stream(CorpusTest.class.getDeclaredMethods())
            .filter(m -> m.isAnnotationPresent(TestFactory.class))
            .map(Method::getName)
            .map(name -> name.equals("enumType") ? "enum" : name)
            .toList();
        assertThat(factories).containsAll(dirs);
    }

    /** Checks over every file of the corpus. */
    @Nested
    class WholeCorpus {

        static List<Path> all() {
            try (var files = Files.walk(Golden.ROOT.resolve(CORPUS))) {
                return files
                    .filter(p -> p.toString().endsWith(".nf") || p.toString().endsWith(".config"))
                    .sorted()
                    .toList();
            }
            catch (IOException e) {
                throw new UncheckedIOException(e);
            }
        }

        static Stream<DynamicTest> forEach(boolean validOnly, Consumer<Path> check) {
            return all().stream()
                .filter(file -> !validOnly || parse(file).diagnostics().isEmpty())
                .map(file -> dynamicTest(Golden.relative(file), file.toUri(), () -> check.accept(file)));
        }

        @TestFactory
        Stream<DynamicTest> everyPrefixParsesWithoutThrowing() {
            return forEach(false, file -> {
                var text = Golden.read(file);
                var path = Golden.relative(file);
                for (int i = 0; i <= text.length(); i++) {
                    var result = parse(path, text.substring(0, i));
                    AstDump.dump(result.root());
                    DiagnosticRenderer.render(result.diagnostics());
                }
            });
        }

        @TestFactory
        Stream<DynamicTest> nodeIdsAreUniqueAndDenseWithoutErrors() {
            return forEach(false, file -> {
                var result = parse(file);
                var ids = new ArrayList<Integer>();
                Nodes.walk(result.root(), node -> ids.add(node.id()));
                assertThat(new HashSet<>(ids)).as("unique ids").hasSameSizeAs(ids);
                assertThat(ids).allMatch(id -> id >= 0 && id < nodeCount(result.root()));
                if (result.diagnostics().isEmpty())
                    assertThat(ids).hasSize(nodeCount(result.root()));
            });
        }

        @TestFactory
        Stream<DynamicTest> childSpansAreInsideTheirParent() {
            return forEach(true, file -> {
                var root = parse(file).root();
                Nodes.walk(root, parent -> {
                    Nodes.forEachChild(parent, child ->
                        assertThat(parent.span().contains(child.span())).as("%s contains %s", parent, child).isTrue());
                    return true;
                });
            });
        }

        @Test
        void everyErrorCodeAppearsInTheCorpus() {
            var pattern = Pattern.compile("^error\\[(E\\d{4})]", Pattern.MULTILINE);
            var found = EnumSet.noneOf(ErrorCode.class);
            for (var file : all()) {
                var diag = Golden.sibling(file, ".diag");
                if (Files.exists(diag)) {
                    var m = pattern.matcher(Golden.read(diag));
                    while (m.find())
                        found.add(ErrorCode.valueOf(m.group(1)));
                }
            }
            // codes of the lexer and parser; later passes have their own corpus
            var parseCodes = EnumSet.noneOf(ErrorCode.class);
            for (var code : ErrorCode.values())
                if (code.name().compareTo("E0200") < 0)
                    parseCodes.add(code);
            assertThat(EnumSet.complementOf(found)).as("error codes without a corpus case").doesNotContainAnyElementsOf(parseCodes);
        }

        static int nodeCount(Node root) {
            return root instanceof ScriptFile s ? s.nodeCount() : ((ConfigFile) root).nodeCount();
        }
    }
}
