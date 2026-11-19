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
import java.util.ArrayList;
import java.util.List;
import java.util.function.Predicate;
import java.util.stream.Collectors;
import java.util.stream.Stream;

import nextflow.lang.Golden;
import nextflow.lang.analysis.ScriptAnalysis;
import nextflow.lang.ast.Block;
import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Directive;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.Nodes;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.Stmt;
import nextflow.lang.resolve.ConfigModule;
import nextflow.lang.resolve.LibIndex;
import nextflow.lang.resolve.Module;
import nextflow.lang.types.Stdlib;
import org.junit.jupiter.api.Test;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * Specifies the formatting of single expressions and types.
 */
class FormatterExprTest {

    private static final FormattingOptions OPTIONS = new FormattingOptions(2, true);

    private static <T extends Node> T find(Node root, Class<T> type, Predicate<T> filter) {
        var result = new ArrayList<T>();
        Nodes.walk(root, node -> {
            if( type.isInstance(node) && filter.test(type.cast(node)) )
                result.add(type.cast(node));
            return true;
        });
        assertThat(result).isNotEmpty();
        return result.get(0);
    }

    @Test
    void formatExpression() {
        var module = Module.parse(Path.of("main.nf"), """
            // a comment
            workflow {
                foo( 'a',x:1 )   // trailing
            }
            """);
        var call = find(module.root(), Expr.Call.class, c -> c.name().text().equals("foo"));
        assertThat(Formatter.format(call, module.source(), null, OPTIONS)).isEqualTo("foo('a', x: 1)");
    }

    @Test
    void formatArgumentsOfLegacyDirective() {
        var module = Module.parse(Path.of("main.nf"), """
            process P {
                output:
                path  "*.txt", emit:   txt

                script:
                ''
            }
            """);
        var path = find(module.root(), Directive.class, d -> d.name().text().equals("path"));
        assertThat(path.args()).hasSize(2);
        assertThat(Formatter.format((Expr) path.args().get(0), module.source(), null, OPTIONS)).isEqualTo("\"*.txt\"");
        var emit = (Expr.NamedArg) path.args().get(1);
        assertThat(Formatter.format(emit.value(), module.source(), null, OPTIONS)).isEqualTo("txt");
    }

    @Test
    void formatMultiLineExpressionWithoutComments() {
        var module = Module.parse(Path.of("main.nf"), """
            workflow {
                    xs.each { v ->
                            // comment
                            println v

                            println v + 1
                    }
            }
            """);
        var call = find(module.root(), Expr.Call.class, c -> c.name().text().equals("each"));
        assertThat(Formatter.format(call, module.source(), null, OPTIONS)).isEqualTo("""
            xs.each { v ->
              println(v)

              println(v + 1)
            }""");
    }

    @Test
    void formatConfigExpression() {
        var config = ConfigModule.parse(Path.of("nextflow.config"), "process.memory = {  2.GB*task.attempt }\n");
        var closure = find(config.root(), Expr.Closure.class, c -> true);
        assertThat(Formatter.format(closure, config.source(), null, OPTIONS)).isEqualTo("{ 2.GB * task.attempt }");
    }

    @Test
    void formatTypeAsWritten() {
        var module = Module.parse(Path.of("main.nf"), """
            nextflow.enable.types = true
            def f(x: Map<String,List< Long >>?, y: java.nio.file.Path) {
            }
            """);
        var x = find(module.root(), Param.class, p -> p.name().text().equals("x"));
        var y = find(module.root(), Param.class, p -> p.name().text().equals("y"));
        assertThat(Formatter.format(x.type())).isEqualTo("Map<String, List<Long>>?");
        assertThat(Formatter.format(y.type())).isEqualTo("java.nio.file.Path");
    }

    @Test
    void formatMethodChainAsTheFormatter() {
        var module = Module.parse(Path.of("/nf-test/main.nf").toAbsolutePath(), """
            workflow {
                channel.of(1, 2)
                    .map { v -> v * 2 }
                    .view()
                channel.of(1).map { v -> v }.view()
            }
            """);
        var analysis = new ScriptAnalysis(Stdlib.standard(), path -> null, Path.of("/nf-test").toAbsolutePath(), LibIndex.EMPTY);
        analysis.add(List.of(module));
        analysis.analyze();
        var resolution = analysis.resolution(module);
        var chains = new ArrayList<Expr.Call>();
        Nodes.walk(module.root(), node -> {
            if( node instanceof Expr.Call c && c.name().text().equals("view") )
                chains.add(c);
            return true;
        });
        // the root of a chain is the call of a namespace, which the resolution tells
        assertThat(Formatter.format(chains.get(0), module.source(), resolution, OPTIONS)).isEqualTo("""
            channel.of(1, 2)
              .map { v -> v * 2 }
              .view()""");
        assertThat(Formatter.format(chains.get(1), module.source(), resolution, OPTIONS)).isEqualTo("channel.of(1).map { v -> v }.view()");
    }

    /**
     * Each expression statement of a formatted file prints as in the file,
     * up to indentation, except the DSL statements of an output block.
     */
    @Test
    void formatExpressionsAsTheFileFormatter() throws IOException {
        List<Path> corpus;
        try( Stream<Path> files = Stream.concat(Files.walk(Golden.ROOT.resolve("parse")), Files.walk(Path.of("../../tests"))) ) {
            corpus = files.filter(f -> Files.isRegularFile(f) && f.toString().endsWith(".nf")).sorted().toList();
        }
        var root = Path.of("/nf-test").toAbsolutePath();
        var count = 0;
        var failures = new ArrayList<String>();
        for( var file : corpus ) {
            var original = Module.parse(root.resolve("main.nf"), Golden.read(file));
            if( !original.isWellFormed() )
                continue;
            var analysis = new ScriptAnalysis(Stdlib.standard(), path -> null, root, LibIndex.EMPTY);
            analysis.add(List.of(original));
            analysis.analyze();
            var formatted = Formatter.format(original.root(), analysis.resolution(original), OPTIONS);
            if( !formatted.isValid() )
                continue;
            var module = Module.parse(root.resolve("main.nf"), formatted.text());
            var analysis2 = new ScriptAnalysis(Stdlib.standard(), path -> null, root, LibIndex.EMPTY);
            analysis2.add(List.of(module));
            analysis2.analyze();
            var resolution = analysis2.resolution(module);
            var parents = Nodes.parents(module.root(), module.root().nodeCount());
            var source = module.source();
            Nodes.walk(module.root(), node -> {
                if( node instanceof Decl.Output )
                    return false;
                if( node instanceof Stmt.ExprStmt stmt && parents.get(stmt) instanceof Block ) {
                    var expected = unindent(source.text(stmt.expr().span()));
                    if( !expected.contains("//") && !expected.contains("/*") ) {
                        var actual = unindent(Formatter.format(stmt.expr(), source, resolution, OPTIONS));
                        if( !expected.equals(actual) )
                            failures.add(file + ":\n" + expected + "\n--- printed as:\n" + actual);
                    }
                }
                return true;
            });
            count++;
        }
        assertThat(count).isGreaterThan(100);
        assertThat(failures).isEmpty();
    }

    private static String unindent(String text) {
        return text.lines().map(String::strip).filter(line -> !line.isEmpty()).collect(Collectors.joining("\n"));
    }
}
