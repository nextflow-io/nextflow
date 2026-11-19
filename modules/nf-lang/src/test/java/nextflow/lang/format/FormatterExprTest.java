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

import java.nio.file.Path;
import java.util.ArrayList;
import java.util.function.Predicate;

import nextflow.lang.ast.Directive;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.Nodes;
import nextflow.lang.ast.Param;
import nextflow.lang.resolve.ConfigModule;
import nextflow.lang.resolve.Module;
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
        assertThat(Formatter.format(call, module.source(), OPTIONS)).isEqualTo("foo('a', x: 1)");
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
        assertThat(Formatter.format((Expr) path.args().get(0), module.source(), OPTIONS)).isEqualTo("\"*.txt\"");
        var emit = (Expr.NamedArg) path.args().get(1);
        assertThat(Formatter.format(emit.value(), module.source(), OPTIONS)).isEqualTo("txt");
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
        assertThat(Formatter.format(call, module.source(), OPTIONS)).isEqualTo("""
            xs.each { v ->
              println(v)

              println(v + 1)
            }""");
    }

    @Test
    void formatConfigExpression() {
        var config = ConfigModule.parse(Path.of("nextflow.config"), "process.memory = {  2.GB*task.attempt }\n");
        var closure = find(config.root(), Expr.Closure.class, c -> true);
        assertThat(Formatter.format(closure, config.source(), OPTIONS)).isEqualTo("{ 2.GB * task.attempt }");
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
}
