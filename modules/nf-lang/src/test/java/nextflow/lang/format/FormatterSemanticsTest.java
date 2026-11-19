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

import org.junit.jupiter.api.Test;

import static nextflow.lang.format.FormatterTestUtils.assertFormat;
import static nextflow.lang.format.FormatterTestUtils.assertFormatted;
import static nextflow.lang.format.FormatterTestUtils.formatConfig;
import static org.assertj.core.api.Assertions.assertThat;

/**
 * Formatting must not change the meaning of the code, and formatting the
 * output again must not change it.
 */
class FormatterSemanticsTest {

    @Test
    void printClassNamesAsWritten() {
        assertFormatted("""
            def a = Double.isNaN(x)
            def b = new LinkedHashMap()
            def c = x as Double
            def d = y instanceof Long
            def e = new Object()
            def f = BigDecimal.ONE
            def g = [1] as ArrayList<Integer>
            """);
    }

    @Test
    void printTypeAnnotationsAsWritten() {
        assertFormat(
            """
            def f(Double x, Long y, ArrayList<Map<String,Object>> z) {
                int n = 1
                long m = 2
            }
            """,
            """
            def f(x: Double, y: Long, z: ArrayList<Map<String, Object>>) {
                def n: int = 1
                def m: long = 2
            }
            """
        );
    }

    @Test
    void dropObjectTypeAnnotation() {
        assertFormat(
            """
            def f(Object x) {
                Object y = x
            }
            """,
            """
            def f(x) {
                def y = x
            }
            """
        );
    }

    @Test
    void printCatchTypeAsWritten() {
        assertFormat(
            """
            try { foo() } catch( java.nio.file.NoSuchFileException e ) { bar() }
            """,
            """
            try {
                foo()
            }
            catch (e: java.nio.file.NoSuchFileException) {
                bar()
            }
            """
        );
    }

    @Test
    void keepArrowOfClosureWithoutParameters() {
        assertFormatted("""
            def f = { -> 1 }
            def g = { -> }
            def h = { it }
            """);
    }

    @Test
    void keepConfigNamesQuotedWhenNeeded() {
        var source = """
            params.'if' = 1
            params {
                'in' = 2
            }
            process {
                withName: 'A\\\\.B' {
                    cpus = 1
                }
                withLabel: "it's" {
                    cpus = 2
                }
            }
            """;
        assertThat(formatConfig(source)).isEqualTo(source);
    }

    @Test
    void normalizeSafeConfigSelectorNames() {
        assertThat(formatConfig("""
            process {
                withName: ".*:FOO\\$" {
                    cpus = 1
                }
            }
            """)).isEqualTo("""
            process {
                withName: '.*:FOO$' {
                    cpus = 1
                }
            }
            """);
    }

    @Test
    void doNotWrapParenthesizedChainRoot() {
        assertFormat(
            """
            x = (1..abund.size()).collect { n ->
                n
            }.join(" ")
            """,
            """
            x = (1..abund.size())
                .collect { n ->
                    n
                }
                .join(" ")
            """
        );
    }

    @Test
    void wrapChainWhoseClosureIsExpanded() {
        assertFormat(
            """
            ch = channel.of(1).map { v -> def y = v; y }.filter { it > 1 }
            """,
            """
            ch = channel.of(1)
                .map { v ->
                    def y = v
                    y
                }
                .filter { it > 1 }
            """
        );
    }

    @Test
    void doNotWrapChainWhoseRootIsMultiLine() {
        assertFormatted("""
            x = [
                1,
                2,
            ].collect { it * 2 }.sum()
            """);
    }

}
