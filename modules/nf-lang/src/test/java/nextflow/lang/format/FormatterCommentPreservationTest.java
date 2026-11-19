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

import static nextflow.lang.format.FormatterTestUtils.DEFAULT;
import static nextflow.lang.format.FormatterTestUtils.assertFormat;
import static nextflow.lang.format.FormatterTestUtils.format;
import static nextflow.lang.format.FormatterTestUtils.formatConfig;
import static org.assertj.core.api.Assertions.assertThat;

/**
 * Comments in unusual places, which must be printed once and unchanged,
 * with output that formats to itself. The helpers check every comment.
 */
class FormatterCommentPreservationTest {

    @Test
    void wrapDirectiveInParenthesesForArgumentComments() {
        assertFormat(
            """
            process FOO {
                publishDir 'x', // p
                    mode: 'copy'
                ext args: 1, /* a */ b: 2

                script:
                "echo"
            }
            """,
            """
            process FOO {
                publishDir(
                    'x', // p
                    mode: 'copy'
                )
                ext(
                    args: 1, /* a */
                    b: 2,
                )

                script:
                "echo"
            }
            """
        );
    }

    @Test
    void putCommaBeforeTrailingCommentOfLastPositionalArgument() {
        assertFormat(
            """
            workflow {
                foo(
                    1, // one
                    x: 3, // three
                )
                bar(
                    1, // one
                    2, // two
                    x: 3,
                )
            }
            """,
            """
            workflow {
                foo(
                    1, // one
                    x: 3 // three
                )
                bar(
                    1, // one
                    2, // two
                    x: 3
                )
            }
            """
        );
    }

    @Test
    void preserveCommentsInBranchesWithoutBraces() {
        assertFormat(
            """
            workflow {
                if (x)
                    a() // a
                else
                    // before b
                    b() // b
            }
            """,
            """
            workflow {
                if (x) {
                    a() // a
                }
                else {
                    // before b
                    b()
                } // b
            }
            """
        );
    }

    @Test
    void preserveCommentsInClosures() {
        assertFormat(
            """
            workflow {
                c = { // empty
                }
                d = { /* inline */ }
                e = [1, 2].collect { v -> v + 1 } // trailing
            }
            """,
            """
            workflow {
                c = {
                    // empty
                }
                d = { /* inline */ }
                e = [1, 2].collect { v -> v + 1 } // trailing
            }
            """
        );
    }

    @Test
    void preserveCommentInsideClosureOfWrappedChain() {
        assertFormat(
            """
            workflow {
                e = [1, 2].collect { v ->
                    // in closure
                    v
                }.sum()
            }
            """,
            """
            workflow {
                e = [1, 2]
                    .collect { v ->
                        // in closure
                        v
                    }
                    .sum()
            }
            """
        );
    }

    @Test
    void printCommentsOfMultiCatchOnce() {
        var result = format("""
            def f() {
                try {
                    g()
                }
                catch (IllegalStateException | IOException e) {
                    // handle
                    h(e)
                }
            }
            """);
        assertThat(result).isEqualTo("""
            def f() {
                try {
                    g()
                }
                catch (e: IllegalStateException) {
                    h(e)
                }
                catch (e: IOException) {
                    // handle
                    h(e)
                }
            }
            """);
    }

    // a comment or constant on the line of the opening brace keeps the blank
    // lines above its declaration
    @Test
    void preserveCommentsAroundDeclarations() {
        assertFormat(
            """
            #!/usr/bin/env nextflow
            // header
            nextflow.enable.types = true // types

            record Sample { // record
                id: String // id
                // dangling field comment
            }

            enum Color { RED, // red
                GREEN }

            params {
                n: Integer = 1 // n
                // dangling param comment
            }

            workflow {
                println(params.n)
            }
            // end
            """,
            """
            #!/usr/bin/env nextflow
            // header
            nextflow.enable.types = true // types

            params {
                n: Integer = 1 // n
                // dangling param comment
            }

            workflow {
                println(params.n)
            }

            record Sample {
                // record
                id: String // id
                // dangling field comment
            }

            enum Color {
                RED, // red
                GREEN,
            }
            // end
            """,
            new FormattingOptions(4, true, false, false, true)
        );
    }

    @Test
    void doNotCopyTheTypeOfAVariableIntoABareOutput() {
        assertFormat(
            """
            nextflow.enable.types = true

            process P {
                input:
                r: Record

                output:
                r

                exec:
                (x) = [1]
            }
            """,
            """
            nextflow.enable.types = true

            process P {
                input:
                r: Record

                output:
                r

                exec:
                (x) = [1]
            }
            """
        );
    }

    @Test
    void printCallOfValueAsCallMethod() {
        assertFormat(
            """
            workflow {
                x = { 1 }()
                y = "m"()
            }
            """,
            """
            workflow {
                x = { 1 }.call()
                y = "m"()
            }
            """
        );
    }

    @Test
    void preserveCommentsInConfig() {
        var input = """
            // header
            plugins {
                id 'nf-schema' // schema
                // more plugins
            }

            process {
                'withName:FOO' {
                    cpus = 2
                }
                ext.'my-arg' = 1 // quoted
                errorStrategy = {
                    try {
                        task.exitStatus in [143] ? 'retry' : 'finish'
                    }
                    catch (java.io.IOException e) {
                        'ignore' // fallback
                    }
                }
            }
            // end
            """;
        var expected = """
            // header
            plugins {
                id 'nf-schema' // schema
                // more plugins
            }

            process {
                'withName:FOO' {
                    cpus = 2
                }
                ext.'my-arg' = 1 // quoted
                errorStrategy = {
                    try {
                        task.exitStatus in [143] ? 'retry' : 'finish'
                    }
                    catch (java.io.IOException e) {
                        'ignore' // fallback
                    }
                }
            }
            // end
            """;
        assertThat(formatConfig(input)).isEqualTo(expected);
        assertThat(formatConfig(expected)).isEqualTo(expected);
    }

    @Test
    void preserveCommentsInFileWithoutCode() {
        assertThat(format("// only a comment\n")).isEqualTo("// only a comment\n");
        assertThat(formatConfig("/* only a comment */\n")).isEqualTo("/* only a comment */\n");
        assertThat(format("", DEFAULT)).isEqualTo("");
    }

}
