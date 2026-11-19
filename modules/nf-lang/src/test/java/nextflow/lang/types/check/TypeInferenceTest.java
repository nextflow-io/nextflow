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
package nextflow.lang.types.check;

import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.stream.Stream;

import nextflow.lang.types.Assignability;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.MethodSource;

import static nextflow.lang.types.check.TypeCheckingTestUtils.assertType;
import static nextflow.lang.types.check.TypeCheckingTestUtils.parseUntyped;
import static nextflow.lang.types.check.TypeCheckingTestUtils.type;
import static nextflow.lang.types.check.TypeCheckingTestUtils.typeOfLast;
import static org.assertj.core.api.Assertions.assertThat;
import static org.junit.jupiter.params.provider.Arguments.arguments;

/**
 * Specifies the types that the type checker infers for expressions.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class TypeInferenceTest {

    /** The type of the last statement of an untyped script, computed on demand. */
    private static nextflow.lang.types.Type untypedType(String source) {
        return typeOfLast(parseUntyped(source));
    }

    static Stream<Arguments> literals() {
        return Stream.of(
            arguments("true", Boolean.class),
            arguments("42", Integer.class),
            arguments("3.14", Float.class),
            arguments("'hello'", String.class),
            arguments("\"hello ${\"world!\"}\"", String.class),
            arguments("[1, 2, 3]", List.class),
            arguments("[a: 1, b: 2, c: 3]", Map.class)
        );
    }

    @ParameterizedTest
    @MethodSource("literals")
    void resolveTypeOfLiteral(String expr, Class<?> type) {
        assertType(untypedType(expr), type);
    }

    @Test
    void resolveReturnTypeOfFunctionCall() {
        assertType(untypedType("env('HELLO')"), String.class);
    }

    static Stream<Arguments> propertyAccesses() {
        return Stream.of(
            arguments("workflow.projectDir", Path.class),
            arguments("workflow.projectDir.name", String.class)
        );
    }

    @ParameterizedTest
    @MethodSource("propertyAccesses")
    void resolveTypeOfPropertyAccess(String expr, Class<?> type) {
        assertType(untypedType(expr), type);
    }

    @Test
    void resolveReturnTypeOfMethodCall() {
        assertType(untypedType("workflow.projectDir.exists()"), Boolean.class);
    }

    @Test
    void resolveOutputTypeOfProcessInvocation() {
        var type = type("""
            nextflow.enable.types = true

            process hello {
                input:
                target: String

                output:
                x = 'hello'
                y = target

                script:
                \"""
                \"""
            }

            workflow {
                hello('world')
            }
            """);
        assertThat(Assignability.fields(type)).containsKeys("x", "y");
    }

    @Test
    void resolveOutputTypeOfWorkflowInvocation() {
        var type = type("""
            nextflow.enable.types = true

            workflow hello {
                take:
                target: String

                emit:
                x = 'hello'
                y = target
            }

            workflow {
                hello('world')
            }
            """);
        assertThat(Assignability.fields(type)).containsKeys("x", "y");
    }
}
