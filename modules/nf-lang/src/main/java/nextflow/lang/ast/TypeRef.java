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
package nextflow.lang.ast;

import java.util.List;
import nextflow.lang.source.Span;

/**
 * A type as written in the source. Resolved to a type by the type checker.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public sealed interface TypeRef extends Node {

    /**
     * {@code Name}, {@code Name<A, B>}, {@code Name?}. A qualified name
     * ({@code java.util.Date}) is one dotted name.
     */
    record Named(int id, Span span, Name name, List<TypeRef> args, boolean nullable) implements TypeRef {
        public Named { args = List.copyOf(args); }

        /**
         * The name of the type, with a primitive type name replaced by its
         * standard type: {@code int}, {@code long}, {@code short}, and
         * {@code byte} are {@code Integer}, {@code float} and {@code double}
         * are {@code Float}, {@code boolean} is {@code Boolean}, and
         * {@code char} is {@code String}.
         */
        public String typeName() {
            var text = name.text();
            return switch (text) {
                case "int", "long", "short", "byte" -> "Integer";
                case "float", "double" -> "Float";
                case "boolean" -> "Boolean";
                case "char" -> "String";
                default -> text;
            };
        }
    }

    /**
     * {@code T[]}: a Groovy-style array type, only in the legacy type of a
     * declaration, parameter, or function of an untyped script.
     */
    record Array(int id, Span span, TypeRef element) implements TypeRef {}

    /** {@code ?} as a type argument. */
    record Wildcard(int id, Span span) implements TypeRef {}

    record Error(int id, Span span) implements TypeRef {}
}
