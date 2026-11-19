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
package nextflow.lang.types;

import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;

/**
 * A type in Nextflow's type system. Types are values: structural types are
 * equal if their parts are equal, nominal types if they have the same
 * {@link TypeDecl} (compared by identity) and type arguments, and type
 * variables by identity.
 *
 * <p>Standard types are normalized: {@code java.util.List}, {@code ArrayList}
 * and {@code nextflow.script.types.shim.List} are all the {@code List}
 * declaration. Nullability is kept for display and for the checks that
 * Nextflow makes on it (optional record fields and params).
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public sealed interface Type permits Type.Special, Type.ClassType, Type.TypeVar, Type.FunctionType, Type.TupleType, Type.RecordType {

    boolean nullable();

    /**
     * The same type, nullable or not. Types that cannot be nullable are
     * unchanged.
     */
    Type withNullable(boolean nullable);

    /**
     * The type as shown in messages, such as {@code List<Integer>},
     * {@code (E) -> R} or {@code Integer?}.
     */
    String display();

    /** {@code ?}: the dynamic type (an untyped value), assignable to and from any type. */
    Special UNKNOWN = Special.UNKNOWN;

    /**
     * {@code ?}: the type {@code Object} as declared (e.g. {@code x: Object}, a
     * stdlib method returning {@code Object}, or a wildcard type argument of a
     * stdlib declaration; a {@code ?} written in a script is untyped). Any
     * value can be assigned to it, but unlike {@link #UNKNOWN} its members and
     * operators are not known, so using them is an error.
     */
    Special OBJECT = Special.OBJECT;

    /** The type of {@code null}. */
    Special NULL = Special.NULL;

    /** The result of a function that returns nothing. */
    Special VOID = Special.VOID;

    /** The types without structure. */
    enum Special implements Type {
        UNKNOWN("?"), OBJECT("?"), NULL("null"), VOID("void");

        private final String display;

        Special(String display) {
            this.display = display;
        }

        @Override
        public boolean nullable() {
            return this != VOID;
        }

        @Override
        public Special withNullable(boolean nullable) {
            return this;
        }

        @Override
        public String display() {
            return display;
        }

        @Override
        public String toString() {
            return display;
        }
    }

    /**
     * A nominal type: a standard type, namespace, DSL scope or Java class, or a
     * record or enum declared in a script. A raw reference to a generic type
     * (e.g. {@code Map} in {@code List<Map>}) has no arguments.
     */
    record ClassType(TypeDecl decl, List<Type> args, boolean nullable) implements Type {
        public ClassType {
            args = List.copyOf(args);
        }

        public ClassType(TypeDecl decl, List<Type> args) {
            this(decl, args, false);
        }

        public ClassType(TypeDecl decl) {
            this(decl, List.of(), false);
        }

        public boolean isRaw() {
            return args.isEmpty() && !decl.typeParams().isEmpty();
        }

        @Override
        public ClassType withNullable(boolean nullable) {
            return nullable == this.nullable ? this : new ClassType(decl, args, nullable);
        }

        @Override
        public String display() {
            var name = decl.name();
            if( !args.isEmpty() )
                name += args.stream().map(Type::display).collect(Collectors.joining(", ", "<", ">"));
            return suffix(name, nullable);
        }

        @Override
        public String toString() {
            return display();
        }
    }

    /**
     * A type parameter of a declaration or method, such as {@code E} in
     * {@code List<E>} or {@code R} in {@code <R> map(Function<E,R>)}.
     * Compared by identity: each declared type parameter has one instance.
     */
    final class TypeVar implements Type {

        private final String name;
        private final String owner;

        public TypeVar(String name, String owner) {
            this.name = name;
            this.owner = owner;
        }

        public String name() {
            return name;
        }

        /** The declaration that declares this type parameter, for debugging. */
        public String owner() {
            return owner;
        }

        @Override
        public boolean nullable() {
            return false;
        }

        @Override
        public TypeVar withNullable(boolean nullable) {
            return this;
        }

        @Override
        public String display() {
            return name;
        }

        @Override
        public String toString() {
            return owner + "." + name;
        }
    }

    /**
     * {@code (A, B) -> R}: a functional interface (Java {@code Function},
     * {@code Predicate}, ...) or a closure.
     *
     * <p>A Groovy {@code Closure} parameter of a legacy declaration accepts a
     * closure with any parameters: {@code anyParams} is true and
     * {@code params} is empty. It is shown as {@code Closure} or
     * {@code Closure<R>}, as before.
     */
    record FunctionType(List<Type> params, Type result, boolean anyParams) implements Type {
        public FunctionType {
            params = List.copyOf(params);
        }

        public FunctionType(List<Type> params, Type result) {
            this(params, result, false);
        }

        /** A closure with any parameters and the given result. */
        public static FunctionType closure(Type result) {
            return new FunctionType(List.of(), result, true);
        }

        @Override
        public boolean nullable() {
            return false;
        }

        @Override
        public FunctionType withNullable(boolean nullable) {
            return this;
        }

        @Override
        public String display() {
            if( anyParams )
                return result == UNKNOWN ? "Closure" : "Closure<" + result.display() + ">";
            var ps = params.stream().map(Type::display).collect(Collectors.joining(", ", "(", ")"));
            return ps + " -> " + (result == VOID ? "()" : result.display());
        }

        @Override
        public String toString() {
            return display();
        }
    }

    /**
     * {@code Tuple<A, B, ...>}. No components means a tuple with unknown
     * components ({@code Tuple}).
     */
    record TupleType(List<Type> components, boolean nullable) implements Type {
        public TupleType {
            components = List.copyOf(components);
        }

        public TupleType(List<Type> components) {
            this(components, false);
        }

        @Override
        public TupleType withNullable(boolean nullable) {
            return nullable == this.nullable ? this : new TupleType(components, nullable);
        }

        @Override
        public String display() {
            var name = components.isEmpty()
                ? "Tuple"
                : components.stream().map(Type::display).collect(Collectors.joining(", ", "Tuple<", ">"));
            return suffix(name, nullable);
        }

        @Override
        public String toString() {
            return display();
        }
    }

    /**
     * A record type known by its fields, such as the type of
     * {@code record(id: 'a')} or the sum of two records. Fields keep their
     * order for display. A record with no fields is {@code Record}, the type of
     * any record.
     */
    record RecordType(Map<String,Type> fields, boolean nullable) implements Type {
        public RecordType {
            fields = Collections.unmodifiableMap(new LinkedHashMap<>(fields));
        }

        public RecordType(Map<String,Type> fields) {
            this(fields, false);
        }

        @Override
        public RecordType withNullable(boolean nullable) {
            return nullable == this.nullable ? this : new RecordType(fields, nullable);
        }

        @Override
        public String display() {
            if( fields.isEmpty() )
                return suffix("Record", nullable);
            var builder = new StringBuilder("Record {\n");
            fields.forEach((name, type) -> {
                builder.append("    ").append(name).append(": ").append(type.display()).append('\n');
            });
            builder.append('}');
            return suffix(builder.toString(), nullable);
        }

        @Override
        public String toString() {
            return display();
        }
    }

    private static String suffix(String name, boolean nullable) {
        return nullable ? name + "?" : name;
    }
}
