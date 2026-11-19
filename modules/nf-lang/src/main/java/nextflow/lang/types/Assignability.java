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

import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;

import nextflow.script.types.ParamsMap;
import nextflow.script.types.Record;
import nextflow.script.types.Tuple;

/**
 * Nextflow's rules for assigning, comparing and showing types: a port of
 * the former {@code nextflow.script.dsl.Types} onto the Groovy-free type model.
 *
 * <p>The former rules worked on Groovy class nodes, so some distinctions of
 * the model are mapped back to them: {@link Type#UNKNOWN} is an untyped value
 * (Groovy's dynamic type), {@link Type#OBJECT} is a declared {@code Object} or
 * a wildcard type argument, and a {@link Type.TypeVar} is an unbound type
 * parameter, which behaves like {@code Object}. Class identity is by name, as
 * for class nodes, and standard types are compared after normalization.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class Assignability {

    private static final String OBJECT_NAME = "java.lang.Object";
    private static final String RECORD_NAME = Record.class.getName();
    private static final String TUPLE_NAME = Tuple.class.getName();
    private static final String CLOSURE_NAME = "groovy.lang.Closure";

    private Assignability() {}

    /**
     * True for an untyped value, or a value of a class whose members are not
     * known (e.g. a class in {@code lib/}), which is checked as untyped.
     */
    public static boolean isDynamic(Type type) {
        return type == Type.UNKNOWN
            || type instanceof Type.ClassType ct && ct.decl().kind() == TypeDecl.Kind.OPAQUE;
    }

    /**
     * True for a type that any value can be assigned to: an untyped value, a
     * declared {@code Object}, or an unbound type parameter.
     */
    public static boolean isObject(Type type) {
        return isDynamic(type) || type == Type.OBJECT || type instanceof Type.TypeVar
            || type instanceof Type.ClassType ct && ct.decl().javaClass() == Object.class;
    }

    /**
     * True if a type is nullable as declared (e.g. {@code String?}). An
     * untyped value is not.
     */
    public static boolean isNullable(Type type) {
        if( type instanceof Type.ClassType || type instanceof Type.TupleType || type instanceof Type.RecordType )
            return type.nullable();
        return false;
    }

    /** True for {@code Record}, a record known by its fields, or a record type of a script. */
    public static boolean isRecord(Type type) {
        return type instanceof Type.RecordType
            || type instanceof Type.ClassType ct && ct.decl().kind() == TypeDecl.Kind.RECORD;
    }

    /** True for the type of {@code params}, with or without declared params. */
    public static boolean isParams(Type type) {
        return type instanceof Type.ClassType ct && ct.decl().javaClass() == ParamsMap.class;
    }

    /** True for an included pipeline's params, a record type made from its params block. */
    public static boolean isPipelineParams(Type type) {
        return type instanceof Type.ClassType ct
            && ct.decl().kind() == TypeDecl.Kind.RECORD
            && ct.decl().node() instanceof nextflow.lang.ast.Decl.Params;
    }

    /**
     * The fields of a record type or of {@code params}, in declaration
     * order, or an empty map.
     */
    public static Map<String,Type> fields(Type type) {
        if( type instanceof Type.RecordType rt )
            return rt.fields();
        if( type instanceof Type.ClassType ct && (ct.decl().kind() == TypeDecl.Kind.RECORD || isParams(ct)) ) {
            var result = new LinkedHashMap<String,Type>();
            for( var p : ct.decl().properties() )
                result.putIfAbsent(p.name(), p.type());
            return result;
        }
        return Map.of();
    }

    /**
     * Determine whether a source type can be assigned to a target type.
     *
     * @param target
     * @param source
     * @param checkGenerics
     */
    public static boolean isAssignableFrom(Type target, Type source, boolean checkGenerics) {
        if( isObject(target) || isDynamic(source) )
            return true;
        if( isRecord(target) && (isParams(source) || isRecord(source)) )
            return isAssignableFromRecord(target, source);
        return isAssignableFrom0(target, source)
            && (!checkGenerics || isAssignableFrom(args(target), args(source)));
    }

    public static boolean isAssignableFrom(Type target, Type source) {
        return isAssignableFrom(target, source, true);
    }

    private static boolean isAssignableFromRecord(Type target, Type source) {
        var sourceFields = fields(source);
        for( var entry : fields(target).entrySet() ) {
            if( isNullable(entry.getValue()) )
                continue;
            var sourceType = sourceFields.get(entry.getKey());
            if( sourceType == null || !isAssignableFrom(entry.getValue(), sourceType) )
                return false;
        }
        return true;
    }

    private static boolean isAssignableFrom0(Type target, Type source) {
        if( className(target).equals(className(source)) )
            return true;
        var t = javaClass(target);
        var s = javaClass(source);
        return t != null && s != null && isAssignableFrom(t, s);
    }

    /**
     * Determine whether a class can be assigned to another, after
     * normalization. An {@code Integer} can be assigned to a {@code Float}.
     *
     * @param target
     * @param source
     */
    public static boolean isAssignableFrom(Class<?> target, Class<?> source) {
        target = Stdlib.normalize(target);
        source = Stdlib.normalize(source);
        if( target == nextflow.script.types.shim.Float.class && source == nextflow.script.types.shim.Integer.class )
            return true;
        return target.isAssignableFrom(source);
    }

    private static boolean isAssignableFrom(List<Type> a, List<Type> b) {
        if( a == null || b == null )
            return true;
        if( a.size() != b.size() )
            return false;
        for( int i = 0; i < a.size(); i++ ) {
            // a wildcard target or an unresolved source (e.g. `?` in `Channel<?>`,
            // `E` in `List<E>`) matches any element type
            if( a.get(i) == Type.OBJECT || b.get(i) == Type.OBJECT || b.get(i) instanceof Type.TypeVar )
                continue;
            if( !isAssignableFrom(a.get(i), b.get(i)) )
                return false;
        }
        return true;
    }

    /**
     * Determine whether two types can be compared for equality.
     *
     * Any two records are comparable. Otherwise, one type must be
     * assignable to the other and the type arguments must be pairwise
     * comparable.
     *
     * @param a
     * @param b
     */
    public static boolean isComparable(Type a, Type b) {
        if( isObject(a) || isObject(b) )
            return true;
        if( isRecord(a) || isRecord(b) )
            return isRecord(a) && isRecord(b);
        return (isAssignableFrom(a, b, false) || isAssignableFrom(b, a, false))
            && isComparable(args(a), args(b));
    }

    private static boolean isComparable(List<Type> a, List<Type> b) {
        if( a == null || b == null )
            return true;
        if( a.size() != b.size() )
            return false;
        for( int i = 0; i < a.size(); i++ ) {
            var x = a.get(i);
            var y = b.get(i);
            if( x == Type.OBJECT || y == Type.OBJECT || x instanceof Type.TypeVar || y instanceof Type.TypeVar )
                continue;
            if( !isComparable(x, y) )
                return false;
        }
        return true;
    }

    /**
     * Determine whether two types are equal, ignoring nullability and the
     * fields of records.
     *
     * @param a
     * @param b
     */
    public static boolean isEqual(Type a, Type b) {
        if( a == null || b == null )
            return false;
        // an unbound type parameter has itself as type argument
        if( a instanceof Type.TypeVar || b instanceof Type.TypeVar )
            return a instanceof Type.TypeVar x && b instanceof Type.TypeVar y && x.name().equals(y.name());
        return isEqual0(a, b) && isEqual(args(a), args(b));
    }

    private static boolean isEqual0(Type a, Type b) {
        if( className(a).equals(className(b)) )
            return true;
        var x = javaClass(a);
        var y = javaClass(b);
        return x != null && y != null && Stdlib.normalize(x).equals(Stdlib.normalize(y));
    }

    private static boolean isEqual(List<Type> a, List<Type> b) {
        if( a == null && b == null )
            return true;
        if( a == null || b == null || a.size() != b.size() )
            return false;
        for( int i = 0; i < a.size(); i++ ) {
            if( !isEqual(a.get(i), b.get(i)) )
                return false;
        }
        return true;
    }

    /**
     * The type arguments of a type, or null if it has none (a raw or
     * non-generic type).
     */
    static List<Type> args(Type type) {
        if( type instanceof Type.ClassType ct )
            return ct.args().isEmpty() ? null : ct.args();
        if( type instanceof Type.TupleType tt )
            return tt.components().isEmpty() ? null : tt.components();
        return null;
    }

    /** The name of the class of a type, which identifies it as in a Groovy class node. */
    private static String className(Type type) {
        if( type instanceof Type.ClassType ct )
            return ct.decl().qualifiedName();
        if( type instanceof Type.RecordType )
            return RECORD_NAME;
        if( type instanceof Type.TupleType )
            return TUPLE_NAME;
        if( type instanceof Type.FunctionType ft )
            return ft.anyParams() ? CLOSURE_NAME : "java.util.function.Function" + ft.params().size();
        if( type == Type.VOID )
            return "void";
        return OBJECT_NAME;
    }

    /** The Java class of a type, or null if it is not a class (e.g. a record type of a script). */
    private static Class<?> javaClass(Type type) {
        if( type instanceof Type.ClassType ct )
            return ct.decl().javaClass();
        if( type instanceof Type.RecordType )
            return Record.class;
        if( type instanceof Type.TupleType )
            return Tuple.class;
        if( type instanceof Type.FunctionType )
            return null;
        if( type == Type.VOID )
            return void.class;
        return Object.class;
    }

    // -- display

    /**
     * The display name of a type, as in Nextflow's messages.
     *
     * @param type
     */
    public static String getName(Type type) {
        if( type == null )
            return "?";
        if( type instanceof Type.FunctionType ft && !ft.anyParams() )
            return getName(ft.params(), ft.result());
        if( type instanceof Type.RecordType rt )
            return recordName(rt);
        return typeName(type);
    }

    /**
     * The display name of a function type.
     *
     * @param params
     * @param result
     */
    public static String getName(List<Type> params, Type result) {
        return params.stream().map(Assignability::getName).collect(Collectors.joining(", ", "(", ")"))
            + " -> "
            + (result == Type.VOID ? "()" : getName(result));
    }

    private static String recordName(Type.RecordType type) {
        if( type.fields().isEmpty() )
            return "Record";
        var builder = new StringBuilder("Record {\n");
        type.fields().forEach((name, t) -> {
            builder.append("    ").append(name).append(": ").append(typeName(t)).append('\n');
        });
        builder.append('}');
        return builder.toString();
    }

    private static String typeName(Type type) {
        // TODO(java21): pattern switch
        if( type instanceof Type.TypeVar tv )
            return tv.name();
        if( type instanceof Type.ClassType ct ) {
            var name = ct.decl().javaClass() == Object.class ? "?" : ct.decl().name();
            return suffix(name + argNames(ct.args()), ct.nullable());
        }
        if( type instanceof Type.TupleType tt )
            return suffix("Tuple" + argNames(tt.components()), tt.nullable());
        if( type instanceof Type.RecordType rt )
            return suffix("Record", rt.nullable());
        if( type instanceof Type.FunctionType ft ) {
            if( !ft.anyParams() )
                return getName(ft.params(), ft.result());
            return ft.result() == Type.UNKNOWN ? "Closure" : "Closure<" + getName(ft.result()) + ">";
        }
        if( type == Type.VOID )
            return "void";
        return "?";
    }

    private static String argNames(List<Type> args) {
        if( args.isEmpty() )
            return "";
        return args.stream().map(Assignability::getName).collect(Collectors.joining(", ", "<", ">"));
    }

    private static String suffix(String name, boolean nullable) {
        return nullable ? name + "?" : name;
    }
}
