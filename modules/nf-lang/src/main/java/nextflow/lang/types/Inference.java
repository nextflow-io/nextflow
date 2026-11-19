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

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Generic type inference: the type parameters of a receiver and of a
 * method, bound from the call arguments. A port of the generics functions of
 * the former {@code TypeCheckingUtils}.
 *
 * <p>As in the former checker, type parameters are bound by name (Groovy's
 * {@code GenericsTypeName}), so an inherited method sees the type arguments of
 * the receiver if its owner names its type parameters the same way.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
final class Inference {

    private Inference() {}

    /**
     * The type parameters of a type bound to its type arguments, by name, or
     * an empty map for a raw or non-generic type.
     *
     * @param type
     */
    static Map<String,Type> placeholders(Type type) {
        var result = new HashMap<String,Type>();
        if( type instanceof Type.ClassType ct && !ct.args().isEmpty() ) {
            var params = ct.decl().typeParams();
            for( int i = 0; i < params.size() && i < ct.args().size(); i++ )
                result.putIfAbsent(params.get(i).name(), ct.args().get(i));
        }
        else if( type instanceof Type.TypeVar tv ) {
            result.put(tv.name(), tv);
        }
        return result;
    }

    /**
     * Replace the type parameters in a type with the types they are bound to,
     * by name. Unbound type parameters are kept.
     *
     * @param spec
     * @param type
     */
    static Type apply(Map<String,Type> spec, Type type) {
        if( spec.isEmpty() || type == null )
            return type;
        // TODO(java21): pattern switch
        if( type instanceof Type.TypeVar tv ) {
            var result = spec.get(tv.name());
            return result != null ? result : tv;
        }
        if( type instanceof Type.ClassType ct ) {
            if( ct.args().isEmpty() )
                return ct;
            return new Type.ClassType(ct.decl(), apply(spec, ct.args()), ct.nullable());
        }
        if( type instanceof Type.FunctionType ft )
            return new Type.FunctionType(apply(spec, ft.params()), apply(spec, ft.result()), ft.anyParams());
        if( type instanceof Type.TupleType tt ) {
            if( tt.components().isEmpty() )
                return tt;
            return new Type.TupleType(apply(spec, tt.components()), tt.nullable());
        }
        return type;
    }

    static List<Type> apply(Map<String,Type> spec, List<Type> types) {
        var result = new ArrayList<Type>(types.size());
        for( var t : types )
            result.add(apply(spec, t));
        return result;
    }

    /**
     * True if a type has a type parameter that is not bound, such as an empty
     * list {@code []} ({@code List<E>}).
     *
     * @param type
     */
    static boolean hasUnbound(Type type) {
        // TODO(java21): pattern switch
        if( type instanceof Type.TypeVar )
            return true;
        if( type instanceof Type.ClassType ct )
            return ct.args().stream().anyMatch(Inference::hasUnbound);
        if( type instanceof Type.TupleType tt )
            return tt.components().stream().anyMatch(Inference::hasUnbound);
        if( type instanceof Type.FunctionType ft )
            return ft.params().stream().anyMatch(Inference::hasUnbound) || hasUnbound(ft.result());
        return false;
    }

    /** True for a functional interface (a closure param with known params). */
    static boolean isFunctional(Type type) {
        return type instanceof Type.FunctionType ft && !ft.anyParams();
    }

    /** The type arguments that type parameters can be bound from. */
    private static List<Type> genericArgs(Type type) {
        if( type instanceof Type.ClassType ct )
            return ct.args().isEmpty() ? null : ct.args();
        if( type instanceof Type.TupleType tt )
            return tt.components().isEmpty() ? null : tt.components();
        if( type instanceof Type.FunctionType ft ) {
            var result = new ArrayList<>(ft.params());
            result.add(ft.result());
            return result;
        }
        return null;
    }

    /**
     * Infer the bindings of type parameters from a source type and a target
     * type: given {@code Path} and {@code T}, bind {@code T} to {@code Path};
     * given {@code List<Path>} and {@code Iterable<R>}, bind {@code R} to
     * {@code Path} (by position of the type arguments).
     *
     * @param connections
     * @param type
     * @param target
     */
    static void extractConnections(Map<String,Type> connections, Type type, Type target) {
        if( type == null || target == null || type == target )
            return;
        if( !(target instanceof Type.TypeVar) && genericArgs(target) == null )
            return;
        if( target instanceof Type.TypeVar tv ) {
            connections.put(tv.name(), type);
        }
        else if( Assignability.isAssignableFrom(target, type, false) ) {
            var usage = genericArgs(type);
            var declaration = genericArgs(target);
            if( usage == null || declaration == null || declaration.isEmpty() || usage.size() != declaration.size() )
                return;
            for( int i = 0; i < usage.size(); i++ ) {
                var di = declaration.get(i);
                if( di instanceof Type.TypeVar tv )
                    connections.put(tv.name(), usage.get(i));
                else if( di != Type.OBJECT )
                    extractConnections(connections, usage.get(i), di);
            }
        }
    }

    /**
     * Apply bindings inferred from call arguments to the unbound entries of
     * a placeholders mapping.
     *
     * @param connections
     * @param placeholders
     */
    static void applyConnections(Map<String,Type> connections, Map<String,Type> placeholders) {
        if( connections.isEmpty() )
            return;
        for( var entry : placeholders.entrySet() ) {
            if( !(entry.getValue() instanceof Type.TypeVar tv) )
                continue;
            var newValue = connections.get(tv.name());
            if( newValue == null || newValue == tv )
                continue;
            if( !(newValue instanceof Type.TypeVar) || newValue != placeholders.get(tv.name()) )
                entry.setValue(newValue);
        }
    }

    /**
     * The params of a method for the given number of arguments, with the
     * vararg param repeated as needed (like Groovy).
     *
     * @param params
     * @param argCount
     */
    static List<ParamDecl> expandVarargs(List<ParamDecl> params, int argCount) {
        if( params.isEmpty() || !params.get(params.size() - 1).vararg() )
            return params;
        if( argCount < params.size() - 1 )
            return params;
        var result = new ArrayList<ParamDecl>(argCount);
        int varargIndex = params.size() - 1;
        var vararg = params.get(varargIndex);
        var element = new ParamDecl(vararg.name(), vararg.type());
        for( int i = 0; i < varargIndex; i++ )
            result.add(params.get(i));
        for( int i = varargIndex; i < argCount; i++ )
            result.add(element);
        return result;
    }

    /**
     * The params that correspond to the given number of arguments, omitting
     * optional params from right to left (like Groovy).
     *
     * @param params
     * @param argCount
     */
    static List<ParamDecl> paramsForArguments(List<ParamDecl> params, int argCount) {
        int omitted = params.size() - argCount;
        if( omitted <= 0 )
            return params;
        var result = new ArrayList<>(params);
        for( int i = result.size() - 1; i >= 0 && omitted > 0; i-- ) {
            if( result.get(i).optional() ) {
                result.remove(i);
                omitted--;
            }
        }
        return result;
    }

    /** The number of params without a default value. */
    static int requiredCount(List<ParamDecl> params) {
        return (int) params.stream().filter(p -> !p.optional()).count();
    }

    /**
     * The type with the given type arguments, e.g. {@code Channel<T>} for
     * {@code Channel<E>} and {@code T}. A record or tuple type has no type
     * parameters, so it is returned without them.
     *
     * @param type
     * @param args
     */
    static Type makeType(Type type, Type... args) {
        if( type instanceof Type.ClassType ct )
            return new Type.ClassType(ct.decl(), List.of(args));
        if( type instanceof Type.TupleType )
            return new Type.TupleType(List.of(args));
        return type;
    }

    /**
     * The element type of a type with one type argument, or the unknown type
     * if the element type is a wildcard or unbound.
     *
     * @param type
     */
    static Type elementType(Type type) {
        List<Type> args = null;
        if( type instanceof Type.ClassType ct )
            args = ct.args();
        else if( type instanceof Type.TupleType tt )
            args = tt.components();
        if( args == null || args.size() != 1 )
            return Type.UNKNOWN;
        // a wildcard or unbound element type is unknown, not Object -- `Channel<?>`
        // and `channel.empty()` should disable downstream checking like a raw `Channel`
        var result = args.get(0);
        if( result == Type.OBJECT || result instanceof Type.TypeVar )
            return Type.UNKNOWN;
        return result;
    }
}
