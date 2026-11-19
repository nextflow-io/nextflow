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

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/**
 * Operations on types: substitution of type parameters, supertypes, and the
 * members of a type as seen from a receiver.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class Types {

    private Types() {}

    /**
     * Replace the type variables in a type with the types they are bound to.
     * Unbound type variables are kept.
     *
     * @param type
     * @param bindings
     */
    public static Type substitute(Type type, Map<Type.TypeVar,Type> bindings) {
        if( bindings.isEmpty() )
            return type;
        if( type instanceof Type.TypeVar tv )
            return bindings.getOrDefault(tv, tv);
        if( type instanceof Type.ClassType ct ) {
            if( ct.args().isEmpty() )
                return ct;
            return new Type.ClassType(ct.decl(), substitute(ct.args(), bindings), ct.nullable());
        }
        if( type instanceof Type.FunctionType ft )
            return new Type.FunctionType(substitute(ft.params(), bindings), substitute(ft.result(), bindings), ft.anyParams());
        if( type instanceof Type.TupleType tt )
            return new Type.TupleType(substitute(tt.components(), bindings), tt.nullable());
        if( type instanceof Type.RecordType rt ) {
            var fields = new LinkedHashMap<String,Type>();
            rt.fields().forEach((name, t) -> fields.put(name, substitute(t, bindings)));
            return new Type.RecordType(fields, rt.nullable());
        }
        return type;
    }

    private static List<Type> substitute(List<Type> types, Map<Type.TypeVar,Type> bindings) {
        var result = new ArrayList<Type>(types.size());
        for( var t : types )
            result.add(substitute(t, bindings));
        return result;
    }

    /**
     * The type parameters of a class type bound to its type arguments, or to
     * {@link Type#UNKNOWN} if the type is raw.
     *
     * @param type
     */
    public static Map<Type.TypeVar,Type> bindings(Type.ClassType type) {
        var params = type.decl().typeParams();
        var result = new LinkedHashMap<Type.TypeVar,Type>();
        for( int i = 0; i < params.size(); i++ )
            result.put(params.get(i), i < type.args().size() ? type.args().get(i) : Type.UNKNOWN);
        return result;
    }

    /**
     * The supertype of a class type that is a reference to the given
     * declaration, with the type arguments seen from the type (e.g. {@code List<String>}
     * as {@code Iterable} is {@code Iterable<String>}), or null if the type
     * is not a subtype of the declaration.
     *
     * @param type
     * @param target
     */
    public static Type.ClassType asSuper(Type.ClassType type, TypeDecl target) {
        var queue = new ArrayDeque<Type.ClassType>();
        var seen = new HashSet<TypeDecl>();
        queue.add(type);
        while( !queue.isEmpty() ) {
            var next = queue.poll();
            if( next.decl() == target )
                return next;
            if( !seen.add(next.decl()) )
                continue;
            var bindings = bindings(next);
            for( var st : next.decl().supertypes() ) {
                if( st instanceof Type.ClassType ct )
                    queue.add((Type.ClassType) substitute(ct, bindings));
            }
        }
        return null;
    }

    /**
     * The bindings of the type parameters of a member's owner, as seen from a
     * receiver type.
     */
    private static Map<Type.TypeVar,Type> ownerBindings(Type receiver, TypeDecl owner) {
        if( !(receiver instanceof Type.ClassType ct) || owner.typeParams().isEmpty() )
            return Map.of();
        var st = asSuper(ct, owner);
        return st != null ? bindings(st) : Map.of();
    }

    /**
     * A method as seen from a receiver: the type parameters of its owner are
     * replaced by the type arguments of the receiver (e.g. {@code first()} of
     * {@code List<String>} returns {@code String}). The type parameters of the
     * method itself are kept, to be inferred from the call arguments.
     *
     * @param receiver
     * @param method
     */
    public static MethodDecl instantiate(Type receiver, MethodDecl method) {
        var bindings = ownerBindings(receiver, method.owner());
        if( bindings.isEmpty() )
            return method;
        var params = new ArrayList<ParamDecl>(method.params().size());
        for( var p : method.params() )
            params.add(new ParamDecl(p.name(), substitute(p.type(), bindings), p.vararg(), p.optional(), p.namedParams()));
        return new MethodDecl(
            method.owner(),
            method.name(),
            method.typeParams(),
            params,
            substitute(method.returnType(), bindings),
            method.description(),
            method.operator(),
            method.deprecated(),
            method.isStatic());
    }

    /**
     * The type of a property as seen from a receiver.
     *
     * @param receiver
     * @param property
     */
    public static Type instantiate(Type receiver, PropertyDecl property) {
        return substitute(property.type(), ownerBindings(receiver, property.owner()));
    }

    /**
     * The ops type of a class type, with the type arguments of the type
     * (e.g. {@code ListOps<String>} for {@code List<String>}), or null if the
     * type has no ops. An ops type declares the same type parameters as its
     * standard type.
     *
     * @param type
     */
    public static Type.ClassType opsType(Type.ClassType type) {
        var ops = type.decl().ops();
        if( ops == null )
            return null;
        return new Type.ClassType(ops, ops.typeParams().size() == type.args().size() ? type.args() : List.of());
    }

    /**
     * A key for the erasure of a type, used to tell whether two methods have
     * the same params.
     *
     * @param type
     */
    public static String erasure(Type type) {
        if( type instanceof Type.ClassType ct )
            return ct.decl().qualifiedName();
        if( type instanceof Type.FunctionType ft )
            return ft.anyParams() ? "Closure" : "Function" + ft.params().size();
        if( type instanceof Type.TupleType )
            return "Tuple";
        if( type instanceof Type.RecordType )
            return "Record";
        if( type == Type.VOID )
            return "void";
        return "?";
    }
}
