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
import java.util.function.Function;

import nextflow.lang.ast.Node;

/**
 * The declaration of a nominal type: a standard type, namespace, DSL scope,
 * ops type or Java class (built by reflection, see {@link Stdlib}), or a
 * record or enum declared in a script.
 *
 * <p>The name and type parameters are known on creation. The members and
 * supertypes are computed on first use, so that only the declarations that a
 * script uses are reflected. Compared by identity.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class TypeDecl {

    public enum Kind {
        /** A standard type, such as {@code List} or {@code Channel}. */
        TYPE,
        /** A namespace, such as {@code channel} or {@code workflow}. */
        NAMESPACE,
        /** A DSL scope, which declares the built-in names of a context (e.g. {@code ScriptDsl}). */
        DSL,
        /** The operators of a standard type (e.g. {@code ListOps}), see {@link #ops()}. */
        OPS,
        /** Any other Java class, such as {@code java.io.File}. */
        CLASS,
        /** A class whose members are not known, such as a class in {@code lib/}. */
        OPAQUE,
        /** A record type declared in a script. */
        RECORD,
        /** An enum type declared in a script. */
        ENUM,
        /** The functions of a script, which own their {@link MethodDecl}s. */
        SCRIPT
    }

    /**
     * The members of a declaration.
     *
     * @param supertypes the direct supertypes, in terms of the type parameters of this declaration
     * @param methods the declared methods, without the {@code @Constant} methods
     * @param properties the declared properties: {@code @Constant} methods, fields, record fields and enum constants
     * @param constructors the public constructors of a class
     * @param ops the ops type of a standard type, or null
     */
    public record Members(
        List<Type> supertypes,
        List<MethodDecl> methods,
        List<PropertyDecl> properties,
        List<MethodDecl> constructors,
        TypeDecl ops
    ) {
        public Members {
            supertypes = List.copyOf(supertypes);
            methods = List.copyOf(methods);
            properties = List.copyOf(properties);
            constructors = List.copyOf(constructors);
        }

        public static final Members EMPTY = new Members(List.of(), List.of(), List.of(), List.of(), null);
    }

    private final String name;
    private final String qualifiedName;
    private final Kind kind;
    private final List<Type.TypeVar> typeParams;
    private final String description;
    private final boolean deprecated;
    private final boolean isAbstract;
    private final Class<?> javaClass;
    private final Node node;
    private Function<TypeDecl,Members> loader;
    private volatile Members members;
    private volatile List<MethodDecl> allMethods;

    TypeDecl(String name, String qualifiedName, Kind kind, List<String> typeParams, String description, boolean deprecated, boolean isAbstract, Class<?> javaClass, Node node, Function<TypeDecl,Members> loader) {
        this.name = name;
        this.qualifiedName = qualifiedName;
        this.kind = kind;
        this.typeParams = typeParams.stream().map(tp -> new Type.TypeVar(tp, name)).toList();
        this.description = description;
        this.deprecated = deprecated;
        this.isAbstract = isAbstract;
        this.javaClass = javaClass;
        this.node = node;
        this.loader = loader;
    }

    /**
     * A record or enum type declared in a script. The members are computed
     * on first use by the given function.
     *
     * @param name
     * @param kind {@link Kind#RECORD} or {@link Kind#ENUM}
     * @param node the declaration
     * @param description the doc comment, or null
     * @param members
     */
    public static TypeDecl ofSource(String name, Kind kind, Node node, String description, Function<TypeDecl,Members> members) {
        if( kind != Kind.RECORD && kind != Kind.ENUM )
            throw new IllegalArgumentException("not a script type: " + kind);
        return new TypeDecl(name, name, kind, List.of(), description, false, false, null, node, members);
    }

    /**
     * The owner of the functions of a script.
     *
     * @param name the script path
     */
    public static TypeDecl ofScript(String name) {
        return new TypeDecl(name, name, Kind.SCRIPT, List.of(), null, false, false, null, null, null);
    }

    /**
     * The type of {@code params} in a script with a params block: the
     * {@code ParamsMap} declaration with the declared params as properties.
     *
     * The language server also declares the params of a parameter schema
     * this way (see {@link nextflow.lang.analysis.ScriptAnalysis#declareParams}).
     *
     * @param base the {@code ParamsMap} declaration
     * @param node the params block, or null if the params are not declared in the script
     * @param members the declared params
     */
    public static TypeDecl ofParams(TypeDecl base, Node node, Function<TypeDecl,Members> members) {
        return new TypeDecl(base.name(), base.qualifiedName(), base.kind(), List.of(), base.description(), false, false, base.javaClass(), node, members);
    }

    /**
     * A class that is known by name only, such as a class in {@code lib/}.
     * References to its members have the unknown type.
     *
     * @param qualifiedName
     */
    public static TypeDecl opaque(String qualifiedName) {
        var simpleName = qualifiedName.substring(qualifiedName.lastIndexOf('.') + 1);
        return new TypeDecl(simpleName, qualifiedName, Kind.OPAQUE, List.of(), null, false, false, null, null, null);
    }

    /** The simple name, as shown in messages (e.g. {@code List}, {@code Entry}). */
    public String name() {
        return name;
    }

    /** The fully qualified (binary) Java name, or the script name of a script type. */
    public String qualifiedName() {
        return qualifiedName;
    }

    public Kind kind() {
        return kind;
    }

    public List<Type.TypeVar> typeParams() {
        return typeParams;
    }

    /** The {@code @Description} or doc comment, or null. */
    public String description() {
        return description;
    }

    public boolean deprecated() {
        return deprecated;
    }

    /** True if the type is an interface or abstract class, which cannot be constructed. */
    public boolean isAbstract() {
        return isAbstract;
    }

    /** The class this declaration was reflected from, or null. */
    public Class<?> javaClass() {
        return javaClass;
    }

    /** The script declaration of a record or enum, or null. */
    public Node node() {
        return node;
    }

    /** This declaration as a type, with its own type parameters as arguments. */
    public Type.ClassType asType() {
        return new Type.ClassType(this, List.copyOf(typeParams));
    }

    /**
     * The members, loaded on first use. A loader must not load the members of
     * other declarations, so that concurrent loads cannot deadlock.
     */
    public Members members() {
        var result = members;
        if( result != null )
            return result;
        synchronized( this ) {
            if( members == null ) {
                members = loader != null ? loader.apply(this) : Members.EMPTY;
                loader = null;
            }
            return members;
        }
    }

    public List<Type> supertypes() {
        return members().supertypes();
    }

    public List<MethodDecl> methods() {
        return members().methods();
    }

    public List<PropertyDecl> properties() {
        return members().properties();
    }

    public List<MethodDecl> constructors() {
        return members().constructors();
    }

    /** The ops type of a standard type, or null. */
    public TypeDecl ops() {
        return members().ops();
    }

    /**
     * This declaration and its supertypes, breadth-first, each once. A
     * supertype is visited before its own supertypes, so a member found in an
     * earlier declaration hides the same member in a later one.
     */
    public List<TypeDecl> hierarchy() {
        var result = new ArrayList<TypeDecl>();
        var seen = new HashSet<TypeDecl>();
        var queue = new ArrayDeque<TypeDecl>();
        queue.add(this);
        seen.add(this);
        while( !queue.isEmpty() ) {
            var decl = queue.poll();
            result.add(decl);
            for( var st : decl.supertypes() ) {
                if( st instanceof Type.ClassType ct && seen.add(ct.decl()) )
                    queue.add(ct.decl());
            }
        }
        return result;
    }

    /**
     * The methods with the given name, declared here or inherited, in the
     * order of {@link #allMethods()}.
     *
     * @param name
     */
    public List<MethodDecl> findMethods(String name) {
        return allMethods().stream().filter(mn -> name.equals(mn.name())).toList();
    }

    /**
     * All methods, declared here or inherited, without overridden methods.
     *
     * <p>The order is that of Groovy's {@code ClassNode.getDeclaredMethodsMap()},
     * which the current type checker uses to pick the first compatible
     * overload: the methods of each supertype in turn (each one's own
     * inherited methods first), then the declared methods, where a method
     * takes the place of the method it overrides.
     */
    public List<MethodDecl> allMethods() {
        var result = allMethods;
        if( result != null )
            return result;
        var list = new ArrayList<MethodDecl>();
        for( var st : supertypes() ) {
            if( !(st instanceof Type.ClassType ct) )
                continue;
            var previous = List.copyOf(list);
            for( var mn : ct.decl().allMethods() ) {
                if( previous.stream().noneMatch(other -> other.overrides(mn)) )
                    list.add(mn);
            }
        }
        var inherited = list.size();
        for( var mn : methods() ) {
            int i = 0;
            while( i < inherited && !mn.overrides(list.get(i)) )
                i++;
            if( i < inherited )
                list.set(i, mn);
            else
                list.add(mn);
        }
        result = List.copyOf(list);
        allMethods = result;
        return result;
    }

    /**
     * The property with the given name, declared here or inherited, or null.
     *
     * @param name
     */
    public PropertyDecl findProperty(String name) {
        for( var decl : hierarchy() ) {
            for( var pn : decl.properties() ) {
                if( name.equals(pn.name()) )
                    return pn;
            }
        }
        return null;
    }

    /** All properties, declared here or inherited. */
    public List<PropertyDecl> allProperties() {
        var result = new LinkedHashMap<String,PropertyDecl>();
        for( var decl : hierarchy() ) {
            for( var pn : decl.properties() )
                result.putIfAbsent(pn.name(), pn);
        }
        return List.copyOf(result.values());
    }

    @Override
    public String toString() {
        return qualifiedName;
    }
}
