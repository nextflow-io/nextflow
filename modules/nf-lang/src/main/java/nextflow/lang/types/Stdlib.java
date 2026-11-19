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

import java.lang.annotation.Annotation;
import java.lang.reflect.AnnotatedElement;
import java.lang.reflect.Executable;
import java.lang.reflect.Field;
import java.lang.reflect.GenericArrayType;
import java.lang.reflect.Method;
import java.lang.reflect.Modifier;
import java.lang.reflect.ParameterizedType;
import java.lang.reflect.TypeVariable;
import java.lang.reflect.WildcardType;
import java.math.BigDecimal;
import java.math.BigInteger;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.ConcurrentHashMap;

import nextflow.script.dsl.Constant;
import nextflow.script.dsl.Description;
import nextflow.script.dsl.DslScope;
import nextflow.script.dsl.FeatureFlag;
import nextflow.script.dsl.FeatureFlagDsl;
import nextflow.script.dsl.Namespace;
import nextflow.script.dsl.Nullable;
import nextflow.script.dsl.Operator;
import nextflow.script.dsl.Ops;
import nextflow.script.types.Channel;
import nextflow.script.types.Record;
import nextflow.script.types.Tuple;
import nextflow.script.types.Value;
import nextflow.script.types.VersionNumber;

/**
 * The standard library as a type model, built by reflection on the annotated
 * Java declarations in {@code nextflow.script.types}, {@code .shim},
 * {@code nextflow.script.dsl} and {@code nextflow.script.namespaces}, which
 * stay the source of truth (javac checks that the runtime implements them).
 *
 * <p>Declarations are reflected on first use and cached. Groovy types in the
 * declarations are recognized by name, so this class does not depend on
 * Groovy: {@code groovy.lang.Closure} is a closure with any parameters,
 * {@code GString} is {@code String}, and {@code @NamedParams} on a map param
 * gives its named params.
 *
 * <p>Other Java classes are found through a {@link ClassResolver} and
 * reflected the same way, as declarations of kind {@link TypeDecl.Kind#CLASS}.
 *
 * <p>Thread-safe.
 *
 * @author Ben Sherman <ben.sherman@seqera.io>
 */
public final class Stdlib {

    private static final String CLOSURE = "groovy.lang.Closure";
    private static final String GSTRING = "groovy.lang.GString";
    private static final String NAMED_PARAMS = "groovy.transform.NamedParams";

    /** The standard types that normalization maps to (see {@link #normalize(Class)}). */
    private static final List<Class<?>> NORMAL_TYPES = List.of(
        nextflow.script.types.shim.Bag.class,
        Boolean.class,
        nextflow.script.types.shim.Duration.class,
        nextflow.script.types.shim.Float.class,
        nextflow.script.types.shim.Integer.class,
        nextflow.script.types.shim.Iterable.class,
        nextflow.script.types.shim.List.class,
        nextflow.script.types.shim.Map.class,
        nextflow.script.types.shim.Map.Entry.class,
        nextflow.script.types.shim.MemoryUnit.class,
        nextflow.script.types.shim.Path.class,
        Record.class,
        nextflow.script.types.shim.Set.class,
        nextflow.script.types.shim.String.class
    );

    /** The ops types of the standard types. */
    private static final java.util.Set<Class<?>> OPS_TYPES = NORMAL_TYPES.stream()
        .filter(c -> c.isAnnotationPresent(Ops.class))
        .<Class<?>>map(c -> c.getAnnotation(Ops.class).value())
        .collect(java.util.stream.Collectors.toUnmodifiableSet());

    /**
     * Java types and the standard types that give their members and
     * documentation.
     */
    private static final Map<Class<?>,Class<?>> TYPE_ALIASES = Map.ofEntries(
        Map.entry(nextflow.script.types.Bag.class,          nextflow.script.types.shim.Bag.class),
        Map.entry(boolean.class,                            Boolean.class),
        Map.entry(nextflow.script.types.Duration.class,     nextflow.script.types.shim.Duration.class),
        Map.entry(BigDecimal.class,                         nextflow.script.types.shim.Float.class),
        Map.entry(Double.class,                             nextflow.script.types.shim.Float.class),
        Map.entry(java.lang.Float.class,                    nextflow.script.types.shim.Float.class),
        Map.entry(double.class,                             nextflow.script.types.shim.Float.class),
        Map.entry(float.class,                              nextflow.script.types.shim.Float.class),
        Map.entry(BigInteger.class,                         nextflow.script.types.shim.Integer.class),
        Map.entry(java.lang.Integer.class,                  nextflow.script.types.shim.Integer.class),
        Map.entry(Long.class,                               nextflow.script.types.shim.Integer.class),
        Map.entry(int.class,                                nextflow.script.types.shim.Integer.class),
        Map.entry(long.class,                               nextflow.script.types.shim.Integer.class),
        Map.entry(Collection.class,                         nextflow.script.types.shim.Iterable.class),
        Map.entry(java.lang.Iterable.class,                 nextflow.script.types.shim.Iterable.class),
        Map.entry(List.class,                               nextflow.script.types.shim.List.class),
        Map.entry(Map.class,                                nextflow.script.types.shim.Map.class),
        Map.entry(Map.Entry.class,                          nextflow.script.types.shim.Map.Entry.class),
        Map.entry(nextflow.script.types.MemoryUnit.class,   nextflow.script.types.shim.MemoryUnit.class),
        Map.entry(Path.class,                               nextflow.script.types.shim.Path.class),
        Map.entry(java.util.Set.class,                      nextflow.script.types.shim.Set.class),
        Map.entry(String.class,                             nextflow.script.types.shim.String.class)
    );

    /** The types that scripts and configs can name without an import. */
    private static final List<Class<?>> STANDARD_TYPES = List.of(
        nextflow.script.types.Bag.class,
        Boolean.class,
        java.lang.Float.class,
        java.lang.Integer.class,
        List.class,
        Map.class,
        Path.class,
        Record.class,
        java.util.Set.class,
        String.class,
        Tuple.class
    );

    private static final List<Class<?>> DEFAULT_SCRIPT_IMPORTS = List.of(
        nextflow.script.types.Bag.class,
        Channel.class,
        nextflow.script.types.Duration.class,
        nextflow.script.types.MemoryUnit.class,
        Path.class,
        Value.class,
        VersionNumber.class
    );

    // the imports of the runtime config compiler (`Bag` is a standard type)
    private static final List<Class<?>> DEFAULT_CONFIG_IMPORTS = List.of(
        nextflow.script.types.Duration.class,
        nextflow.script.types.MemoryUnit.class
    );

    /** The packages that Groovy imports by default, in lookup order. */
    private static final List<String> DEFAULT_PACKAGES = List.of("java.lang.", "java.util.", "java.io.", "java.net.", "groovy.lang.", "groovy.util.");

    private static final Stdlib STANDARD = new Stdlib(ClassResolver.JDK);

    private final ClassResolver resolver;
    private final Map<Class<?>,TypeDecl> decls = new ConcurrentHashMap<>();
    private final Map<Class<?>,Type.FunctionType> functionTypes = new ConcurrentHashMap<>();
    private final Map<TypeVariable<?>,Type.TypeVar> methodTypeVars = new ConcurrentHashMap<>();
    // the reflected method of each method declaration, by identity
    private final Map<MethodDecl,Method> javaMethods = Collections.synchronizedMap(new java.util.IdentityHashMap<>());
    private final Map<Class<?>,Map<String,Integer>> declarationOrders = new ConcurrentHashMap<>();
    private volatile Map<String,PropertyDecl> featureFlags;

    /**
     * @param resolver finds the Java classes named by scripts
     */
    public Stdlib(ClassResolver resolver) {
        this.resolver = resolver;
    }

    /** The standard library, with only the JDK classes. */
    public static Stdlib standard() {
        return STANDARD;
    }

    // -- names

    /**
     * The standard type with the given simple name ({@code List}, {@code Path},
     * ...), which scripts and configs can name without an import, or null.
     *
     * @param name
     */
    public TypeDecl standardType(String name) {
        return find(STANDARD_TYPES, name);
    }

    /**
     * The type with the given simple name that scripts can name without an
     * import ({@code Channel}, {@code Duration}, ...), or null.
     *
     * @param name
     */
    public TypeDecl scriptImport(String name) {
        return find(DEFAULT_SCRIPT_IMPORTS, name);
    }

    /**
     * The type with the given simple name that config files can name without
     * an import, or null.
     *
     * @param name
     */
    public TypeDecl configImport(String name) {
        return find(DEFAULT_CONFIG_IMPORTS, name);
    }

    private TypeDecl find(List<Class<?>> classes, String name) {
        for( var c : classes ) {
            if( c.getSimpleName().equals(name) )
                return decl(c);
        }
        return null;
    }

    /**
     * The class with the given simple name in a package that Groovy imports by
     * default ({@code java.lang}, {@code java.util}, ...), or null if the class
     * resolver does not find one.
     *
     * @param name
     */
    public TypeDecl defaultImport(String name) {
        for( var pkg : DEFAULT_PACKAGES ) {
            var c = resolver.resolve(pkg + name);
            if( c != null )
                return decl(c);
        }
        if( "BigInteger".equals(name) )
            return decl(BigInteger.class);
        if( "BigDecimal".equals(name) )
            return decl(BigDecimal.class);
        return null;
    }

    /**
     * The class with the given qualified name, or null if the class resolver
     * does not find one. A nested class can be named with dots
     * ({@code java.util.Map.Entry}).
     *
     * @param name
     */
    public TypeDecl resolveClass(String name) {
        var c = resolver.resolveQualified(name);
        return c != null ? decl(c) : null;
    }

    /**
     * The feature flags, by fully qualified name (e.g.
     * {@code nextflow.enable.types}).
     */
    public Map<String,PropertyDecl> featureFlags() {
        var result = featureFlags;
        if( result != null )
            return result;
        var map = new LinkedHashMap<String,PropertyDecl>();
        var owner = decl(FeatureFlagDsl.class);
        for( var field : FeatureFlagDsl.class.getDeclaredFields() ) {
            var flag = field.getAnnotation(FeatureFlag.class);
            if( flag == null )
                continue;
            map.put(flag.value(), owner.properties().stream()
                .filter(p -> p.name().equals(field.getName()))
                .findFirst().orElseThrow());
        }
        result = Collections.unmodifiableMap(map);
        featureFlags = result;
        return result;
    }

    // -- types

    /**
     * The type of a reference to a declaration with the given type arguments.
     * {@code Record} is the empty {@link Type.RecordType} and {@code Tuple} a
     * {@link Type.TupleType} with the arguments as components.
     *
     * @param decl
     * @param args
     */
    public Type typeOf(TypeDecl decl, List<Type> args) {
        if( decl.javaClass() == Record.class )
            return new Type.RecordType(Map.of());
        if( decl.javaClass() == Tuple.class )
            return new Type.TupleType(args);
        var normal = decl.javaClass() != null ? decl(normalize(decl.javaClass())) : decl;
        if( normal.typeParams().size() != args.size() )
            args = List.of();
        return new Type.ClassType(normal, args);
    }

    /**
     * The declaration that gives the members of a type: the declaration of a
     * class type, {@code Record} for a record type, {@code Tuple} for a tuple
     * type, or null.
     *
     * @param type
     */
    public TypeDecl declOf(Type type) {
        if( type instanceof Type.ClassType ct )
            return ct.decl();
        if( type instanceof Type.RecordType )
            return decl(Record.class);
        if( type instanceof Type.TupleType )
            return decl(Tuple.class);
        return null;
    }

    /**
     * The declaration of a class as is, without normalization, such as
     * {@code java.util.ArrayList} or {@code nextflow.script.dsl.ScriptDsl}.
     * The declaration that gives the members of an instance is
     * {@code decl(normalize(c))}.
     *
     * @param c
     */
    public TypeDecl decl(Class<?> c) {
        var result = decls.get(c);
        if( result != null )
            return result;
        result = newDecl(c, kindOf(c));
        var previous = decls.putIfAbsent(c, result);
        return previous != null ? previous : result;
    }

    /**
     * The type of a Java type in a declaration. Standard types are
     * normalized, functional interfaces are function types, {@code Object}
     * and wildcards are {@link Type#OBJECT} (except the wildcard arguments of
     * a functional interface, which are their bounds), and arrays (other than
     * varargs) are lists.
     *
     * @param type
     */
    public Type typeOf(java.lang.reflect.Type type) {
        if( type instanceof Class<?> c )
            return typeOf(c, null);
        if( type instanceof ParameterizedType pt ) {
            var raw = (Class<?>) pt.getRawType();
            var functional = normalize(raw).isAnnotationPresent(FunctionalInterface.class);
            var args = new ArrayList<Type>();
            for( var arg : pt.getActualTypeArguments() )
                args.add(functional && arg instanceof WildcardType wt ? wildcardBound(wt) : typeOf(arg));
            return typeOf(raw, args);
        }
        if( type instanceof TypeVariable<?> tv )
            return typeVar(tv);
        if( type instanceof WildcardType )
            return Type.OBJECT;
        if( type instanceof GenericArrayType gat )
            return listOf(typeOf(gat.getGenericComponentType()));
        throw new IllegalArgumentException("unsupported type: " + type);
    }

    /**
     * The bound of a wildcard argument of a functional interface, such as
     * {@code E} in {@code Predicate<? super E>}, which is the type of the
     * corresponding closure param.
     */
    private Type wildcardBound(WildcardType wt) {
        if( wt.getLowerBounds().length > 0 )
            return typeOf(wt.getLowerBounds()[0]);
        var upper = wt.getUpperBounds();
        return upper.length > 0 ? typeOf(upper[0]) : Type.UNKNOWN;
    }

    private Type typeOf(Class<?> c, List<Type> args) {
        if( c == Object.class )
            return Type.OBJECT;
        if( c == void.class || c == Void.class )
            return Type.VOID;
        if( CLOSURE.equals(c.getName()) )
            return Type.FunctionType.closure(args != null && args.size() == 1 ? args.get(0) : Type.UNKNOWN);
        if( c.isArray() )
            return listOf(typeOf(c.getComponentType()));
        var normal = normalize(c);
        if( normal.isAnnotationPresent(FunctionalInterface.class) )
            return functionType(normal, args);
        return typeOf(decl(normal), args != null ? args : List.of());
    }

    private Type listOf(Type element) {
        return new Type.ClassType(decl(nextflow.script.types.shim.List.class), List.of(element));
    }

    /**
     * The function type of a functional interface with the given type
     * arguments, or with unknown type arguments if raw.
     */
    private Type functionType(Class<?> c, List<Type> args) {
        // not computeIfAbsent: samType() may compute other function types
        var generic = functionTypes.get(c);
        if( generic == null ) {
            generic = samType(c);
            var previous = functionTypes.putIfAbsent(c, generic);
            if( previous != null )
                generic = previous;
        }
        var params = decl(c).typeParams();
        var bindings = new LinkedHashMap<Type.TypeVar,Type>();
        for( int i = 0; i < params.size(); i++ )
            bindings.put(params.get(i), args != null && args.size() == params.size() ? args.get(i) : Type.UNKNOWN);
        return (Type.FunctionType) Types.substitute(generic, bindings);
    }

    /**
     * The function type of the single abstract method of a functional
     * interface, in terms of its type parameters.
     */
    private Type.FunctionType samType(Class<?> c) {
        for( var method : c.getMethods() ) {
            if( !Modifier.isAbstract(method.getModifiers()) || isObjectMethod(method) )
                continue;
            var bindings = new LinkedHashMap<Type.TypeVar,Type>();
            var target = method.getDeclaringClass();
            var args = superArgs(c, target);
            var targetParams = decl(target).typeParams();
            for( int i = 0; i < targetParams.size(); i++ )
                bindings.put(targetParams.get(i), args.get(i));
            var params = new ArrayList<Type>();
            for( var pt : method.getGenericParameterTypes() )
                params.add(Types.substitute(typeOf(pt), bindings));
            var result = Types.substitute(typeOf(method.getGenericReturnType()), bindings);
            return new Type.FunctionType(params, result);
        }
        throw new IllegalArgumentException("not a functional interface: " + c.getName());
    }

    private static boolean isObjectMethod(Method method) {
        try {
            Object.class.getMethod(method.getName(), method.getParameterTypes());
            return true;
        }
        catch( NoSuchMethodException e ) {
            return false;
        }
    }

    /**
     * The type arguments that a class gives the type parameters of a
     * supertype, in terms of the type parameters of the class, or null if
     * the class does not extend the supertype. Reads the generic supertypes
     * directly instead of {@link TypeDecl#supertypes()}, because it runs
     * while members are loaded (see {@link TypeDecl#members()}).
     */
    private List<Type> superArgs(Class<?> c, Class<?> target) {
        if( c == target )
            return List.copyOf(decl(c).typeParams());
        var supertypes = new ArrayList<java.lang.reflect.Type>();
        if( c.getGenericSuperclass() != null )
            supertypes.add(c.getGenericSuperclass());
        supertypes.addAll(List.of(c.getGenericInterfaces()));
        for( var st : supertypes ) {
            var pt = st instanceof ParameterizedType p ? p : null;
            var raw = pt != null ? (Class<?>) pt.getRawType() : (Class<?>) st;
            var args = superArgs(raw, target);
            if( args == null )
                continue;
            var params = decl(raw).typeParams();
            var bindings = new LinkedHashMap<Type.TypeVar,Type>();
            for( int i = 0; i < params.size(); i++ )
                bindings.put(params.get(i), pt != null ? typeOf(pt.getActualTypeArguments()[i]) : Type.UNKNOWN);
            return args.stream().map(t -> Types.substitute(t, bindings)).toList();
        }
        return null;
    }

    private Type.TypeVar typeVar(TypeVariable<?> tv) {
        var owner = tv.getGenericDeclaration();
        if( owner instanceof Class<?> c ) {
            var params = c.getTypeParameters();
            for( int i = 0; i < params.length; i++ ) {
                if( params[i].getName().equals(tv.getName()) )
                    return decl(c).typeParams().get(i);
            }
        }
        return methodTypeVars.computeIfAbsent(tv, k -> {
            var name = owner instanceof Method m ? m.getDeclaringClass().getSimpleName() + "." + m.getName() : String.valueOf(owner);
            return new Type.TypeVar(k.getName(), name);
        });
    }

    // -- normalization

    /**
     * The canonical Nextflow type of a class: the standard type that gives its
     * members and documentation, if any (e.g. {@code Long} and
     * {@code BigInteger} are {@code Integer}, an {@code ArrayList} is a
     * {@code List}), otherwise the class itself.
     *
     * @param c
     */
    public static Class<?> normalize(Class<?> c) {
        var alias = alias(c);
        if( alias != null )
            return alias;
        var queue = new ArrayDeque<Class<?>>();
        var seen = new HashSet<Class<?>>();
        queue.add(c);
        while( !queue.isEmpty() ) {
            var next = queue.poll();
            if( !seen.add(next) )
                continue;
            if( NORMAL_TYPES.contains(next) )
                return next;
            alias = alias(next);
            if( alias != null )
                return alias;
            if( next.getSuperclass() != null )
                queue.add(next.getSuperclass());
            for( var ic : next.getInterfaces() )
                queue.add(ic);
        }
        return c;
    }

    /**
     * The name of a Java type in runtime messages and plugin specs: the
     * simple name of the canonical Nextflow type of a class ({@code ?} for
     * {@code Object}), with the type arguments of a parameterized type; any
     * other type (type variable, wildcard) by its Java name.
     *
     * @param type
     */
    public static String displayName(java.lang.reflect.Type type) {
        if( type instanceof Class<?> c )
            return displayName(normalize(c).getSimpleName());
        if( type instanceof ParameterizedType pt ) {
            var sb = new StringBuilder(displayName(pt.getRawType())).append('<');
            var args = pt.getActualTypeArguments();
            for( int i = 0; i < args.length; i++ ) {
                if( i > 0 )
                    sb.append(", ");
                sb.append(displayName(args[i]));
            }
            return sb.append('>').toString();
        }
        return displayName(type.getTypeName());
    }

    private static String displayName(String name) {
        return "Object".equals(name) ? "?" : name;
    }

    /** The Java classes that the standard types stand for. */
    private static final Map<Class<?>,Class<?>> CANONICAL_CLASSES = Map.ofEntries(
        Map.entry(nextflow.script.types.shim.Bag.class,         nextflow.script.types.Bag.class),
        Map.entry(nextflow.script.types.shim.Duration.class,    nextflow.script.types.Duration.class),
        Map.entry(nextflow.script.types.shim.Float.class,       java.lang.Float.class),
        Map.entry(nextflow.script.types.shim.Integer.class,     java.lang.Integer.class),
        Map.entry(nextflow.script.types.shim.Iterable.class,    java.lang.Iterable.class),
        Map.entry(nextflow.script.types.shim.List.class,        List.class),
        Map.entry(nextflow.script.types.shim.Map.class,         Map.class),
        Map.entry(nextflow.script.types.shim.Map.Entry.class,   Map.Entry.class),
        Map.entry(nextflow.script.types.shim.MemoryUnit.class,  nextflow.script.types.MemoryUnit.class),
        Map.entry(nextflow.script.types.shim.Path.class,        Path.class),
        Map.entry(nextflow.script.types.shim.Set.class,         java.util.Set.class),
        Map.entry(nextflow.script.types.shim.String.class,      String.class)
    );

    /**
     * The Java class that a class stands for: the canonical class of a
     * standard type (e.g. {@code java.nio.file.Path} for the standard type
     * {@code Path}), otherwise the class itself.
     *
     * @param c
     */
    public static Class<?> canonicalClass(Class<?> c) {
        return CANONICAL_CLASSES.getOrDefault(c, c);
    }

    private static Class<?> alias(Class<?> c) {
        var result = TYPE_ALIASES.get(c);
        if( result == null && GSTRING.equals(c.getName()) )
            result = nextflow.script.types.shim.String.class;
        return result;
    }

    // -- reflection

    private static TypeDecl.Kind kindOf(Class<?> c) {
        if( OPS_TYPES.contains(c) )
            return TypeDecl.Kind.OPS;
        if( Namespace.class.isAssignableFrom(c) && c != Namespace.class )
            return TypeDecl.Kind.NAMESPACE;
        if( DslScope.class.isAssignableFrom(c) || c == Namespace.class || c == FeatureFlagDsl.class )
            return TypeDecl.Kind.DSL;
        if( c.isAnnotationPresent(Ops.class) || NORMAL_TYPES.contains(c) || c.getPackageName().startsWith("nextflow.script.types") )
            return TypeDecl.Kind.TYPE;
        return TypeDecl.Kind.CLASS;
    }

    private TypeDecl newDecl(Class<?> c, TypeDecl.Kind kind) {
        var typeParams = new ArrayList<String>();
        for( var tp : c.getTypeParameters() )
            typeParams.add(tp.getName());
        var isAbstract = c.isInterface() || Modifier.isAbstract(c.getModifiers());
        return new TypeDecl(c.getSimpleName(), c.getName(), kind, typeParams, description(c), deprecated(c), isAbstract, c, null, decl -> members(decl, c));
    }

    private TypeDecl.Members members(TypeDecl decl, Class<?> c) {
        var supertypes = new ArrayList<Type>();
        if( c.getGenericSuperclass() != null && c.getSuperclass() != Object.class )
            supertypes.add(supertype(c.getGenericSuperclass()));
        for( var it : c.getGenericInterfaces() )
            supertypes.add(supertype(it));

        var methods = new ArrayList<MethodDecl>();
        var properties = new ArrayList<PropertyDecl>();
        for( var method : sorted(c.getDeclaredMethods()) ) {
            if( method.isSynthetic() || !Modifier.isPublic(method.getModifiers()) )
                continue;
            var constant = method.getAnnotation(Constant.class);
            if( constant != null )
                properties.add(new PropertyDecl(decl, constant.value(), returnType(method), description(method), deprecated(method), method(decl, method)));
            else
                methods.add(method(decl, method));
        }
        for( var field : c.getDeclaredFields() ) {
            if( field.isSynthetic() || !Modifier.isPublic(field.getModifiers()) )
                continue;
            properties.add(new PropertyDecl(decl, field.getName(), fieldType(field), description(field), deprecated(field)));
        }

        var constructors = new ArrayList<MethodDecl>();
        if( !c.isInterface() ) {
            for( var ctor : sorted(c.getConstructors()) ) {
                var params = params(ctor.getParameters());
                constructors.add(new MethodDecl(decl, c.getSimpleName(), List.of(), params, decl.asType(), description(ctor), false, deprecated(ctor), false));
            }
        }

        var ops = c.getAnnotation(Ops.class);
        var opsDecl = ops != null ? decl(ops.value()) : null;

        return new TypeDecl.Members(supertypes, methods, properties, constructors, opsDecl);
    }

    /**
     * The methods or constructors in the order that Groovy gives them
     * ({@code ReflectionUtils.getDeclaredMethodsSorted}): by name, number of
     * params, param types and return type. The order of reflection is
     * unspecified, and the first compatible overload of a call wins.
     */
    private static <T extends Executable> List<T> sorted(T[] members) {
        var result = new ArrayList<>(List.of(members));
        result.sort(Comparator
            .comparing((T m) -> m.getName())
            .thenComparingInt(m -> m.getParameterCount())
            .thenComparing(m -> m.getParameterTypes(), Stdlib::compareTypes)
            .thenComparing(m -> m instanceof Method mm ? mm.getReturnType().getName() : ""));
        return result;
    }

    private static int compareTypes(Class<?>[] a, Class<?>[] b) {
        for( int i = 0; i < a.length && i < b.length; i++ ) {
            var result = a[i].getName().compareTo(b[i].getName());
            if( result != 0 )
                return result;
        }
        return Integer.compare(a.length, b.length);
    }

    /** A supertype as declared, without normalization, so that the class hierarchy is kept. */
    private Type supertype(java.lang.reflect.Type type) {
        if( type instanceof Class<?> c )
            return new Type.ClassType(decl(c));
        var pt = (ParameterizedType) type;
        var args = new ArrayList<Type>();
        for( var arg : pt.getActualTypeArguments() )
            args.add(typeOf(arg));
        return new Type.ClassType(decl((Class<?>) pt.getRawType()), args);
    }

    private MethodDecl method(TypeDecl owner, Method method) {
        var typeParams = new ArrayList<Type.TypeVar>();
        for( var tv : method.getTypeParameters() )
            typeParams.add(typeVar(tv));
        var result = new MethodDecl(
            owner,
            method.getName(),
            typeParams,
            params(method.getParameters()),
            returnType(method),
            description(method),
            method.isAnnotationPresent(Operator.class),
            deprecated(method),
            Modifier.isStatic(method.getModifiers()));
        javaMethods.put(result, method);
        return result;
    }

    /**
     * Sort methods of Java classes in the order in which their class files
     * declare them. A class that a script names (e.g. {@code Math} in
     * {@code Math.min(a, b)}) was read from its class file by Groovy, so this
     * is the order in which the former checker tried the overloads of a
     * static method, whereas the members of a declaration are sorted (see
     * {@link #sorted}).
     *
     * @param methods
     */
    public List<MethodDecl> inDeclarationOrder(List<MethodDecl> methods) {
        // sort each run of methods of the same class
        var result = new ArrayList<MethodDecl>(methods.size());
        int i = 0;
        while( i < methods.size() ) {
            int j = i + 1;
            while( j < methods.size() && methods.get(j).owner() == methods.get(i).owner() )
                j++;
            var run = new ArrayList<>(methods.subList(i, j));
            run.sort(Comparator.comparingInt(this::declarationIndex));
            result.addAll(run);
            i = j;
        }
        return result;
    }

    private int declarationIndex(MethodDecl method) {
        var m = javaMethods.get(method);
        if( m == null )
            return Integer.MAX_VALUE;
        var order = declarationOrders.computeIfAbsent(m.getDeclaringClass(), ClassFiles::methodOrder);
        return order.getOrDefault(m.getName() + ClassFiles.descriptor(m), Integer.MAX_VALUE);
    }

    private List<ParamDecl> params(java.lang.reflect.Parameter[] parameters) {
        var result = new ArrayList<ParamDecl>(parameters.length);
        for( int i = 0; i < parameters.length; i++ ) {
            var param = parameters[i];
            // like Groovy, a trailing array param takes varargs
            var vararg = i == parameters.length - 1 && param.getType().isArray();
            var generic = param.getParameterizedType();
            Type type;
            if( vararg && generic instanceof GenericArrayType gat )
                type = typeOf(gat.getGenericComponentType());
            else if( vararg )
                type = typeOf(param.getType().getComponentType());
            else
                type = typeOf(generic);
            result.add(new ParamDecl(param.getName(), type, vararg, false, namedParams(param)));
        }
        return result;
    }

    private Type returnType(Method method) {
        var type = typeOf(method.getGenericReturnType());
        return method.isAnnotationPresent(Nullable.class) ? type.withNullable(true) : type;
    }

    private Type fieldType(Field field) {
        var type = typeOf(field.getGenericType());
        return field.isAnnotationPresent(Nullable.class) ? type.withNullable(true) : type;
    }

    /**
     * The named params of a map param, from Groovy's {@code @NamedParams},
     * read reflectively by name.
     */
    private List<ParamDecl.NamedParam> namedParams(java.lang.reflect.Parameter param) {
        for( var an : param.getAnnotations() ) {
            if( !NAMED_PARAMS.equals(an.annotationType().getName()) )
                continue;
            var result = new ArrayList<ParamDecl.NamedParam>();
            for( var np : (Annotation[]) member(an, "value") ) {
                var name = (String) member(np, "value");
                var type = typeOf((Class<?>) member(np, "type"));
                var required = (Boolean) member(np, "required");
                result.add(new ParamDecl.NamedParam(name, type, required));
            }
            return result;
        }
        return List.of();
    }

    private static Object member(Annotation an, String name) {
        try {
            return an.annotationType().getMethod(name).invoke(an);
        }
        catch( ReflectiveOperationException e ) {
            throw new IllegalStateException("invalid annotation " + an, e);
        }
    }

    private static String description(AnnotatedElement el) {
        var an = el.getAnnotation(Description.class);
        return an != null ? an.value() : null;
    }

    private static boolean deprecated(AnnotatedElement el) {
        return el.isAnnotationPresent(Deprecated.class);
    }
}
