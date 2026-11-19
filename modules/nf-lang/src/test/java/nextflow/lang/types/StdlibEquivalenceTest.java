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

import static org.assertj.core.api.Assertions.assertThat;

import java.io.IOException;
import java.lang.reflect.Modifier;
import java.net.URISyntaxException;
import java.nio.file.FileSystems;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.stream.Collectors;
import java.util.stream.Stream;

import nextflow.script.ast.ASTUtils;
import nextflow.script.dsl.Constant;
import nextflow.script.dsl.Description;
import nextflow.script.dsl.Operator;
import nextflow.script.types.Record;
import nextflow.script.types.TypeCheckingUtils;
import org.codehaus.groovy.ast.ClassHelper;
import org.codehaus.groovy.ast.ClassNode;
import org.codehaus.groovy.ast.FieldNode;
import org.codehaus.groovy.ast.MethodNode;
import org.codehaus.groovy.ast.Parameter;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.MethodSource;

/**
 * Specifies that the type model exposes the same members, signatures and
 * descriptions for every standard library declaration as the Groovy
 * {@code ClassNode}s used by the current analysis ({@link TypeCheckingUtils},
 * {@link nextflow.script.dsl.Types}).
 *
 * <p>Both sides are rendered to one line per member and compared as sorted
 * lists. Types are shown with {@code nextflow.script.dsl.Types.getName} on the
 * old side and {@link Type#display()} on the new side.
 *
 * @author Ben Sherman <ben.sherman@seqera.io>
 */
class StdlibEquivalenceTest {

    static final Stdlib STDLIB = Stdlib.standard();

    static final List<String> PACKAGES = List.of(
        "nextflow/script/types",
        "nextflow/script/types/shim",
        "nextflow/script/dsl",
        "nextflow/script/namespaces"
    );

    /** Classes in the declaration packages that are not declarations. */
    static final List<Class<?>> NOT_DECLARATIONS = List.of(
        TypeCheckingUtils.class,
        nextflow.script.dsl.Types.class
    );

    /**
     * Every class or interface in the declaration packages, including the
     * package-private ops types and nested scopes, but not annotations.
     */
    static List<Class<?>> declarations() throws IOException, URISyntaxException, ClassNotFoundException {
        var location = Path.of(Record.class.getProtectionDomain().getCodeSource().getLocation().toURI());
        // the classes are in a directory or a jar
        try( var fs = Files.isDirectory(location) ? null : FileSystems.newFileSystem(location) ) {
            return declarations(fs != null ? fs.getPath("/") : location);
        }
    }

    static List<Class<?>> declarations(Path root) throws IOException, ClassNotFoundException {
        var result = new ArrayList<Class<?>>();
        for( var pkg : PACKAGES ) {
            try( var files = Files.list(root.resolve(pkg)) ) {
                for( var file : files.sorted().toList() ) {
                    var name = file.getFileName().toString();
                    if( !name.endsWith(".class") || name.contains("$$") )
                        continue;
                    var c = Class.forName(pkg.replace('/', '.') + "." + name.substring(0, name.length() - 6));
                    if( c.isAnnotation() || c.isSynthetic() || c.isAnonymousClass() || NOT_DECLARATIONS.contains(c) || c.getEnclosingClass() == TypeCheckingUtils.class )
                        continue;
                    result.add(c);
                }
            }
        }
        return result;
    }

    @Test
    void declarationsAreFound() throws Exception {
        var names = declarations().stream().map(Class::getSimpleName).toList();
        assertThat(names).contains("Channel", "List", "ListOps", "Entry", "ScriptDsl", "DirectiveDsl", "ChannelNamespace", "FusionNamespace", "FeatureFlagDsl");
    }

    // -- declared members

    @ParameterizedTest
    @MethodSource("declarations")
    void declaredMembersAreEquivalent(Class<?> c) {
        var cn = ClassHelper.makeCached(c);
        var expected = new ArrayList<String>();
        for( var mn : cn.getMethods() ) {
            if( mn.isSynthetic() || !mn.isPublic() )
                continue;
            expected.add(oldMember(mn));
        }
        for( var fn : cn.getFields() ) {
            if( fn.isPublic() && !fn.isSynthetic() )
                expected.add(oldField(fn));
        }

        var decl = STDLIB.decl(c);
        var actual = new ArrayList<String>();
        decl.methods().forEach(m -> actual.add(newMethod(m)));
        decl.properties().forEach(p -> actual.add(newProperty(p)));

        assertThat(sorted(actual)).isEqualTo(sorted(expected));
    }

    @ParameterizedTest
    @MethodSource("declarations")
    void declarationMetadataIsEquivalent(Class<?> c) {
        var cn = ClassHelper.makeCached(c);
        var decl = STDLIB.decl(c);
        assertThat(decl.name()).isEqualTo(c.getSimpleName());
        assertThat(decl.qualifiedName()).isEqualTo(cn.getName());
        assertThat(decl.description()).isEqualTo(description(cn.getAnnotations(ClassHelper.makeCached(Description.class))));
        assertThat(decl.deprecated()).isEqualTo(!cn.getAnnotations(ClassHelper.makeCached(Deprecated.class)).isEmpty());
        assertThat(decl.typeParams().stream().map(Type.TypeVar::name).toList())
            .isEqualTo(cn.getGenericsTypes() == null ? List.of() : Arrays.stream(cn.getGenericsTypes()).map(gt -> gt.getName()).toList());
        assertThat(decl.kind() == TypeDecl.Kind.NAMESPACE).isEqualTo(cn.implementsInterface(org.codehaus.groovy.ast.ClassHelper.makeCached(nextflow.script.dsl.Namespace.class)));
    }

    // -- inherited members and ops, as looked up by the type checker

    @ParameterizedTest
    @MethodSource("declarations")
    void allMembersAreEquivalent(Class<?> c) {
        // TypeCheckingUtils.methodsForType(): every method except those of Object
        var cn = ClassHelper.makeCached(c);
        var expected = new ArrayList<String>();
        for( var mn : cn.getAllDeclaredMethods() ) {
            if( ClassHelper.isObjectType(mn.getDeclaringClass()) || mn.isSynthetic() )
                continue;
            if( !mn.isPublic() )
                continue;
            if( isCollectionToArray(mn) )
                continue;
            expected.add(oldMember(mn));
        }

        var decl = STDLIB.decl(c);
        var actual = new ArrayList<String>();
        decl.allMethods().stream()
            .filter(m -> !m.name().equals("toArray") || m.owner().javaClass() != java.util.Collection.class)
            .forEach(m -> actual.add(newMethod(m)));
        decl.allProperties().stream()
            .filter(p -> p.owner().javaClass() == null || !isField(p))
            .forEach(p -> actual.add(newProperty(p)));

        assertThat(sorted(actual)).isEqualTo(sorted(expected));
    }

    @ParameterizedTest
    @MethodSource("declarations")
    void overloadOrderIsEquivalent(Class<?> c) {
        // the first compatible overload wins, so the order of the candidates matters:
        // TypeCheckingUtils.methodsForType() for members, ClassNode.getDeclaredMethods() for DSL functions
        var cn = ClassHelper.makeCached(c);
        var decl = STDLIB.decl(c);
        var names = cn.getAllDeclaredMethods().stream().map(MethodNode::getName).distinct().toList();
        for( var name : names ) {
            var expected = cn.getAllDeclaredMethods().stream()
                .filter(mn -> name.equals(mn.getName()) && !ClassHelper.isObjectType(mn.getDeclaringClass()))
                .filter(mn -> ASTUtils.findAnnotation(mn, Constant.class).isEmpty() && !mn.isSynthetic())
                .filter(mn -> mn.isPublic() && !isCollectionToArray(mn))
                .map(StdlibEquivalenceTest::oldMember)
                .toList();
            var actual = decl.findMethods(name).stream()
                .filter(m -> !m.name().equals("toArray") || m.owner().javaClass() != java.util.Collection.class)
                .map(StdlibEquivalenceTest::newMethod)
                .toList();
            assertThat(actual).as(name).isEqualTo(expected);

            var expectedDeclared = cn.getDeclaredMethods(name).stream()
                .filter(mn -> ASTUtils.findAnnotation(mn, Constant.class).isEmpty() && !mn.isSynthetic())
                .filter(MethodNode::isPublic)
                .map(StdlibEquivalenceTest::oldMember)
                .toList();
            var actualDeclared = decl.methods().stream().filter(m -> m.name().equals(name)).map(StdlibEquivalenceTest::newMethod).toList();
            assertThat(actualDeclared).as(name).isEqualTo(expectedDeclared);
        }
    }

    @ParameterizedTest
    @MethodSource("declarations")
    void opsTypesAreEquivalent(Class<?> c) {
        var cn = ClassHelper.makeCached(c);
        var oldOps = TypeCheckingUtils.resolveOpsType(cn);
        var newOps = Types.opsType(STDLIB.decl(Stdlib.normalize(c)).asType());
        if( oldOps == null ) {
            assertThat(newOps).isNull();
            return;
        }
        assertThat(newOps.decl().kind()).isEqualTo(TypeDecl.Kind.OPS);
        assertThat(newOps.decl().javaClass()).isEqualTo(oldOps.getTypeClass());
        // an ops type maps the type parameters of its type by position, the old code by name
        assertThat(newOps.decl().typeParams().stream().map(Type.TypeVar::name).toList())
            .isEqualTo(STDLIB.decl(Stdlib.normalize(c)).typeParams().stream().map(Type.TypeVar::name).toList());
        var expected = oldOps.getMethods().stream().map(StdlibEquivalenceTest::oldMember).toList();
        var actual = newOps.decl().methods().stream().map(StdlibEquivalenceTest::newMethod).toList();
        assertThat(sorted(actual)).isEqualTo(sorted(expected));
    }

    // -- members of parameterized receivers

    static Stream<Object[]> receivers() {
        var string = ClassHelper.STRING_TYPE;
        var integer = ClassHelper.Integer_TYPE;
        var path = ClassHelper.makeCached(java.nio.file.Path.class);
        var s = STDLIB.typeOf(String.class);
        var i = STDLIB.typeOf(Integer.class);
        var p = STDLIB.typeOf(java.nio.file.Path.class);
        return Stream.of(
            new Object[] { TypeCheckingUtils.makeType(ClassHelper.LIST_TYPE, string), classType(List.class, s) },
            new Object[] { TypeCheckingUtils.makeType(ClassHelper.SET_TYPE, integer), classType(java.util.Set.class, i) },
            new Object[] { TypeCheckingUtils.makeType(ClassHelper.MAP_TYPE, string, integer), classType(java.util.Map.class, s, i) },
            new Object[] { TypeCheckingUtils.makeType(ClassHelper.makeCached(nextflow.script.types.Bag.class), path), classType(nextflow.script.types.Bag.class, p) },
            new Object[] { TypeCheckingUtils.makeType(ClassHelper.makeCached(nextflow.script.types.Channel.class), path), classType(nextflow.script.types.Channel.class, p) },
            new Object[] { TypeCheckingUtils.makeType(ClassHelper.makeCached(nextflow.script.types.Value.class), integer), classType(nextflow.script.types.Value.class, i) }
        );
    }

    static Type classType(Class<?> c, Type... args) {
        return STDLIB.typeOf(STDLIB.decl(c), List.of(args));
    }

    @ParameterizedTest
    @MethodSource("receivers")
    void membersOfParameterizedTypesAreEquivalent(ClassNode receiver, Type type) {
        // TypeCheckingUtils.resolveProperty() and resolveMethodCall() look up members on the normalized type
        var cn = nextflow.script.dsl.Types.normalize(receiver);
        var expected = new ArrayList<String>();
        for( var mn : cn.getAllDeclaredMethods() ) {
            if( ClassHelper.isObjectType(mn.getDeclaringClass()) )
                continue;
            var constant = ASTUtils.findAnnotation(mn, Constant.class);
            if( constant.isPresent() ) {
                var fn = TypeCheckingUtils.resolveProperty(cn, constant.get().getMember("value").getText());
                expected.add("prop " + fn.getName() + ": " + name(fn.getType()));
            }
            else {
                var resolved = TypeCheckingUtils.resolveGenericType(mn.getReturnType(), cn);
                expected.add("method " + mn.getName() + params(mn) + " -> " + name(resolved));
            }
        }

        var decl = STDLIB.declOf(type);
        var actual = new ArrayList<String>();
        for( var m : decl.allMethods() ) {
            var im = Types.instantiate(type, m);
            actual.add("method " + m.name() + params(m) + " -> " + im.returnType().display());
        }
        for( var p : decl.allProperties() )
            actual.add("prop " + p.name() + ": " + Types.instantiate(type, p).display());

        assertThat(sorted(actual)).isEqualTo(sorted(expected));
    }

    // -- normalization and names

    @Test
    void normalizationIsEquivalent() throws Exception {
        var classes = new ArrayList<Class<?>>(List.of(
            boolean.class, int.class, long.class, float.class, double.class, void.class,
            Boolean.class, Integer.class, Long.class, Float.class, Double.class,
            java.math.BigInteger.class, java.math.BigDecimal.class, String.class, groovy.lang.GString.class,
            java.util.Collection.class, java.lang.Iterable.class, List.class, java.util.ArrayList.class, java.util.LinkedList.class,
            java.util.Set.class, java.util.HashSet.class, java.util.TreeSet.class,
            java.util.Map.class, java.util.LinkedHashMap.class, java.util.TreeMap.class, java.util.Properties.class, java.util.Map.Entry.class,
            java.nio.file.Path.class, java.io.File.class, java.util.UUID.class, java.time.OffsetDateTime.class, Exception.class,
            groovy.lang.Closure.class, Object.class));
        classes.addAll(declarations());
        for( var c : classes ) {
            assertThat(Stdlib.normalize(c)).as(c.getName()).isEqualTo(nextflow.script.dsl.Types.normalize(c));
        }
    }

    @Test
    void namesOfClassesAreEquivalent() throws Exception {
        var classes = new ArrayList<Class<?>>(List.of(
            boolean.class, int.class, long.class, double.class, Integer.class, java.math.BigDecimal.class, String.class,
            groovy.lang.GString.class, java.util.ArrayList.class, java.util.LinkedHashMap.class, java.nio.file.Path.class,
            java.io.File.class, java.util.UUID.class, java.time.OffsetDateTime.class, Exception.class,
            java.util.function.Function.class, java.util.function.Predicate.class, groovy.lang.Closure.class, Object.class));
        classes.addAll(declarations());
        for( var c : classes ) {
            if( c.isInterface() && !Modifier.isPublic(c.getModifiers()) )
                continue;
            // a raw reference to a generic class has no type arguments (Groovy shows its type params, e.g. `List<E>`)
            assertThat(STDLIB.typeOf(c).display()).as(c.getName()).isEqualTo(name(ClassHelper.makeCached(c).getPlainNodeReference()));
        }
    }

    @Test
    void featureFlagsAreTheFeatureFlagFields() {
        var flags = STDLIB.featureFlags();
        assertThat(flags).containsKeys("nextflow.enable.types", "nextflow.enable.dsl", "nextflow.preview.recursion");
        assertThat(flags.get("nextflow.enable.dsl").type().display()).isEqualTo("Float");
        assertThat(flags.get("nextflow.enable.dsl").deprecated()).isTrue();
        assertThat(flags.get("nextflow.enable.types").type().display()).isEqualTo("Boolean");
    }

    // -- rendering

    static String oldMember(MethodNode mn) {
        var constant = ASTUtils.findAnnotation(mn, Constant.class);
        var desc = description(mn.getAnnotations(ClassHelper.makeCached(Description.class)));
        var deprecated = ASTUtils.findAnnotation(mn, Deprecated.class).isPresent();
        if( constant.isPresent() ) {
            return "prop " + constant.get().getMember("value").getText() + ": " + name(mn.getReturnType())
                + flags(false, deprecated, false) + desc(desc);
        }
        var typeParams = mn.getGenericsTypes() == null ? "" : Arrays.stream(mn.getGenericsTypes()).map(gt -> gt.getName()).collect(Collectors.joining(", ", "<", ">"));
        return "method " + typeParams + mn.getName() + params(mn) + " -> " + returnName(mn.getReturnType())
            + flags(ASTUtils.findAnnotation(mn, Operator.class).isPresent(), deprecated, mn.isStatic()) + desc(desc);
    }

    static String oldField(FieldNode fn) {
        var desc = description(fn.getAnnotations(ClassHelper.makeCached(Description.class)));
        var deprecated = !fn.getAnnotations(ClassHelper.makeCached(Deprecated.class)).isEmpty();
        return "prop " + fn.getName() + ": " + name(fn.getType()) + flags(false, deprecated, false) + desc(desc);
    }

    static String params(MethodNode mn) {
        var params = mn.getParameters();
        var result = new ArrayList<String>();
        for( int i = 0; i < params.length; i++ ) {
            var p = params[i];
            var vararg = i == params.length - 1 && p.getType().isArray();
            result.add(p.getName() + ": " + paramName(p.getType(), vararg) + (vararg ? "..." : "") + namedParams(p));
        }
        return result.stream().collect(Collectors.joining(", ", "(", ")"));
    }

    /**
     * The name of a param type, where an array that is not a vararg is a list,
     * and the raw component type of a vararg is shown without the type params
     * that Groovy shows for it (e.g. {@code Channel...}, not {@code Channel<E>...}).
     */
    static String paramName(ClassNode type, boolean vararg) {
        if( type.isArray() && !vararg )
            return "List<" + name(type.getComponentType()) + ">";
        if( vararg ) {
            var component = type.getComponentType();
            var gts = component.getGenericsTypes();
            if( !component.isGenericsPlaceHolder() && gts != null && Arrays.stream(gts).allMatch(gt -> gt.isPlaceholder()) )
                return name(component.getPlainNodeReference());
        }
        return name(type);
    }

    static String returnName(ClassNode type) {
        return type.isArray() ? "List<" + name(type.getComponentType()) + ">" : name(type);
    }

    static String namedParams(Parameter p) {
        var namedParams = ASTUtils.asNamedParams(p);
        if( namedParams.isEmpty() )
            return "";
        return namedParams.values().stream()
            .map(an -> {
                var np = ASTUtils.asNamedParam(an);
                return np.getName() + ": " + name(np.getType());
            })
            .collect(Collectors.joining(", ", " {", "}"));
    }

    static String newMethod(MethodDecl m) {
        var typeParams = m.typeParams().isEmpty() ? "" : m.typeParams().stream().map(Type.TypeVar::name).collect(Collectors.joining(", ", "<", ">"));
        return "method " + typeParams + m.name() + params(m) + " -> " + m.returnType().display()
            + flags(m.operator(), m.deprecated(), m.isStatic()) + desc(m.description());
    }

    static String newProperty(PropertyDecl p) {
        return "prop " + p.name() + ": " + p.type().display() + flags(false, p.deprecated(), false) + desc(p.description());
    }

    static String params(MethodDecl m) {
        return m.params().stream()
            .map(p -> p.name() + ": " + p.type().display() + (p.vararg() ? "..." : "") + namedParams(p))
            .collect(Collectors.joining(", ", "(", ")"));
    }

    static String namedParams(ParamDecl p) {
        if( p.namedParams().isEmpty() )
            return "";
        return p.namedParams().stream()
            .map(np -> np.name() + ": " + np.type().display())
            .collect(Collectors.joining(", ", " {", "}"));
    }

    /** An array in a function type is a list in the model, but shown as its element type by Groovy. */
    static boolean isCollectionToArray(MethodNode mn) {
        return mn.getName().equals("toArray") && mn.getDeclaringClass().getName().equals("java.util.Collection");
    }

    static boolean isField(PropertyDecl p) {
        return Arrays.stream(p.owner().javaClass().getDeclaredFields()).anyMatch(f -> f.getName().equals(p.name()));
    }

    static String flags(boolean operator, boolean deprecated, boolean isStatic) {
        return (operator ? " @Operator" : "") + (deprecated ? " @Deprecated" : "") + (isStatic ? " static" : "");
    }

    static String desc(String description) {
        return description != null ? " -- " + description.strip().replace("\n", "\\n") : "";
    }

    static String description(List<org.codehaus.groovy.ast.AnnotationNode> annotations) {
        return annotations.isEmpty() ? null : annotations.get(0).getMember("value").getText();
    }

    static String name(ClassNode type) {
        return nextflow.script.dsl.Types.getName(type);
    }

    static <T extends Comparable<T>> List<T> sorted(List<T> list) {
        return list.stream().sorted().toList();
    }
}
