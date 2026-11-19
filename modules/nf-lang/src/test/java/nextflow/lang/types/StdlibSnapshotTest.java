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
import java.util.List;
import java.util.Set;
import java.util.stream.Collectors;

import nextflow.lang.Golden;
import nextflow.script.types.Record;
import org.junit.jupiter.api.Test;

/**
 * Snapshot of the type model of every standard library declaration: members
 * in lookup order, metadata, ops types, the members of parameterized
 * receivers, normalization and display names.
 *
 * <p>The snapshot was generated while {@code StdlibEquivalenceTest} still
 * compared the model with the Groovy {@code ClassNode}s of the former
 * analysis, so it records the model that was proven equivalent to it.
 * Update it with {@code ./gradlew :nf-lang:test -PupdateGolden}.
 *
 * @author Ben Sherman <ben.sherman@seqera.io>
 */
class StdlibSnapshotTest {

    static final Stdlib STDLIB = Stdlib.standard();

    static final Path SNAPSHOT = Golden.ROOT.resolve("stdlib/model.txt");

    static final List<String> PACKAGES = List.of(
        "nextflow/script/types",
        "nextflow/script/types/shim",
        "nextflow/script/dsl",
        "nextflow/script/namespaces"
    );

    /** Classes in the declaration packages that are not declarations. */
    static final Set<String> NOT_DECLARATIONS = Set.of(
        "nextflow.script.dsl.Types",
        "nextflow.script.types.TypeCheckingUtils"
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
                    if( c.isAnnotation() || c.isSynthetic() || c.isAnonymousClass() || isNotDeclaration(c) )
                        continue;
                    result.add(c);
                }
            }
        }
        return result;
    }

    private static boolean isNotDeclaration(Class<?> c) {
        for( var outer = c; outer != null; outer = outer.getEnclosingClass() ) {
            if( NOT_DECLARATIONS.contains(outer.getName()) || outer.isAnnotation() && outer != c )
                return true;
        }
        return false;
    }

    @Test
    void declarationsAreFound() throws Exception {
        var names = declarations().stream().map(Class::getSimpleName).toList();
        assertThat(names).contains("Channel", "List", "ListOps", "Entry", "ScriptDsl", "DirectiveDsl", "ChannelNamespace", "FusionNamespace", "FeatureFlagDsl");
    }

    @Test
    void modelMatchesTheSnapshot() throws Exception {
        var out = new StringBuilder();
        for( var c : declarations() )
            declaration(out, c);
        receivers(out);
        normalization(out);
        Golden.check(SNAPSHOT, out.toString());
    }

    // -- declarations

    private static void declaration(StringBuilder out, Class<?> c) {
        var decl = STDLIB.decl(c);
        out.append("== ").append(c.getName()).append('\n');
        out.append("name ").append(decl.name()).append(", qualified ").append(decl.qualifiedName())
            .append(", kind ").append(decl.kind())
            .append(decl.typeParams().isEmpty() ? "" : decl.typeParams().stream().map(Type.TypeVar::name).collect(Collectors.joining(", ", ", params <", ">")))
            .append(decl.deprecated() ? ", deprecated" : "")
            .append(desc(decl.description())).append('\n');
        for( var t : decl.supertypes() )
            out.append("super ").append(t.display()).append('\n');
        out.append("-- declared\n");
        decl.methods().forEach(m -> out.append(method(m)).append('\n'));
        decl.properties().forEach(p -> out.append(property(p)).append('\n'));
        // inherited members in lookup order: the first compatible overload wins
        out.append("-- all\n");
        decl.allMethods().forEach(m -> out.append(method(m)).append(owner(m.owner(), decl)).append('\n'));
        decl.allProperties().forEach(p -> out.append(property(p)).append(owner(p.owner(), decl)).append('\n'));
        var ops = Types.opsType(STDLIB.decl(Stdlib.normalize(c)).asType());
        if( ops != null ) {
            out.append("-- ops ").append(ops.decl().qualifiedName())
                .append(ops.decl().typeParams().stream().map(Type.TypeVar::name).collect(Collectors.joining(", ", " <", ">"))).append('\n');
            ops.decl().methods().forEach(m -> out.append(method(m)).append('\n'));
        }
        out.append('\n');
    }

    private static String owner(TypeDecl owner, TypeDecl decl) {
        return owner == decl ? "" : " (" + owner.qualifiedName() + ")";
    }

    // -- members of parameterized receivers

    private static void receivers(StringBuilder out) {
        var s = STDLIB.typeOf(String.class);
        var i = STDLIB.typeOf(Integer.class);
        var p = STDLIB.typeOf(java.nio.file.Path.class);
        var receivers = List.of(
            classType(java.util.List.class, s),
            classType(java.util.Set.class, i),
            classType(java.util.Map.class, s, i),
            classType(nextflow.script.types.Bag.class, p),
            classType(nextflow.script.types.Channel.class, p),
            classType(nextflow.script.types.Value.class, i)
        );
        for( var type : receivers ) {
            out.append("== receiver ").append(type.display()).append('\n');
            var decl = STDLIB.declOf(type);
            for( var m : decl.allMethods() ) {
                var im = Types.instantiate(type, m);
                out.append("method ").append(m.name()).append(params(m)).append(" -> ").append(im.returnType().display()).append('\n');
            }
            for( var prop : decl.allProperties() )
                out.append("prop ").append(prop.name()).append(": ").append(Types.instantiate(type, prop).display()).append('\n');
            out.append('\n');
        }
    }

    private static Type classType(Class<?> c, Type... args) {
        return STDLIB.typeOf(STDLIB.decl(c), List.of(args));
    }

    // -- normalization and names

    private static void normalization(StringBuilder out) throws Exception {
        var classes = new ArrayList<Class<?>>(List.of(
            boolean.class, int.class, long.class, float.class, double.class, void.class,
            Boolean.class, Integer.class, Long.class, Float.class, Double.class,
            java.math.BigInteger.class, java.math.BigDecimal.class, String.class, groovy.lang.GString.class,
            java.util.Collection.class, java.lang.Iterable.class, java.util.List.class, java.util.ArrayList.class, java.util.LinkedList.class,
            java.util.Set.class, java.util.HashSet.class, java.util.TreeSet.class,
            java.util.Map.class, java.util.LinkedHashMap.class, java.util.TreeMap.class, java.util.Properties.class, java.util.Map.Entry.class,
            java.nio.file.Path.class, java.io.File.class, java.util.UUID.class, java.time.OffsetDateTime.class, Exception.class,
            java.util.function.Function.class, java.util.function.Predicate.class,
            groovy.lang.Closure.class, Object.class));
        classes.addAll(declarations());
        out.append("== normalize, display\n");
        for( var c : classes ) {
            out.append(c.getName()).append(" -> ").append(Stdlib.normalize(c).getName());
            if( !c.isInterface() || Modifier.isPublic(c.getModifiers()) )
                out.append(", ").append(STDLIB.typeOf(c).display());
            out.append('\n');
        }
    }

    // -- rendering

    static String method(MethodDecl m) {
        var typeParams = m.typeParams().isEmpty() ? "" : m.typeParams().stream().map(Type.TypeVar::name).collect(Collectors.joining(", ", "<", ">"));
        return "method " + typeParams + m.name() + params(m) + " -> " + m.returnType().display()
            + flags(m.operator(), m.deprecated(), m.isStatic()) + desc(m.description());
    }

    static String property(PropertyDecl p) {
        return "prop " + p.name() + ": " + p.type().display() + flags(false, p.deprecated(), false) + desc(p.description());
    }

    static String params(MethodDecl m) {
        return m.params().stream()
            .map(p -> p.name() + ": " + p.type().display() + (p.vararg() ? "..." : "") + (p.optional() ? "?" : "") + closure(p.type()) + namedParams(p))
            .collect(Collectors.joining(", ", "(", ")"));
    }

    /** A closure with any params, e.g. a {@code Closure} param of a legacy operator. */
    static String closure(Type type) {
        return type instanceof Type.FunctionType ft && ft.anyParams() ? " (any params)" : "";
    }

    static String namedParams(ParamDecl p) {
        if( p.namedParams().isEmpty() )
            return "";
        return p.namedParams().stream()
            .map(np -> np.name() + ": " + np.type().display() + (np.required() ? "!" : ""))
            .collect(Collectors.joining(", ", " {", "}"));
    }

    static String flags(boolean operator, boolean deprecated, boolean isStatic) {
        return (operator ? " @Operator" : "") + (deprecated ? " @Deprecated" : "") + (isStatic ? " static" : "");
    }

    static String desc(String description) {
        return description != null ? " -- " + description.strip().replace("\n", "\\n") : "";
    }
}
