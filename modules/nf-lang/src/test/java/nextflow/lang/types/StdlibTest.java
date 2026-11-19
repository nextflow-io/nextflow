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

import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import nextflow.config.spec.SpecNode;
import nextflow.script.dsl.ProcessDsl;
import nextflow.script.dsl.ScriptDsl;
import nextflow.script.types.Channel;
import nextflow.script.types.Record;
import nextflow.script.types.Tuple;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;

/**
 * Specifies the type model of the standard library: names, normalization,
 * members as seen from a receiver, and the class resolver.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class StdlibTest {

    static final Stdlib STDLIB = Stdlib.standard();

    static Type type(Class<?> c, Type... args) {
        return STDLIB.typeOf(STDLIB.decl(c), List.of(args));
    }

    @Nested
    class Names {

        @Test
        void standardTypesAreNormalized() {
            assertThat(STDLIB.standardType("List").name()).isEqualTo("List");
            assertThat(type(java.util.List.class, type(String.class)).display()).isEqualTo("List<String>");
            assertThat(STDLIB.typeOf(java.util.ArrayList.class).display()).isEqualTo("List");
            assertThat(STDLIB.typeOf(Long.class)).isEqualTo(STDLIB.typeOf(Integer.class));
            assertThat(STDLIB.standardType("Channel")).isNull();
            assertThat(STDLIB.scriptImport("Channel").javaClass()).isEqualTo(Channel.class);
            assertThat(STDLIB.configImport("Channel")).isNull();
            assertThat(STDLIB.configImport("Duration").name()).isEqualTo("Duration");
        }

        static class Sample implements Record {}

        @Test
        void javaTypesHaveDisplayNames() throws Exception {
            assertThat(Stdlib.displayName(java.nio.file.Path.of("/a").getClass())).isEqualTo("Path");
            assertThat(Stdlib.displayName(java.util.ArrayList.class)).isEqualTo("List");
            assertThat(Stdlib.displayName(Sample.class)).isEqualTo("Record");
            assertThat(Stdlib.displayName(Record.class)).isEqualTo("Record");
            assertThat(Stdlib.displayName(String.class)).isEqualTo("String");
            assertThat(Stdlib.displayName(groovy.lang.GString.class)).isEqualTo("String");
            assertThat(Stdlib.displayName(Long.class)).isEqualTo("Integer");
            assertThat(Stdlib.displayName(Object.class)).isEqualTo("?");
            assertThat(Stdlib.displayName(String[].class)).isEqualTo("String[]");
            var ext = nextflow.script.types.TaskConfig.class.getMethod("getExt").getGenericReturnType();
            assertThat(Stdlib.displayName(ext)).isEqualTo("Map<String, String>");
            var label = nextflow.script.types.TaskConfig.class.getMethod("getLabel").getGenericReturnType();
            assertThat(Stdlib.displayName(label)).isEqualTo("List<String>");
            var map = Channel.class.getMethod("map", java.util.function.Function.class).getGenericReturnType();
            assertThat(Stdlib.displayName(map)).isEqualTo("Channel<R>");
        }

        @Test
        void recordsAndTuplesAreStructural() {
            assertThat(type(Record.class)).isEqualTo(new Type.RecordType(Map.of()));
            assertThat(type(Tuple.class, type(String.class), type(Integer.class)).display()).isEqualTo("Tuple<String, Integer>");
            assertThat(STDLIB.declOf(type(Record.class)).findMethods("subMap")).hasSize(1);
            var record = new Type.RecordType(new java.util.LinkedHashMap<>(Map.of("id", type(String.class))));
            assertThat(record.display()).isEqualTo("Record {\n    id: String\n}");
            assertThat(record.withNullable(true).display()).endsWith("}?");
        }

        @Test
        void defaultImportsAreFoundByTheResolver() {
            assertThat(STDLIB.defaultImport("File").qualifiedName()).isEqualTo("java.io.File");
            assertThat(STDLIB.defaultImport("UUID").qualifiedName()).isEqualTo("java.util.UUID");
            assertThat(STDLIB.defaultImport("BigDecimal").qualifiedName()).isEqualTo("java.math.BigDecimal");
            // Groovy classes are not found by the JDK resolver
            assertThat(STDLIB.defaultImport("GString")).isNull();
            assertThat(STDLIB.defaultImport("Nope")).isNull();
        }

        @Test
        void qualifiedNamesAreFoundByTheResolver() {
            assertThat(STDLIB.resolveClass("java.util.Map.Entry").qualifiedName()).isEqualTo("java.util.Map$Entry");
            assertThat(STDLIB.resolveClass("java.time.LocalDate").kind()).isEqualTo(TypeDecl.Kind.CLASS);
            assertThat(STDLIB.resolveClass("groovy.json.JsonSlurper")).isNull();
            assertThat(STDLIB.resolveClass("nextflow.script.types.Channel")).isNull();
        }

        @Test
        void aResolverCanSupplyOtherClasses() {
            var stdlib = new Stdlib(ClassResolver.of(StdlibTest.class.getClassLoader()));
            assertThat(stdlib.resolveClass("groovy.json.JsonSlurper").kind()).isEqualTo(TypeDecl.Kind.CLASS);
            assertThat(stdlib.defaultImport("GString").qualifiedName()).isEqualTo("groovy.lang.GString");
        }

        @Test
        void opaqueClassesHaveNoMembers() {
            var decl = TypeDecl.opaque("lib.Utils");
            assertThat(decl.name()).isEqualTo("Utils");
            assertThat(decl.kind()).isEqualTo(TypeDecl.Kind.OPAQUE);
            assertThat(decl.allMethods()).isEmpty();
        }
    }

    @Nested
    class Members {

        @Test
        void membersAreInstantiatedForTheReceiver() {
            var list = type(java.util.List.class, type(String.class));
            var decl = STDLIB.declOf(list);
            var first = Types.instantiate(list, decl.findMethods("first").get(0));
            assertThat(first.returnType().display()).isEqualTo("String");
            // inherited from Iterable<E>
            var collect = Types.instantiate(list, decl.findMethods("collect").get(0));
            assertThat(collect.params().get(0).type().display()).isEqualTo("(String) -> R");
            assertThat(collect.returnType().display()).isEqualTo("Iterable<R>");
            assertThat(collect.typeParams()).extracting(Type.TypeVar::name).containsExactly("R");
        }

        @Test
        void propertiesAreConstants() {
            var entry = type(java.util.Map.Entry.class, type(String.class), type(Integer.class));
            var key = STDLIB.declOf(entry).findProperty("key");
            assertThat(Types.instantiate(entry, key).display()).isEqualTo("String");
            var dsl = STDLIB.decl(ScriptDsl.class);
            assertThat(dsl.kind()).isEqualTo(TypeDecl.Kind.DSL);
            assertThat(dsl.findProperty("channel").type().display()).isEqualTo("ChannelNamespace");
            assertThat(STDLIB.declOf(dsl.findProperty("channel").type()).kind()).isEqualTo(TypeDecl.Kind.NAMESPACE);
            assertThat(dsl.findProperty("baseDir").deprecated()).isTrue();
            assertThat(dsl.findMethods("file")).hasSize(2);
        }

        @Test
        void closuresNamedParamsAndVarargs() {
            var dsl = STDLIB.decl(ScriptDsl.class);
            // Closure: a closure with any params
            var sendMail = dsl.findMethods("sendMail").stream().filter(m -> m.params().get(0).type() instanceof Type.FunctionType).findFirst().orElseThrow();
            assertThat(((Type.FunctionType) sendMail.params().get(0).type()).anyParams()).isTrue();
            // @NamedParam: the named params of a map param
            var file = dsl.findMethods("file").stream().filter(m -> m.params().size() == 2).findFirst().orElseThrow();
            assertThat(file.params().get(0).namedParams()).extracting(ParamDecl.NamedParam::name)
                .containsExactly("checkIfExists", "followLinks", "glob", "hidden", "maxDepth", "type");
            assertThat(file.params().get(0).namedParams().get(0).type().display()).isEqualTo("Boolean");
            // varargs
            var tuple = dsl.findMethods("tuple").get(0);
            assertThat(tuple.isVarargs()).isTrue();
            assertThat(tuple.params().get(0).type()).isEqualTo(Type.OBJECT);
        }

        @Test
        void groovyClosuresOfOtherClassesAreClosures() throws Exception {
            var stdlib = new Stdlib(ClassResolver.of(StdlibTest.class.getClassLoader()));
            assertThat(stdlib.typeOf(groovy.lang.Closure.class)).isInstanceOf(Type.FunctionType.class);
            var each = org.codehaus.groovy.runtime.DefaultGroovyMethods.class.getMethod("each", Object.class, groovy.lang.Closure.class);
            assertThat(stdlib.typeOf(each.getGenericParameterTypes()[1])).isInstanceOf(Type.FunctionType.class);
        }

        @Test
        void functionalInterfacesAreFunctionTypes() {
            var channel = type(Channel.class, type(Integer.class));
            var decl = STDLIB.declOf(channel);
            var filter = Types.instantiate(channel, decl.findMethods("filter").get(0));
            assertThat(filter.params().get(0).type()).isEqualTo(new Type.FunctionType(List.of(type(Integer.class)), type(Boolean.class)));
            var subscribe = decl.findMethods("subscribe").stream()
                .map(m -> Types.instantiate(channel, m).params().get(0).type().display())
                .toList();
            assertThat(subscribe).containsExactlyInAnyOrder("(Integer) -> ()", "Map<String, (Integer) -> ()>");
        }

        @Test
        void inheritedFunctionalInterfacesAreFunctionTypes() {
            var stdlib = new Stdlib(ClassResolver.JDK);
            assertThat(stdlib.typeOf(java.util.function.BinaryOperator.class).display()).isEqualTo("(?, ?) -> ?");
            var reduce = stdlib.decl(java.util.stream.Stream.class).findMethods("reduce").get(0);
            assertThat(reduce.params().get(0).type().display()).isEqualTo("(T, T) -> T");
            assertThat(stdlib.decl(java.util.function.UnaryOperator.class).allMethods()).isNotEmpty();
        }

        @Test
        void overloadsWithTheSameNormalizedTypesAreKept() {
            var max = STDLIB.decl(Math.class).findMethods("max").stream().map(MethodDecl::toString).toList();
            assertThat(max).hasSize(4);
        }

        @Test
        void declarationsCanBeLoadedConcurrently() throws Exception {
            var classes = StdlibSnapshotTest.declarations();
            classes.addAll(List.of(java.util.stream.Stream.class, java.util.function.BinaryOperator.class, java.util.Optional.class, java.io.File.class));
            var expected = new ArrayList<String>();
            for( var c : classes )
                expected.add(Probe.describe(new Stdlib(ClassResolver.JDK), c));
            for( int round = 0; round < 5; round++ ) {
                var stdlib = new Stdlib(ClassResolver.JDK);
                var pool = java.util.concurrent.Executors.newFixedThreadPool(8);
                try {
                    var futures = new ArrayList<java.util.concurrent.Future<String>>();
                    for( var c : classes )
                        futures.add(pool.submit(() -> Probe.describe(stdlib, c)));
                    var actual = new ArrayList<String>();
                    for( var f : futures )
                        actual.add(f.get(30, java.util.concurrent.TimeUnit.SECONDS));
                    assertThat(actual).isEqualTo(expected);
                }
                finally {
                    pool.shutdownNow();
                }
            }
        }

        @Test
        void opsAreInstantiatedForTheReceiver() {
            var list = (Type.ClassType) type(java.util.List.class, type(String.class));
            var ops = Types.opsType(list);
            var plus = Types.instantiate(ops, ops.decl().findMethods("plus").get(0));
            assertThat(plus.returnType().display()).isEqualTo("List<String>");
            assertThat(Types.opsType((Type.ClassType) type(Channel.class))).isNull();
        }

        @Test
        void supertypesAreSeenFromTheType() {
            var list = (Type.ClassType) type(java.util.List.class, type(String.class));
            var iterable = Types.asSuper(list, STDLIB.decl(nextflow.script.types.shim.Iterable.class));
            assertThat(iterable.display()).isEqualTo("Iterable<String>");
            assertThat(Types.asSuper(list, STDLIB.decl(Channel.class))).isNull();
        }

        @Test
        void javaClassesAreReflected() {
            var file = STDLIB.defaultImport("File");
            assertThat(file.isAbstract()).isFalse();
            assertThat(file.constructors()).isNotEmpty();
            assertThat(file.findMethods("exists").get(0).returnType().display()).isEqualTo("Boolean");
            assertThat(STDLIB.decl(ProcessDsl.class).isAbstract()).isTrue();
        }

        @Test
        void featureFlagsAreProperties() {
            assertThat(STDLIB.featureFlags().keySet()).contains("nextflow.enable.types", "nextflow.enable.moduleBinaries");
        }
    }

    @Nested
    class ConfigSpec {

        @Test
        void optionTypesAreRepresentable() {
            var displays = new ArrayList<String>();
            collect(SpecNode.ROOT, displays);
            assertThat(displays).isNotEmpty();
            assertThat(displays).doesNotContainNull();
            var cpus = SpecNode.ROOT.getOption(List.of("process", "cpus"));
            assertThat(cpus.types()).extracting(t -> STDLIB.typeOf(t).display()).containsExactly("Integer");
            var types = SpecNode.ROOT.getOption(List.of("nextflow", "enable", "types"));
            assertThat(types.types()).extracting(t -> STDLIB.typeOf(t).display()).containsExactly("Boolean");
        }

        void collect(SpecNode node, List<String> displays) {
            if( node instanceof SpecNode.Option option )
                option.types().forEach(t -> displays.add(STDLIB.typeOf(t).display()));
            else if( node instanceof SpecNode.Scope scope )
                scope.children().values().forEach(child -> collect(child, displays));
            else if( node instanceof SpecNode.Placeholder ph )
                collect(ph.scope(), displays);
        }
    }
}
