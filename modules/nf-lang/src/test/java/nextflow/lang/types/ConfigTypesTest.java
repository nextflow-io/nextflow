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

import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.function.Function;

import nextflow.lang.ast.ConfigStmt;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Name;
import nextflow.lang.ast.Nodes;
import nextflow.lang.resolve.ConfigModule;
import nextflow.lang.resolve.ConfigResolver;
import org.junit.jupiter.api.Test;

import static java.util.stream.Collectors.joining;
import static org.assertj.core.api.Assertions.assertThat;

/**
 * Specifies the types of config expressions, as the language server checks
 * config settings against the config spec.
 */
class ConfigTypesTest {

    private static final Stdlib STDLIB = Stdlib.standard();

    private record Config(ConfigModule module, ConfigTypes types) {

        /** The value of the last setting with the given name (as written). */
        Expr value(String name) {
            var result = new ArrayList<Expr>();
            Nodes.walk(module.root(), node -> {
                if( node instanceof ConfigStmt.Assign a && a.path().stream().map(Name::text).collect(joining(".")).equals(name) )
                    result.add(a.value());
                return true;
            });
            assertThat(result).isNotEmpty();
            return result.get(result.size() - 1);
        }

        String typeOf(String name) {
            return types.typeOf(value(name)).display();
        }

        String returnType(String name) {
            return types.returnType((Expr.Closure) value(name)).display();
        }
    }

    private static Config config(String text, Function<Expr.Ident,Type> params) {
        var module = ConfigModule.parse(Path.of("/nf-test/nextflow.config"), text);
        var resolution = new ConfigResolver(STDLIB, path -> null, module).resolve();
        return new Config(module, new ConfigTypes(STDLIB, module, resolution, params));
    }

    private static Config config(String text) {
        return config(text, null);
    }

    @Test
    void typesOfValues() {
        var config = config("""
            workDir = 'work'
            process.cpus = 2
            process.time = '1h'
            trace.fields = true
            executor.queueSize = '2'.toInteger()
            process.clusterOptions = ['-x', '-y']
            process.memory = 2.GB
            process.ext.flag = !true
            process.ext.n = 1 + 2
            process.ext.s = "n=${1}"
            """);
        assertThat(config.typeOf("workDir")).isEqualTo("String");
        assertThat(config.typeOf("process.cpus")).isEqualTo("Integer");
        assertThat(config.typeOf("process.time")).isEqualTo("String");
        assertThat(config.typeOf("trace.fields")).isEqualTo("Boolean");
        assertThat(config.typeOf("executor.queueSize")).isEqualTo("Integer");
        assertThat(config.typeOf("process.clusterOptions")).isEqualTo("List<String>");
        assertThat(config.typeOf("process.memory")).isEqualTo("MemoryUnit");
        assertThat(config.typeOf("process.ext.flag")).isEqualTo("Boolean");
        assertThat(config.typeOf("process.ext.n")).isEqualTo("Integer");
        assertThat(config.typeOf("process.ext.s")).isEqualTo("String");
    }

    @Test
    void returnTypesOfClosures() {
        var config = config("""
            process {
                cpus = { '2' }
                time = { 2 * task.attempt }
                memory = { def m = 2.GB; m * task.attempt }
                ext.args = { [1, 2].collect { v -> v * 2 } }
                ext.when = { if( task.attempt > 1 ) return 'a' else return 'b' }
                ext.prefix = { meta.id }
            }
            """);
        assertThat(config.returnType("cpus")).isEqualTo("String");
        assertThat(config.typeOf("cpus")).isEqualTo("Closure");
        assertThat(config.returnType("time")).isEqualTo("Integer");
        assertThat(config.returnType("memory")).isEqualTo("MemoryUnit");
        assertThat(config.returnType("ext.args")).isEqualTo("Iterable<Integer>");
        assertThat(config.returnType("ext.when")).isEqualTo("String");
        // a dynamic process setting can use the process inputs, which are not known
        assertThat(config.returnType("ext.prefix")).isEqualTo("?");
    }

    @Test
    void typeOfParamsFromHook() {
        var declared = Map.<String,Type>of("cpus", STDLIB.typeOf(String.class));
        var calls = new ArrayList<Expr.Ident>();
        var config = config("""
            params.cpus = 'two'
            process.cpus = params.cpus
            process.memory = params.memory
            process.time = { params.cpus }
            """, ident -> {
                calls.add(ident);
                return new Type.RecordType(declared);
            });
        assertThat(config.typeOf("process.cpus")).isEqualTo("String");
        assertThat(config.typeOf("process.memory")).isEqualTo("?");
        assertThat(config.returnType("process.time")).isEqualTo("String");
        assertThat(calls).hasSize(3).allMatch(i -> i.name().equals("params"));

        // without a hook, params have no known types
        var plain = config("""
            params.cpus = 'two'
            process.cpus = params.cpus
            """);
        assertThat(plain.typeOf("process.cpus")).isEqualTo("?");
    }

    @Test
    void typesOfMalformedConfig() {
        var config = config("""
            process.cpus = 2
            process.memory = { 2.GB * task. }
            process {
                time = '1h'
                cpus =
            }
            """);
        assertThat(config.module().isWellFormed()).isFalse();
        assertThat(config.typeOf("time")).isEqualTo("String");
        var all = new ArrayList<Expr>();
        Nodes.walk(config.module().root(), node -> {
            if( node instanceof Expr e )
                all.add(e);
            return true;
        });
        for( var e : all )
            config.types().typeOf(e);
        assertThat(config.returnType("process.memory")).isNotNull();
    }

    @Test
    void sameTypeOnRepeatedQueries() {
        var config = config("process.cpus = { 2 * task.attempt }\n");
        var closure = (Expr.Closure) config.value("process.cpus");
        var binary = closure.body().stmts().stream()
            .map(s -> ((nextflow.lang.ast.Stmt.ExprStmt) s).expr())
            .toList();
        assertThat(config.types().typeOf(binary.get(0)).display()).isEqualTo("Integer");
        assertThat(config.returnType("process.cpus")).isEqualTo("Integer");
        assertThat(List.of(config.types().typeOf(closure))).extracting(Type::display).containsExactly("Closure");
    }

    @Test
    void typeOfNestedExpressionQueriedFirst() {
        var config = config("""
            process {
                ext.args = { [1].collect { v -> v * 2 } }
            }
            """);
        var refs = new ArrayList<Expr.Ident>();
        Nodes.walk(config.module().root(), node -> {
            if( node instanceof Expr.Ident i && i.name().equals("v") )
                refs.add(i);
            return true;
        });
        // the closure param is typed by the call of the setting value
        assertThat(config.types().typeOf(refs.get(0)).display()).isEqualTo("Integer");
        assertThat(config.returnType("ext.args")).isEqualTo("Iterable<Integer>");
    }
}
