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
package nextflow.lang.resolve;

import org.junit.jupiter.api.Test;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * Specifies the diagnostics of the analysis of a config file as lint
 * reports them (ranges, warning widths and messages). The expected lines
 * are what the Groovy-based visitors reported, so that lint output does
 * not change.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class ConfigLintParityTest {

    private static void assertLint(String contents, String... expected) {
        assertThat(Configs.lint(contents)).containsExactly(expected);
    }

    /** Undefined names in setting values, with the hint for environment variables. */
    @Test
    void undefinedNames() {
        assertLint("""
            params.x = foo
            params.y = FOO_BAR + _ABC + A1 + Abc
            params.z = "$HOME/x ${PATH} ${path}"
            params.u = env('HOME') + env.HOME + secrets.FOO + projectDir + baseDir + launchDir
            params.v = check_max(1, 'cpus') + file('x') + "m"()
            """,
            "error 1:12-1:15 `foo` is not defined",
            "error 2:12-2:19 `FOO_BAR` is not defined (hint: use `env('...')` to access environment variable)",
            "error 2:22-2:26 `_ABC` is not defined (hint: use `env('...')` to access environment variable)",
            "error 2:29-2:31 `A1` is not defined (hint: use `env('...')` to access environment variable)",
            "error 2:34-2:37 `Abc` is not defined",
            "error 3:13-3:18 `HOME` is not defined (hint: use `env('...')` to access environment variable)",
            "error 3:23-3:27 `PATH` is not defined (hint: use `env('...')` to access environment variable)",
            "error 3:31-3:35 `path` is not defined",
            "error 4:26-4:29 `env` is not defined",
            "error 5:12-5:21 `check_max` is not defined",
            "error 5:35-5:39 `file` is not defined",
            "error 5:47-5:50 `m` is not defined");
    }

    /** Names that are classes are not undefined variables; unknown and abstract types are errors. */
    @Test
    void typeNames() {
        assertLint("""
            params.a = Math.max(1, 2) + Integer.parseInt('1') + Duration.of('1h') + MemoryUnit.of('1GB') + Bag
            params.b = nextflow.util.Duration.of('1h') + groovy.json.JsonOutput.toJson(1)
            params.c = java.lang.Strin
            params.d = foo.Bar
            params.e = Foo.bar.Baz
            params.f = new Foo()
            params.g = new java.util.ArrayList()
            params.h = new AbstractList()
            params.i = [1, 2] as Foo
            params.j = x instanceof Bar
            params.k = BigDecimal.ONE + BigInteger.TEN + GroovyShell + Eval.me('1')
            params.l = new File('x').text + System.getenv('HOME')
            """,
            "error 10:12-10:13 `x` is not defined",
            "error 10:25-10:28 `Bar` is not defined",
            "error 3:12-3:16 `java` is not defined",
            "error 4:12-4:15 `foo` is not defined",
            "error 5:12-5:15 `Foo` is not defined",
            "error 6:12-6:21 `Foo` is not defined",
            "error 8:12-8:30 `java.util.AbstractList` is an abstract type and cannot be constructed directly",
            "error 9:12-9:25 `Foo` is not defined");
    }

    /** The name of the config file is not a type (the runtime gives the config class a generated name). */
    @Test
    void configClassName() {
        assertLint("""
            params.i = nextflow
            params.j = { nextflow.version }
            params.k = Nextflow
            process.ext.args = { nextflow }
            """,
            "error 1:12-1:20 `nextflow` is not defined",
            "error 3:12-3:20 `Nextflow` is not defined");
    }

    /** Types in closures: parameter, catch, generic, cast and instanceof types are resolved, local variable types are not. */
    @Test
    void closureTypes() {
        assertLint("""
            params.a = { List<Foo> x -> x }
            params.b = { try { 1 } catch (FooException e) { e } }
            params.c = { new Foo<Bar>() }
            params.d = { x as List<Foo> }
            params.e = { def Foo x = 1; x }
            params.f = { x instanceof Map<String,Foo> }
            params.g = { new Runnable() }
            params.h = { Duration d, MemoryUnit m, Bag b -> [d, m, b] }
            params.i = { Path p, Channel c, VersionNumber v -> [p, c, v] }
            """,
            "error 2:24-2:52 `FooException` is not defined",
            "error 3:14-3:28 `Bar` is not defined",
            "error 3:14-3:28 `Foo<Bar>` is not defined",
            "error 4:14-4:15 `x` is not defined",
            "error 4:14-4:28 `Foo` is not defined",
            "error 6:14-6:15 `x` is not defined",
            "error 6:27-6:42 `Foo` is not defined",
            "error 7:14-7:28 `java.lang.Runnable` is an abstract type and cannot be constructed directly");
    }

    /** Variables in closures must be declared. */
    @Test
    void assignedButNotDeclared() {
        assertLint("""
            process {
                clusterOptions = {
                    args_list = []
                    args_list.join(' ')
                }()
                ext.args = { def x = 1; def x = 2; y = 3; x }
                ext.args2 = { def (a, b) = [1, 2]; (c, d) = [3, 4]; (a) = [5]; (a, z) = [6, 7]; a + b }
                ext.args3 = { meta.x = 1; meta['y'] = 2; params.foo = 3; Foo = 5; Foo.bar = 6 }
            }
            """,
            "error 3:9-3:18 `args_list` was assigned but not declared",
            "error 4:9-4:18 `args_list` is not defined",
            "error 6:33-6:34 `x` is already declared",
            "error 6:40-6:41 `y` was assigned but not declared",
            "error 7:41-7:42 `c` was assigned but not declared",
            "error 7:44-7:45 `d` was assigned but not declared",
            "error 7:72-7:73 `z` was assigned but not declared",
            "error 8:62-8:65 `Foo` was assigned but not declared",
            "warning 6:22+1 Variable was declared but not used");
    }

    /** A closure of a process setting can use the process DSL and any other name (the process inputs). */
    @Test
    void dynamicProcessSettings() {
        assertLint("""
            process {
                ext.prefix = { "${meta.id}.filter1" }
                ext.when = { task.attempt > 1 && meta.single_end }
                publishDir = [
                    path: { "${params.outdir}/${task.process.tokenize(':')[-1]}" },
                    mode: params.publish_dir_mode,
                    saveAs: { filename -> filename.equals('versions.yml') ? null : filename },
                    other: meta.id
                ]
                publishDir = [ [path: { meta.x }], [path: meta.y] ]
                memory = { 2.GB * task.attempt }
                time = { check_max( 4.h * task.attempt, 'time' ) }
                withLabel: big { cpus = { 4 * task.attempt + undefinedThing } }
                withName: 'FOO|BAR' { ext.args = { [ meta.id, unknownFn() ].join(' ') } }
                ext.args2 = meta.id
                ext.args3 = ({ meta.paren })
                ext.args4 = foo(path: { meta.named }, other: meta.named2)
                ext.args5 = { "${meta.id}" }()
            }
            agent.ext.args = { meta.id + task.attempt }
            executor.jobName = { "$task.name - $task.hash" }
            executor { jobName = { task.name + meta.id } }
            executor.queueSize = { task.name }
            executor.foo.jobName = { meta.q }
            notprocess.x = { meta.id + task.attempt + file('x') }
            env.FOO = { meta.id }
            """,
            "error 10:47-10:51 `meta` is not defined",
            "error 12:14-12:23 `check_max` is not defined",
            "error 14:51-14:60 `unknownFn` is not defined",
            "error 15:17-15:21 `meta` is not defined",
            "error 17:17-17:20 `foo` is not defined",
            "error 17:50-17:54 `meta` is not defined",
            "error 18:22-18:26 `meta` is not defined",
            "error 23:24-23:28 `task` is not defined",
            "error 24:26-24:30 `meta` is not defined",
            "error 25:18-25:22 `meta` is not defined",
            "error 25:28-25:32 `task` is not defined",
            "error 26:13-26:17 `meta` is not defined",
            "error 8:16-8:20 `meta` is not defined");
    }

    /** Profiles are skipped when deciding the config scope; quoted names are names. */
    @Test
    void profilesAndNames() {
        assertLint("""
            'process'.cpus = { meta.x }
            process.'ext'.args = { meta.y }
            "process" { ext.args = { meta.z } }
            profiles.test.process.ext.args = { meta.a }
            profiles { 'test' { process.ext.args = { meta.b } } }
            profiles { test { profiles { x { process.ext.args = { meta.c } } } } }
            profiles { process { ext.args = { meta.u } } }
            profiles { p { executor { jobName = { meta.s } } } }
            process.$foo = { meta.d }
            $slurm.x = { meta.e }
            withLabel: x { cpus = { meta.f } }
            process { withlabel: x { cpus = { meta.g } } }
            a { b { c { d { e = { meta.h } } } } }
            """,
            "error 10:14-10:18 `meta` is not defined",
            "error 11:25-11:29 `meta` is not defined",
            "error 13:23-13:27 `meta` is not defined",
            "error 6:55-6:59 `meta` is not defined",
            "error 7:35-7:39 `meta` is not defined");
    }

    /** Workflow handlers in the config are deprecated. */
    @Test
    void workflowHandlers() {
        assertLint("""
            workflow.onComplete = { println "done" }
            workflow.onError = { println workflow.errorMessage }
            workflow { onComplete = { println 'x' } }
            profiles { p { workflow.onComplete = { 1 } } }
            workflow.'onComplete' = { 1 }
            workflow.foo.onComplete = { 1 }
            """,
            "warning 1:1+19 The use of workflow handlers in the config is deprecated -- use the entry workflow or a plugin instead",
            "warning 2:1+16 The use of workflow handlers in the config is deprecated -- use the entry workflow or a plugin instead",
            "warning 3:12+10 The use of workflow handlers in the config is deprecated -- use the entry workflow or a plugin instead",
            "warning 4:16+19 The use of workflow handlers in the config is deprecated -- use the entry workflow or a plugin instead",
            "warning 5:1+19 The use of workflow handlers in the config is deprecated -- use the entry workflow or a plugin instead");
    }

    /** Plugins are declared with `id` in a top-level or profile plugins block; other blocks of commands are not checked. */
    @Test
    void plugins() {
        assertLint("""
            plugins {
                id 'nf-schema@2.0.0'
                id "nf-${params.v}"
                foo 'bar'
                env 'x'
                id(undefinedArg)
            }
            profiles {
                test {
                    plugins {
                        id 'nf-amazon'
                        bad 'x'
                    }
                }
            }
            process {
                plugins {
                    id 'x'
                    bad 'y'
                }
            }
            """,
            "error 12:13-12:16 `bad` is not defined",
            "error 4:5-4:8 `foo` is not defined");
    }

    /** Variables, parameters and the implicit closure parameter in nested closures. */
    @Test
    void closureScopes() {
        assertLint("""
            params.a = { def x = 1; [1].each { x -> x } ; x }
            params.b = { y -> def y = 1; y }
            params.c = { try { 1 } catch (e) { def e = 1 } }
            params.d = { def a; a = 1; a += 2; a }
            params.e = { if (true) def x = 1 ; x }
            params.f = { if (true) { def x = 1 } ; x }
            params.g = { def it2 = { it } ; it2 }
            params.h = { it -> it }
            params.i = { [1].each { it } ; it }
            params.j = { def f = { a -> a }
                f(1) + f.call(2) }
            params.k = { [k: v, (key): val, "${ik}": iv] }
            params.l = { x -> def it = 1; it }
            params.m = { -> it }
            params.n = { a, b = c -> a }
            params.o = { try { 1 } catch (IOException | RuntimeException e2) { e2 } }
            params.p = { assert meta.x : "bad ${meta.y}" ; throw new Exception(meta.z) }
            """,
            "error 11:5-11:6 `f` is not defined",
            "error 12:18-12:19 `v` is not defined",
            "error 12:21-12:26 `key` is not defined",
            "error 12:28-12:31 `val` is not defined",
            "error 12:36-12:38 `ik` is not defined",
            "error 12:42-12:44 `iv` is not defined",
            "error 15:21-15:22 `c` is not defined",
            "error 17:21-17:25 `meta` is not defined",
            "error 17:37-17:41 `meta` is not defined",
            "error 17:68-17:72 `meta` is not defined",
            "error 1:36-1:37 `x` is already declared",
            "error 2:23-2:24 `y` is already declared",
            "error 3:40-3:41 `e` is already declared",
            "error 6:40-6:41 `x` is not defined",
            "warning 13:14+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 14:17+2 Implicit closure parameter is deprecated, declare an explicit parameter instead",
            "warning 15:17+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 2:14+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 3:31+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 3:40+1 Variable was declared but not used",
            "warning 6:30+1 Variable was declared but not used",
            "warning 7:26+2 Implicit closure parameter is deprecated, declare an explicit parameter instead",
            "warning 9:25+2 Implicit closure parameter is deprecated, declare an explicit parameter instead",
            "warning 9:32+2 Implicit closure parameter is deprecated, declare an explicit parameter instead");
    }

    /** Unused variables and parameters are reported, unless prefixed with `_`. */
    @Test
    void unusedVariables() {
        assertLint("""
            params.a = { def x = 1 ; x = 2 ; x }
            params.b = { def unusedX = 1 }
            params.c = { u -> 1 }
            params.d = { try { 1 } catch (Exception unusedE) { 2 } }
            params.e = { def (p, q) = [1, 2] }
            params.f = { def _ok = 1; [1].collect { _p -> 1 } }
            """,
            "warning 2:18+7 Variable was declared but not used",
            "warning 3:14+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 4:41+7 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 5:19+1 Variable was declared but not used",
            "warning 5:22+1 Variable was declared but not used");
    }

    /** Include sources must exist, and includes are only allowed at the top level or in a profile. */
    @Test
    void includes() {
        assertLint("""
            includeConfig 'conf/missing.config'
            includeConfig ('conf/paren.config')
            includeConfig 'https://example.com/x.config'
            includeConfig "conf/${params.foo}.config"
            includeConfig ({ 'conf/closure.config' }())
            includeConfig '../outside.config'
            includeConfig foo
            process {
                includeConfig 'conf/base.config'
                withName: FOO {
                    includeConfig 'conf/nope.config'
                }
            }
            profiles {
                includeConfig 'conf/base.config'
                test {
                    includeConfig 'conf/test.config'
                    process {
                        includeConfig 'conf/base.config'
                    }
                }
                withName: X { includeConfig 'conf/base.config' }
            }
            """,
            "error 11:9-11:41 Config includes are only allowed at the top-level or in a profile",
            "error 11:9-11:41 Invalid include source: '/nf-test/conf/nope.config'",
            "error 15:5-15:37 Config includes are only allowed at the top-level or in a profile",
            "error 15:5-15:37 Invalid include source: '/nf-test/conf/base.config'",
            "error 17:9-17:41 Invalid include source: '/nf-test/conf/test.config'",
            "error 19:13-19:45 Config includes are only allowed at the top-level or in a profile",
            "error 19:13-19:45 Invalid include source: '/nf-test/conf/base.config'",
            "error 1:1-1:36 Invalid include source: '/nf-test/conf/missing.config'",
            "error 22:19-22:51 Config includes are only allowed at the top-level or in a profile",
            "error 22:19-22:51 Invalid include source: '/nf-test/conf/base.config'",
            "error 2:1-2:36 Invalid include source: '/nf-test/conf/paren.config'",
            "error 6:1-6:34 Invalid include source: '/outside.config'",
            "error 7:15-7:18 `foo` is not defined",
            "error 9:5-9:37 Config includes are only allowed at the top-level or in a profile",
            "error 9:5-9:37 Invalid include source: '/nf-test/conf/base.config'");
    }
}
