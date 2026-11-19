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

import java.util.ArrayList;
import java.util.Collections;

import nextflow.lang.diag.Severity;
import org.junit.jupiter.api.Test;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * Specifies the diagnostics of the name resolution of a script as lint
 * reports them (ranges, warning widths and messages). The expected lines
 * are what the Groovy-based visitors reported, so that lint output does
 * not change.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class LintParityTest {

    /**
     * Assert the errors ({@code error L:C-L:C message}) and warnings
     * ({@code warning L:C+width message}) of a script, sorted as text.
     */
    private static void assertLint(String contents, String... expected) {
        var analysis = Scripts.analyze(contents);
        var lines = new ArrayList<String>();
        for( var d : analysis.diagnostics(Scripts.main(analysis)) ) {
            if( d.severity() == Severity.HINT )
                continue;
            var s = d.source();
            var span = d.span();
            var position = d.isError()
                ? Scripts.range(d)
                : s.line(span.start()) + ":" + s.column(span.start()) + "+" + span.length();
            lines.add((d.isError() ? "error " : "warning ") + position + " " + Scripts.message(d));
        }
        Collections.sort(lines);
        assertThat(lines).containsExactly(expected);
    }

    /** Declaring a function with the name of a built-in function is an error, also for the getter of a constant. */
    @Test
    void conflictWithBuiltinFunction() {
        assertLint("""
            def file(x) { x }
            def getChannel() { 1 }
            """,
            "error 1:1-1:18 `file` is already declared",
            "error 2:1-2:23 `getChannel` is already declared");
    }

    /** Functions can be overloaded, but not processes or workflows. */
    @Test
    void overloadedFunctions() {
        assertLint("""
            def f(x) { x }
            def f(x, y) { x }
            process f { script: 'x' }
            workflow f { }
            """,
            "error 4:1-4:15 `f` is already declared",
            "error 4:1-4:15 `f` is already declared",
            "error 4:1-4:15 `f` is already declared",
            "warning 2:10+1 Parameter was not used -- prefix with `_` to suppress warning");
    }

    /** Each earlier type with the same name is reported. */
    @Test
    void duplicateTypes() {
        assertLint("""
            record R { a: Integer }
            enum R { A }
            record R { b: Integer }
            """,
            "error 2:1-2:13 `R` is already declared",
            "error 3:1-3:24 `R` is already declared",
            "error 3:1-3:24 `R` is already declared");
    }

    /**
     * The name of the script file is not a type: the runtime names the class
     * of a script {@code Main} or after a hash of its path.
     */
    @Test
    void scriptClassName() {
        assertLint("""
            def g() {
                println main
                println other
            }
            """,
            "error 2:13-2:17 `main` is not defined",
            "error 3:13-3:18 `other` is not defined");
    }

    /** An unrecognized feature flag is an error. */
    @Test
    void featureFlags() {
        assertLint("""
            nextflow.enable.foo = true
            nextflow.preview.recursion = true
            """,
            "error 1:1-1:27 Unrecognized feature flag 'nextflow.enable.foo'");
    }

    /** Duplicate params, and undefined names in a default value are not reported. */
    @Test
    void paramsBlock() {
        assertLint("""
            params {
                a: Integer = 1
                a: String = undefined_default
            }
            workflow {
                println params.a
            }
            """,
            "error 3:5-3:34 Parameter `a` is already declared");
    }

    /** The inputs of an untyped process, and its emit and topic names. */
    @Test
    void legacyProcessInputs() {
        assertLint("""
            process P {
                input:
                val x
                tuple val(meta), path(reads, stageAs: 'x/*')
                each y
                each val(z)
                env(FOO)
                stdin
                output:
                path '*.txt', emit: txt
                tuple val(meta), path("*.bam"), emit: bam, topic: t
                stdout
                val unknown_out
                when:
                x > undefined_when
                script:
                def unused1 = 1
                w = 2
                \"""
                echo $x $meta $reads $y
                \"""
            }
            """,
            "error 13:9-13:20 `unknown_out` is not defined",
            "error 15:9-15:23 `undefined_when` is not defined",
            "error 7:9-7:12 `FOO` is not defined",
            "warning 14:5+4 The `when` section is deprecated -- use conditional logic in the calling workflow, or the `process.when` config option to disable a process at runtime",
            "warning 17:9+7 Variable was declared but not used",
            "warning 18:5+1 Variable was declared but not used");
    }

    /** Directories of the script in a process are discouraged. */
    @Test
    void globalsInProcess() {
        assertLint("""
            process P {
                exec:
                println projectDir
                println baseDir
                println launchDir
                println workDir
                println moduleDir
                println task.cpus
            }
            """,
            "warning 3:13+10 The use of `projectDir` in a process is discouraged -- input files should be provided as process inputs",
            "warning 4:13+7 The use of `baseDir` in a process is discouraged -- input files should be provided as process inputs",
            "warning 5:13+9 The use of `launchDir` in a process is discouraged -- input files should be provided as process inputs",
            "warning 6:13+7 The use of `workDir` in a process is discouraged -- input files should be provided as process inputs");
    }

    /** Unrecognized directives, qualifiers and output directives. */
    @Test
    void unrecognizedDirectives() {
        assertLint("""
            process Q {
                cpus 2
                foo 3
                memory { task.attempt * 1.GB }
                input:
                bar x
                output:
                baz y
                script:
                'echo'
            }
            """,
            "error 3:5-3:10 Unrecognized process directive `foo`",
            "error 6:5-6:10 Unrecognized process input qualifier `bar`",
            "error 6:9-6:10 `x` is not defined",
            "error 8:5-8:10 Unrecognized process output qualifier `baz`",
            "error 8:9-8:10 `y` is not defined");
    }

    /** Takes, implicit declarations, emits and returns in a workflow. */
    @Test
    void workflowScopes() {
        assertLint("""
            workflow W {
                take:
                a
                a
                b
                main:
                def a = 1
                c = 1
                ch = channel.of(1).map { v -> v * 2 }
                ch.map { v -> c = v }
                ch.set { e }
                ch.tap { f }
                params.x = 1
                workflow = 3
                return 1
                emit:
                out = c
                out = e
                f
                g
            }
            """,
            "error 14:5-14:13 Built-in constant or namespace cannot be re-assigned",
            "error 15:5-15:13 Return statement cannot be used in a workflow body -- use `exit()` instead",
            "error 18:5-18:8 Workflow emit `out` is already declared",
            "error 20:5-20:6 `g` is not defined",
            "error 4:5-4:6 `a` is already declared",
            "error 7:9-7:10 `a` is already declared",
            "warning 3:5+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 4:5+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 5:5+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 7:9+1 Variable was declared but not used");
    }

    /** Mutating an external variable in the closure of an operator called as a function. */
    @Test
    void operatorClosures() {
        assertLint("""
            workflow {
                c = 1
                ch = channel.of(1)
                map(ch) { v -> c = v ; d = 1 }
                ch.map { v -> c = v }
                ch | map { v -> v }
            }
            """,
            "error 4:28-4:29 Variables in a closure should be declared with `def`",
            "warning 4:20+1 Mutating an external variable in an operator closure can lead to a race condition",
            "warning 4:28+1 Variable was declared but not used");
    }

    /** params and args are constants of the entry workflow. */
    @Test
    void entryWorkflowParams() {
        assertLint("""
            workflow {
                println params.x
                println args
                params = 2
            }
            def f() {
                println params.x
                println args
            }
            """,
            "error 4:5-4:11 Built-in constant or namespace cannot be re-assigned",
            "warning 4:5+6 Params should be declared at the top-level (i.e. outside the workflow)");
    }

    /** Processes and workflows are called only from a workflow, and not in a closure. */
    @Test
    void dataflowCalls() {
        assertLint("""
            process P { input: val x ; script: 'x' }
            workflow W { take: x ; main: println x }
            def h() {
                P(1)
                W(1)
                channel.of(1).map { v -> P(v) }
            }
            workflow {
                channel.of(1).map { v -> P(v) }
                channel.of(1).map { v -> W(v) }
                P(1, 2)
                W()
            }
            """,
            "error 10:30-10:34 Workflows cannot be called from within a closure",
            "error 4:5-4:9 Processes can only be called from a workflow",
            "error 5:5-5:9 Workflows can only be called from a workflow",
            "error 6:30-6:34 Processes can only be called from a workflow",
            "error 9:30-9:34 Processes cannot be called from within a closure");
    }

    /** The implicit closure parameter, with and without an arrow. */
    @Test
    void implicitClosureParam() {
        assertLint("""
            workflow {
                [1].each { println it }
                [1].each { -> println it }
                [1].each { def it = 2 }
                [1].each { v -> println v }
            }
            """,
            "error 4:20-4:22 `it` is already declared",
            "warning 2:24+2 Implicit closure parameter is deprecated, declare an explicit parameter instead",
            "warning 3:27+2 Implicit closure parameter is deprecated, declare an explicit parameter instead",
            "warning 4:20+2 Variable was declared but not used");
    }

    /** Unused variables and parameters, and the underscore prefix. */
    @Test
    void unusedVariables() {
        assertLint("""
            def k(p1, p2, _p3) {
                def x = 1
                def _y = 2
                def (a, b) = [1, 2]
                try { } catch (ex) { }
                [1].each { v, w -> println v }
                return p1 + a
            }
            """,
            "warning 1:11+2 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 2:9+1 Variable was declared but not used",
            "warning 4:13+1 Variable was declared but not used",
            "warning 5:20+2 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 6:19+1 Parameter was not used -- prefix with `_` to suppress warning");
    }

    /** Assignments of undeclared variables outside a workflow or process. */
    @Test
    void assignments() {
        assertLint("""
            def f() {
                x = 1
                (b) = [1]
                (c, d) = [1, 2]
                e += 1
                def g = 1
                g = 2
            }
            """,
            "error 2:5-2:6 `x` was assigned but not declared",
            "error 3:5-3:8 `b` was assigned but not declared",
            "error 4:6-4:7 `c` was assigned but not declared",
            "error 4:9-4:10 `d` was assigned but not declared",
            "error 5:5-5:6 `e` was assigned but not declared");
    }

    /** Undefined variables, functions and keywords. */
    @Test
    void undefinedNames() {
        assertLint("""
            def f() {
                println undefined_x
                unknown_fn(1)
                for(1)
                switch(1)
                println Foo
                println Channel
                println Math.max(1, 2)
                println Eval.me('1')
                println BigInteger.ONE
            }
            """,
            "error 2:13-2:24 `undefined_x` is not defined",
            "error 3:5-3:15 `unknown_fn` is not defined",
            "error 4:5-4:8 `for` loops are no longer supported",
            "error 5:5-5:11 `switch` statements are no longer supported",
            "error 6:13-6:16 `Foo` is not defined");
    }

    /** Names in parentheses and conditions span the parentheses. */
    @Test
    void parenthesizedNames() {
        assertLint("""
            workflow {
                if ( undefined_if ) { println 1 }
                if (((undefined_if2))) { println 1 }
                x = [1, 2]
                println x[ (undefined_idx) ]
                println x[undefined_idx2]
                println "$undefined_gs.foo ${undefined_gs2}"
                println( (undefined_paren) )
                println (Channel).of(1)
            }
            process P {
                when:
                undefined_when
                script:
                'x'
            }
            """,
            "error 12:5-13:19 `undefined_when` is not defined",
            "error 2:8-2:24 `undefined_if` is not defined",
            "error 3:8-3:27 `undefined_if2` is not defined",
            "error 5:14-5:33 `undefined_idx` is not defined",
            "error 6:14-6:30 `undefined_idx2` is not defined",
            "error 7:15-7:27 `undefined_gs` is not defined",
            "error 7:34-7:47 `undefined_gs2` is not defined",
            "error 8:14-8:31 `undefined_paren` is not defined",
            "warning 12:5+4 The `when` section is deprecated -- use conditional logic in the calling workflow, or the `process.when` config option to disable a process at runtime");
    }

    /** Qualified class names: JDK classes, opaque classes, and properties. */
    @Test
    void qualifiedNames() {
        assertLint("""
            workflow {
                log.info 'x'
                println nextflow.version
                println nextflow.Foo
                println nextflow.util.MemoryUnit.of('1 GB')
                println channel.Foo
                println java.lang.String.valueOf(1)
                println java.util.Map.Entry
                println Foo.bar.Baz
                println foo.Bar
                def m = [:]
                println m.Foo.Bar.Baz
                println groovy.json.JsonOutput.toJson([:])
                println new org.yaml.snakeyaml.Yaml()
                println 1 as nextflow.util.Duration
            }
            """,
            "error 10:13-10:16 `foo` is not defined",
            "error 9:13-9:16 `Foo` is not defined");
    }

    /** Only the JDK declares classes in a {@code java} package, so these are not opaque. */
    @Test
    void qualifiedNamesInJavaPackages() {
        assertLint("""
            def f() {
                def a = java.lang.Strin
                def b = java.util.Lst.of()
                def c: java.util.Lst = null
                def d: List<java.lang.Strin> = null
                def e = new java.util.Lst()
                return [a, b, c, d, e]
            }
            """,
            "error 2:13-2:17 `java` is not defined",
            "error 3:13-3:17 `java` is not defined",
            "error 4:9-4:25 `java.util.Lst` is not defined",
            "error 5:9-5:33 `java.lang.Strin` is not defined",
            "error 6:13-6:32 `java.util.Lst` is not defined");
    }

    /** Undefined types in every position. */
    @Test
    void typeNames() {
        assertLint("""
            nextflow.enable.types = true
            record Rec { x: Integer ; y: Bar ; z: List<Baz> }
            workflow W {
                take:
                b: Nope
                main:
                v = 1
                emit:
                out: Integer = v
                out2: Missing
            }
            def f(x: Integer, y: Unknown1) -> Unknown2 {
                def z: Unknown3 = null
                def l: List<Unknown4> = []
                def m: Map<String, Unknown5<Integer, ?>> = [:]
                def c = { k: Unknown6 -> k }
                def s = x as Unknown7
                def t = x instanceof Unknown8
                def u = new Unknown9()
                def v = new List()
                def w = new java.util.ArrayList()
                try { 1 } catch( e: Unk1 | IOException ) { println e }
                return [z, l, m, c, s, t, u, v, w]
            }
            output {
                a: Unknown10 {
                    path 'x'
                }
            }
            """,
            "error 10:5-10:18 `Missing` is not defined",
            "error 10:5-10:18 `out2` is not defined",
            "error 12:1-24:2 `Unknown2` is not defined",
            "error 12:22-12:30 `Unknown1` is not defined",
            "error 13:9-13:20 `Unknown3` is not defined",
            "error 14:9-14:26 `Unknown4` is not defined",
            "error 15:9-15:45 `Unknown5<java.lang.Integer, java.lang.Object>` is not defined",
            "error 16:13-16:33 `Unknown6` is not defined",
            "error 17:13-17:26 `Unknown7` is not defined",
            "error 18:26-18:34 `Unknown8` is not defined",
            "error 19:13-19:27 `Unknown9` is not defined",
            "error 20:13-20:23 `java.util.List` is an abstract type and cannot be constructed directly",
            "error 22:15-22:59 `Unk1` is not defined",
            "error 25:1-29:2 Output block cannot be defined without an entry workflow",
            "error 26:8-26:17 `Unknown10` is not defined",
            "error 2:27-2:33 `Bar` is not defined",
            "error 2:36-2:48 `Baz` is not defined",
            "error 5:5-5:12 `Nope` is not defined",
            "warning 12:19+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 5:5+1 Parameter was not used -- prefix with `_` to suppress warning");
    }

    /** A qualified class cannot be assigned. */
    @Test
    void typeAssignment() {
        assertLint("""
            workflow {
                java.lang.Integer = 2
                String.x = 1
            }
            """,
            "error 2:5-2:22 `java.lang.Integer` is already defined as a type",
            "error 2:5-2:9 `java` is not defined");
    }

    /** The inputs, stage directives and outputs of a typed process. */
    @Test
    void typedProcess() {
        assertLint("""
            nextflow.enable.types = true
            process P {
                input:
                x: Integer
                record(a: String, b: Qux)
                tuple(c: Integer, d: String)
                stage:
                stageAs 'x', x
                foo 'z'
                output:
                o: Integer = x
                p: Quux
                o: String = 'x'
                topic:
                x >> 'topic'
                script:
                \"""
                echo $x
                \"""
            }
            workflow {
                w = P
            }
            """,
            "error 12:5-12:12 `Quux` is not defined",
            "error 12:5-12:12 `p` is not defined",
            "error 13:5-13:14 Process output `o` is already declared",
            "error 22:9-22:10 Process `P` cannot be used as a variable",
            "error 5:23-5:29 `Qux` is not defined",
            "error 9:5-9:12 Unrecognized stage directive `foo`",
            "warning 10:5+6 Typed process should have only one output -- consider combining outputs into a record",
            "warning 22:5+1 Variable was declared but not used");
    }

    /** The directives of the output block and its index. */
    @Test
    void outputBlock() {
        assertLint("""
            nextflow.enable.types = true
            workflow {
                main:
                ch = channel.of(1)
                publish:
                a = ch
                a = ch
            }
            output {
                a: Channel<Integer> {
                    path 'x'
                    foo 'y'
                    x = 1
                    index {
                        path 'z'
                        bar 1
                        y = 2
                    }
                }
            }
            """,
            "error 12:9-12:16 Unrecognized output directive `foo`",
            "error 13:9-13:14 Invalid output directive",
            "error 16:13-16:18 Unrecognized output index directive `bar`",
            "error 17:13-17:18 Invalid output index directive",
            "error 7:5-7:6 Workflow output `a` is already declared");
    }

    /** The types of agent outputs. */
    @Test
    void agentOutputs() {
        assertLint("""
            nextflow.enable.types = true
            record R { a: Integer ; b: Double }
            agent A {
                foo 1
                input: q: String
                output: ans: Map<String,Integer>
                prompt: "$q"
            }
            agent B {
                input: q: String
                output: ans
                prompt: "$q"
            }
            agent C {
                input: q: String
                output: ans: List<R>
                prompt: "$q"
            }
            agent D {
                input: q: String
                output: x: List
                prompt: "$q"
            }
            agent E {
                input: q: String
                output: x: int
                prompt: "$q"
            }
            agent F {
                input: q: String
                output: x: List<Float>
                prompt: "$q"
            }
            workflow {
                A('x')
            }
            """,
            "error 11:13-11:16 Agent output `ans` should declare a type -- typed outputs are answered by the model",
            "error 11:13-11:16 `ans` is not defined",
            "error 16:13-16:25 Agent output `ans` has unsupported field `b` with type Double -- supported types are Boolean, Float, Integer, List<E>, Path, String, or a record type",
            "error 21:13-21:20 Agent output `x` has unsupported type List -- supported types are Boolean, Float, Integer, List<E>, Path, String, or a record type",
            "error 26:13-26:19 Agent output `x` has unsupported type int -- supported types are Boolean, Float, Integer, List<E>, Path, String, or a record type",
            "error 4:5-4:10 Unrecognized agent directive `foo`",
            "error 6:13-6:37 Agent output `ans` has unsupported type Map<String, Integer> -- supported types are Boolean, Float, Integer, List<E>, Path, String, or a record type");
    }
}
