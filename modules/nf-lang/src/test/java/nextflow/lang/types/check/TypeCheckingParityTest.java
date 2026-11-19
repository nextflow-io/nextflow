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
package nextflow.lang.types.check;

import java.util.ArrayList;
import java.util.Collections;
import java.util.Map;

import nextflow.lang.diag.Severity;
import org.junit.jupiter.api.Test;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * Specifies the diagnostics of typed scripts as lint reports them (ranges,
 * warning widths and messages). The expected lines are what the Groovy-based
 * visitors reported, so that lint output does not change.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class TypeCheckingParityTest {

    /**
     * Assert the errors ({@code error L:C-L:C message}) and warnings
     * ({@code warning L:C+width message}) of a script, sorted as text. A soft
     * type error that spans several lines has width 1.
     */
    private static void assertLint(String contents, Map<String,String> others, String... expected) {
        var checked = TypeCheckingTestUtils.parse(contents, others);
        var lines = new ArrayList<String>();
        for( var d : checked.analysis().diagnostics(checked.module()) ) {
            if( d.severity() == Severity.HINT )
                continue;
            var s = d.source();
            var span = d.span();
            String position;
            if( d.isError() ) {
                position = s.line(span.start()) + ":" + s.column(span.start()) + "-" + s.line(span.end()) + ":" + s.column(span.end());
            }
            else {
                var width = s.line(span.start()) == s.line(span.end()) ? span.length() : TypeCheckingTestUtils.isSoftError(d) ? 1 : span.length();
                if( TypeCheckingTestUtils.isSoftError(d) )
                    width = Math.max(width, 1);
                position = s.line(span.start()) + ":" + s.column(span.start()) + "+" + width;
            }
            lines.add((d.isError() ? "error " : "warning ") + position + " " + TypeCheckingTestUtils.message(d).replace("\n", "\\n"));
        }
        Collections.sort(lines);
        assertThat(lines).containsExactly(expected);
    }

    /**
     * A tuple declaration with the wrong number of names is reported on the
     * names (the Groovy AST gave them no position).
     */
    @Test
    void tupleDeclarationArity() {
        assertLint("""
            nextflow.enable.types = true

            workflow {
                main:
                def t = tuple(1, 'a', true)
                def (a, b) = t
                println(a + b)
            }
            """, Map.of(),
            "error 6:5-6:15 Assignment target with 2 components cannot be assigned to tuple with 3 components");
    }

    /** Calls to an included process, workflow and function; records, enums, params, tuples and maps. */
    @Test
    void includedDefinitions() {
        var others = Map.of(
            "mod.nf", """
                nextflow.enable.types = true

                process STEP {
                    input:
                    r: Record

                    output:
                    r

                    exec:
                    println(r)
                }

                process ALIGN {
                    input:
                    n: Integer
                    s: String

                    output:
                    bam: Path = file('x.bam')
                    log = n + 1

                    exec:
                    println(s)
                }

                def helper(x) {
                    return x * 2
                }
                """);
        assertLint("""
            nextflow.enable.types = true

            include { STEP; ALIGN } from './mod.nf'
            include { helper } from './mod.nf'

            record Sample {
                id: String
                reads: List<Path>
                single: Boolean?
            }

            enum Color { RED, GREEN }

            params {
                input: Path = 'samples.csv'
                count: Integer = 'x'
                flag: Boolean
            }

            workflow {
                main:
                ch = channel.fromPath(params.input).map { p -> record(id: p.baseName, reads: [p]) }
                out = STEP(ch)
                out.view { r -> r.id + r.missing }
                v = ALIGN(channel.value(1), 'x')
                v.bam.view()
                v.log.map { l -> l.size() }
                def h = helper(1)
                h.foo()
                def c = Color.RED
                def c2 = Color.BLUE
                println(params.nope)
                def s: Sample = record(id: 'a', reads: [])
                def s2 = s as Sample
                def s3 = record(id: 1) as Sample
                s.id = 'b'
                def t = tuple(1, 'a', true)
                println(t[1].size())
                println(t[5])
                println(t[-1])
                def m = [a: 1, b: 2]
                println(m.a + 1)
                println(m.c.foo())
            }
            """, others,
            "error 16:5-16:25 Parameter `count` with type Integer cannot be assigned to default value with type String",
            "error 22:18-22:26 Function `fromPath` (with multiple signatures) was called with incorrect number of arguments and/or incorrect argument types",
            "error 27:24-27:28 Unrecognized method `size` for type Integer",
            "error 31:14-31:24 Unrecognized property `BLUE` for type Color",
            "error 32:13-32:24 Unrecognized parameter `nope`",
            "error 35:14-35:37 Record mismatch -- field `id` of Sample expects a String but received a Integer",
            "error 35:14-35:37 Record mismatch -- source record is missing field `reads` required by Sample",
            "error 36:5-36:15 Record fields cannot be assigned -- records are immutable",
            "error 38:18-38:22 Unrecognized method `size` for type String",
            "error 39:13-39:17 Tuple component index is out of range -- it should range between 0 and 2",
            "error 40:14-40:18 Tuple component index should be an integer literal",
            "error 43:17-43:20 Unrecognized method `foo` for type Integer",
            "warning 30:9+1 Variable was declared but not used",
            "warning 31:9+2 Variable was declared but not used",
            "warning 34:9+2 Variable was declared but not used",
            "warning 35:9+2 Variable was declared but not used");
    }

    /** Generic methods of collections with closures, empty collections, ranges, spread-dot. */
    @Test
    void collectionsAndClosures() {
        assertLint("""
            nextflow.enable.types = true

            workflow {
                main:
                def xs = [1, 2, 3]
                def ys = xs.collect { v -> v * 2 }
                def zs = xs.collect { v -> v.toString() }
                zs.first().size()
                def ws = xs.findAll { v -> v > 1 }.collect { v -> v + 'a' }
                def e = []
                e = ['a']
                e.first().foo()
                def m = [:]
                m = [a: 1]
                def f = xs.inject(0) { acc, v -> acc + v }
                def g = xs.sort { a, b -> a <=> b }
                def mixed = [1, 'a']
                def mm = [a: 1, b: 'x']
                mm.a.foo()
                def r = 1..3
                def r2 = 'a'..'c'
                def r3 = 1..'c'
                def r4 = 1.0..2.0
                def n = -'a'
                def bn = ~1
                def ok = xs.every { v -> v }
                def u = xs.collectEntries { v -> [v, v * 2] }
                def grp = xs.groupBy { v -> v % 2 }
                xs.each { v -> println(v.foo) }
                xs.eachWithIndex { v, i -> println(i + v) }
                def nested = [[1, 2], [3]].collect { l -> l.sum() }
                def spread = xs*.toString()
                spread.first().size()
                def sp2 = [file('a')]*.name
                def sp3 = 1*.foo
            }
            """, Map.of(),
            "error 12:15-12:18 Unrecognized method `foo` for type String",
            "error 16:16-16:20 Unrecognized method `sort` for type List<Integer>",
            "error 17:17-17:25 List expression has inconsistent element types -- some elements have type Integer while others have type String",
            "error 22:14-22:20 Lower bound and upper bound of range expression should have the same type",
            "error 23:14-23:22 Range expression with elements of type Float is not supported",
            "error 24:13-24:17 The `-` operator is not defined for an operand with type String",
            "error 27:16-27:30 Unrecognized method `collectEntries` for type List<Integer>",
            "error 29:28-29:33 Unrecognized property `foo` for type Integer",
            "error 30:8-30:21 Unrecognized method `eachWithIndex` for type List<Integer>",
            "error 32:18-32:32 Unrecognized method `toString` for element type Integer",
            "error 35:15-35:21 Spread-dot is only supported for Iterable types",
            "error 7:34-7:42 Unrecognized method `toString` for type Integer",
            "error 8:8-8:13 Unrecognized method `first` for type Iterable<?>",
            "error 9:55-9:62 The `+` operator is not defined for operands with types Integer and String",
            "warning 15:9+1 Variable was declared but not used",
            "warning 16:9+1 Variable was declared but not used",
            "warning 17:9+5 Variable was declared but not used",
            "warning 20:9+1 Variable was declared but not used",
            "warning 21:9+2 Variable was declared but not used",
            "warning 22:9+2 Variable was declared but not used",
            "warning 23:9+2 Variable was declared but not used",
            "warning 24:9+1 Variable was declared but not used",
            "warning 25:9+2 Variable was declared but not used",
            "warning 26:9+2 Variable was declared but not used",
            "warning 27:9+1 Variable was declared but not used",
            "warning 28:9+3 Variable was declared but not used",
            "warning 31:9+6 Variable was declared but not used",
            "warning 34:9+3 Variable was declared but not used",
            "warning 35:9+3 Variable was declared but not used",
            "warning 6:9+2 Variable was declared but not used",
            "warning 9:9+2 Variable was declared but not used");
    }

    /** Channel and value operators: map, join, combine, groupBy, discouraged operators. */
    @Test
    void dataflowOperators() {
        assertLint("""
            nextflow.enable.types = true

            workflow {
                main:
                def ch = channel.of(1, 2, 3)
                def ch2 = channel.of(1, 'a')
                def mapped = ch.map { v -> v * 2 }
                def filtered = ch.filter { v -> v > 1 }
                def coll = ch.collect()
                def flat = ch.flatMap { v -> [v, v] }
                def r = ch.map { v -> record(id: v) }
                def j = r.join(r, by: 'id')
                def j2 = r.join(r.map { x -> record(id: x.id, n: 1) }, by: 'id')
                def j3 = r.join(r, by: 'nope')
                def cmb = ch.combine(channel.of('a'))
                def cmb2 = r.combine(extra: 1)
                def cmb3 = r.combine(extra: ch)
                def tup = ch.map { v -> tuple(v, 'a') }
                def gb = tup.groupBy()
                def cnt = ch.count()
                def red = ch.reduce { a, b -> a + b }
                def mix = channel.empty().mix(ch)
                def topic = channel.topic('versions').map { v -> v.foo }
                def val = channel.value('x').map { s -> s.size() }
                def t2 = tup.map { a, b -> a + b }
                def t3 = tup.map { a, b, c -> a }
                def un = ch.unique()
                def sub = ch.subscribe { v -> println(v) }
                ch.view { v -> v.missing() }
            }
            """, Map.of(),
            "error 14:28-14:34 Join field `nope` is not present in left-hand side",
            "error 14:28-14:34 Join field `nope` is not present in right-hand side",
            "error 17:33-17:35 Named argument of a `combine` operation cannot be a channel -- it must be a dataflow value or plain value",
            "error 24:47-24:51 Unrecognized method `size` for type String",
            "error 25:32-25:37 The `+` operator is not defined for operands with types Integer and String",
            "error 26:22-26:38 Closure with signature (?, ?, ?) -> ? is not compatible with expected signature: (E) -> R",
            "error 28:5-28:47 Cannot assign the result of a call that does not return a value",
            "error 29:22-29:29 Unrecognized method `missing` for type Integer",
            "error 6:29-6:32 Argument with type String is not compatible with parameter of type Integer",
            "warning 10:9+4 Variable was declared but not used",
            "warning 12:9+1 Variable was declared but not used",
            "warning 13:9+2 Variable was declared but not used",
            "warning 14:9+2 Variable was declared but not used",
            "warning 15:9+3 Variable was declared but not used",
            "warning 16:9+4 Variable was declared but not used",
            "warning 17:9+4 Variable was declared but not used",
            "warning 19:9+2 Variable was declared but not used",
            "warning 20:18+5 Operator `count` is discouraged from use with static typing",
            "warning 20:9+3 Variable was declared but not used",
            "warning 21:9+3 Variable was declared but not used",
            "warning 22:9+3 Variable was declared but not used",
            "warning 23:9+5 Variable was declared but not used",
            "warning 24:9+3 Variable was declared but not used",
            "warning 25:9+2 Variable was declared but not used",
            "warning 26:27+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 26:30+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 26:9+2 Variable was declared but not used",
            "warning 27:9+2 Variable was declared but not used",
            "warning 28:9+3 Variable was declared but not used",
            "warning 6:9+3 Variable was declared but not used",
            "warning 7:9+6 Variable was declared but not used",
            "warning 8:9+8 Variable was declared but not used",
            "warning 9:9+4 Variable was declared but not used");
    }

    /** Return statements, inferred return types, default params, overloads and forward references. */
    @Test
    void functionsAndReturns() {
        assertLint("""
            nextflow.enable.types = true

            def f1(x: Integer) -> Integer {
                if( x > 1 )
                    return 1
            }

            def f2(x: Integer) -> String {
                return x
            }

            def f3(x) {
                if( x )
                    return 1
                return 'a'
            }

            def f4(x: Integer) -> Integer {
                if( x > 1 ) {
                    return 1
                }
                else {
                    'a'
                }
            }

            def f5() -> void {
                return 1
            }

            def f6(a: Integer, b: String = 'x') {
                return a
            }

            def f7(a: Integer) {
                def r = [1].collect { v -> return 'a' }
                return r
            }

            def f8() -> Integer {
            }

            def g(x: Integer) { return x }
            def g(x: String) { return x }

            workflow {
                main:
                f6()
                f6(1)
                f6(1, 2)
                f6(1, 'a', 3)
                def r = f3(1)
                r.foo()
                def r7 = f7(1)
                r7.first().size()
                g(1)
                g('a')
                g(true)
                g(foo())
                def v = f5()
                def later = h(1)
                later.bar()
            }

            def h(x: Integer) {
                return 'hello'
            }

            def foo() {
                return [:]
            }
            """, Map.of(),
            "error 23:9-23:12 Return value with type String does not match previous return type (Integer)",
            "error 28:5-28:13 Return value with type Integer does not match the declared return type (void)",
            "error 40:1-41:2 Missing return statement",
            "error 48:5-48:7 Function `f6` expects 1 to 2 argument(s) but received 0",
            "error 4:5-5:17 Missing return statement",
            "error 50:11-50:12 Argument with type Integer is not compatible with parameter of type String",
            "error 51:5-51:7 Function `f6` expects 1 to 2 argument(s) but received 3",
            "error 53:7-53:10 Unrecognized method `foo` for type String",
            "error 55:8-55:13 Unrecognized method `first` for type Iterable<String>",
            "error 58:5-58:6 Function `g` (with multiple signatures) was called with incorrect number of arguments and/or incorrect argument types",
            "error 59:5-59:6 Function `g` (with multiple signatures) was called with incorrect number of arguments and/or incorrect argument types",
            "error 60:5-60:17 Cannot assign the result of a call that does not return a value",
            "error 62:11-62:14 Unrecognized method `bar` for type String",
            "error 9:5-9:13 Return value with type Integer does not match the declared return type (String)",
            "warning 31:20+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 35:8+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 36:27+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 60:9+1 Variable was declared but not used",
            "warning 65:7+1 Parameter was not used -- prefix with `_` to suppress warning");
    }

    /** Typed process directives, inputs, stage, outputs and topics, and process calls. */
    @Test
    void processes() {
        assertLint("""
            nextflow.enable.types = true

            process P {
                cpus { 2 }
                memory 4.GB
                tag 123
                publishDir 'x', mode: 'copy', nope: true

                input:
                x: Integer
                record(id: String, f: Path)
                tuple(a: String, b: Integer)

                stage:
                stageAs f, 'in.txt'
                env 'FOO', x

                output:
                y: String = x
                z: Integer
                w: Path = file('w')

                topic:
                x >> 'topic'
                x >> 1

                script:
                z = 1
                \"""
                echo ${x} ${a} ${b}
                \"""
            }

            process Q {
                input:
                s: String

                output:
                file('out')

                script:
                "echo ${s}"
            }

            process R {
                exec:
                println 'x'
            }

            workflow {
                main:
                def a = P(1, record(id: 'a', f: file('f')), tuple('a', 1))
                a.y.view()
                a.nope.view()
                def b = P(channel.of(1), channel.of(record(id: 'a', f: file('f'))), tuple('a', 'b'))
                def c = Q(1)
                def d = Q(channel.of('a'))
                d.view { p -> p.name }
                def e = R()
                def f = Q()
            }
            """, Map.of(),
            "error 16:16-16:17 Argument with type Integer is not compatible with parameter of type String",
            "error 19:5-19:18 Assignment target with type String cannot be assigned to value with type Integer",
            "error 25:10-25:11 Topic name should be a String but was specified as a Integer",
            "error 54:5-54:11 Unrecognized property `nope` for type Record {\\n    y: Value<String>\\n    z: Value<Integer>\\n    w: Value<Path>\\n}",
            "error 55:13-55:89 Process `P` was called with multiple channel arguments which can lead to non-deterministic behavior -- make sure that at most one argument is a channel and that all other arguments are dataflow values",
            "error 55:73-55:88 Argument with type Tuple<String, String> is not compatible with process input of type Tuple<String, Integer>",
            "error 56:15-56:16 Argument with type Integer is not compatible with process input of type String",
            "error 59:5-59:16 Cannot assign the result of a call that does not return a value",
            "error 60:13-60:14 Process `Q` expects 1 argument(s) but received 0",
            "error 6:9-6:12 Argument with type Integer is not compatible with parameter of type String",
            "warning 18:5+6 Typed process should have only one output -- consider combining outputs into a record",
            "warning 4:5+4 Closure is no longer required for dynamic process directives",
            "warning 55:9+1 Variable was declared but not used",
            "warning 56:9+1 Variable was declared but not used",
            "warning 59:9+1 Variable was declared but not used",
            "warning 60:9+1 Variable was declared but not used");
    }

    /** Typed workflow takes and emits, and workflow calls. */
    @Test
    void workflows() {
        assertLint("""
            nextflow.enable.types = true

            workflow W1 {
                take:
                ch: Channel<Integer>
                v: Value<String>
                n: Integer

                main:
                out = ch.map { x -> x + n }

                emit:
                out
            }

            workflow W2 {
                take:
                ch: Channel<Integer>

                main:
                a = ch.map { x -> x.toString() }
                b = 1

                emit:
                a
                b
                c: Channel<String> = a
                d: Integer = b
                e: Channel<Integer> = a
            }

            workflow W3 {
                main:
                x = channel.of(1)

                emit:
                x: Channel<String>
            }

            workflow {
                main:
                def r1 = W1(channel.of(1), channel.value('a'), 1)
                r1.view()
                def r2 = W2(channel.of(1))
                r2.a.view { s -> s.size() }
                r2.b.view()
                r2.zz.view()
                W1(channel.of('a'), 1, 2)
                W1(1)
                def r3 = W3()
                def nothing = W4()
            }

            workflow W4 {
                main:
                println('x')
            }
            """, Map.of(),
            "error 21:25-21:33 Unrecognized method `toString` for type Integer",
            "error 28:5-28:15 Workflow emit `d` must be declared as a Channel or Value, not Integer",
            "error 37:5-37:23 Workflow emit `x` with type Channel<String> cannot be assigned to value with type Channel<Integer>",
            "error 47:5-47:10 Unrecognized property `zz` for type Record {\\n    a: Channel<?>\\n    b: Value<Integer>\\n    c: Channel<String>\\n    d: Value<Integer>\\n    e: Channel<Integer>\\n}",
            "error 48:25-48:26 Argument with type Integer is not compatible with parameter of type Value<String>",
            "error 48:8-48:23 Argument with type Channel<String> is not compatible with parameter of type Channel<Integer>",
            "error 49:5-49:7 Workflow `W1` expects 3 argument(s) but received 1",
            "error 51:5-51:23 Cannot assign the result of a call that does not return a value",
            "warning 50:9+2 Variable was declared but not used",
            "warning 51:9+7 Variable was declared but not used",
            "warning 6:5+1 Parameter was not used -- prefix with `_` to suppress warning");
    }

    /** The params block, publish section and output block. */
    @Test
    void workflowOutputs() {
        assertLint("""
            nextflow.enable.types = true

            params {
                outdir: String = 'results'
                n: Integer = 1
            }

            workflow {
                main:
                ch = channel.of(1, 2)
                files = ch.map { v -> file("${v}.txt") }
                println(params.outdir.size())
                println(params.n + 'x')
                println(params.missing)

                publish:
                files = files
                nums = ch
                extra = ch
                bad = 1
            }

            output {
                files: Channel<Path> {
                    path { p -> p >> 'x' }
                }
                nums: Channel<String> {
                    path 'nums'
                }
                bad: Integer {
                    path { v -> v >> 1 ; 'x' }
                    index {
                        path 'index.csv'
                    }
                }
            }
            """, Map.of(),
            "error 12:27-12:31 Unrecognized method `size` for type String",
            "error 13:13-13:27 The `+` operator is not defined for operands with types Integer and String",
            "error 14:13-14:27 Unrecognized parameter `missing`",
            "error 18:5-18:14 Workflow output `nums` with type Channel<String> cannot be assigned to value with type Channel<Integer>",
            "error 19:5-19:15 Workflow output `extra` was assigned in the entry workflow but not declared in the output block",
            "error 31:21-31:22 Publish source should be a Path or Iterable<Path> but was specified as a Integer",
            "error 31:26-31:27 Publish target should be a String but was specified as a Integer",
            "error 31:30-31:33 Statement is not a valid publish statement (hint: make sure right-hand side of `>>` expression is wrapped in parentheses)");
    }

    /** Nullable types, conditional expressions, compound assignments, casts and binary operators. */
    @Test
    void conditionalsCastsAndOperators() {
        assertLint("""
            nextflow.enable.types = true

            workflow {
                main:
                def a: String? = null
                def b = a ?: 'x'
                def c = true ? 1 : 'a'
                def d = true ? 1 : null
                def e = true ? null : 'a'
                def f = true ? [1] : []
                def g = true ? [] : ['a']
                def h = true ? null : null
                def i = (a != null) ? a : 'y'
                i.size()
                d.foo()
                def x = 1
                x += 'a'
                x -= 1
                x *= 2.0
                def y = 'a'
                y += 1
                y <<= 2
                def z: Integer = 1
                z = 'a'
                z = null
                def w = 1 as String
                def w2 = 'PT1S' as Duration
                def w3 = [1] as Set
                def w4 = 1 as Path
                def k = 1 == 'a'
                def k2 = [1] == ['a']
                def k3 = record(a: 1) == record(b: 2)
                def k4 = 'a' =~ /a/
                def k5 = 'a' ==~ /a/
                def k6 = 1 =~ 2
                def k7 = 1 in [1, 2]
                def k8 = 'a' in [1, 2]
                def k9 = 1 < 'a'
                def k10 = 1 <=> 2
                def l = 1 << 2
                def l2 = [1] << 2
                def l3 = 2 ** 3
                def l4 = 1 / 2
                def l5 = 1 & 1
                def l6 = true && 1
                def l7 = !1
                def l8 = 1 instanceof Integer
                def l9 = 'a' * 3
                def l10 = 'a' - 1
            }
            """, Map.of(),
            "error 14:7-14:11 Unrecognized method `size` for type String?",
            "error 15:7-15:10 Unrecognized method `foo` for type Integer?",
            "error 17:5-17:13 The `+=` operator is not defined for operands with types Integer and String",
            "error 19:5-19:13 Assignment target with type Integer cannot be assigned to value with type Float",
            "error 21:5-21:11 The `+=` operator is not defined for operands with types String and Integer",
            "error 22:5-22:12 The `<<=` operator is not defined for operands with types String and Integer",
            "error 24:5-24:12 Assignment target with type Integer cannot be assigned to value with type String",
            "error 26:13-26:24 Value of type Integer cannot be cast to String",
            "error 28:14-28:24 Value of type List<Integer> cannot be cast to Set",
            "error 29:14-29:23 Value of type Integer cannot be cast to Path",
            "error 30:13-30:21 The `==` operator is not defined for operands with types Integer and String",
            "error 31:14-31:26 The `==` operator is not defined for operands with types List<Integer> and List<String>",
            "error 35:14-35:20 The `=~` operator is not defined for operands with types Integer and Integer",
            "error 37:14-37:27 The `in` operator is not defined for operands with types String and List<Integer>",
            "error 38:14-38:21 The `<` operator is not defined for operands with types Integer and String",
            "error 41:14-41:22 The `<<` operator is not defined for operands with types List<Integer> and Integer",
            "error 49:15-49:22 The `-` operator is not defined for operands with types String and Integer",
            "error 7:13-7:27 Conditional expression has inconsistent types -- true branch has type Integer but false branch has type String",
            "warning 10:9+1 Variable was declared but not used",
            "warning 11:9+1 Variable was declared but not used",
            "warning 12:9+1 Variable was declared but not used",
            "warning 26:9+1 Variable was declared but not used",
            "warning 27:9+2 Variable was declared but not used",
            "warning 28:9+2 Variable was declared but not used",
            "warning 29:9+2 Variable was declared but not used",
            "warning 30:9+1 Variable was declared but not used",
            "warning 31:9+2 Variable was declared but not used",
            "warning 32:9+2 Variable was declared but not used",
            "warning 33:9+2 Variable was declared but not used",
            "warning 34:9+2 Variable was declared but not used",
            "warning 35:9+2 Variable was declared but not used",
            "warning 36:9+2 Variable was declared but not used",
            "warning 37:9+2 Variable was declared but not used",
            "warning 38:9+2 Variable was declared but not used",
            "warning 39:9+3 Variable was declared but not used",
            "warning 40:9+1 Variable was declared but not used",
            "warning 41:9+2 Variable was declared but not used",
            "warning 42:9+2 Variable was declared but not used",
            "warning 43:9+2 Variable was declared but not used",
            "warning 44:9+2 Variable was declared but not used",
            "warning 45:9+2 Variable was declared but not used",
            "warning 46:9+2 Variable was declared but not used",
            "warning 47:9+2 Variable was declared but not used",
            "warning 48:9+2 Variable was declared but not used",
            "warning 49:9+3 Variable was declared but not used",
            "warning 6:9+1 Variable was declared but not used",
            "warning 7:9+1 Variable was declared but not used",
            "warning 9:9+1 Variable was declared but not used");
    }

    /** Untyped values as arguments, closure params, destructuring, static and instance methods of Java classes. */
    @Test
    void untypedValuesAndJavaClasses() {
        assertLint("""
            nextflow.enable.types = true

            def fn(x: Integer, y: String) {
                return y
            }

            workflow {
                main:
                def u
                def v = u
                def w = fn(u, u)
                w.size()
                def q = fn(v, 1)
                def p = [1, 2].collect { a, b -> a }
                def p2 = [[1, 'a']].collect { a, b -> a }
                def p3 = [tuple(1, 'a')].collect { a, b -> b.size() }
                def p4 = [tuple(1, 'a')].collect { a: Integer, b: Integer -> b }
                def p5 = [1].collect { x: String -> x }
                def p6 = [1].collect { -> 1 }
                def p7 = [1].collect { it * 2 }
                def p8 = [1, 2].toSorted { a, b -> a <=> b }
                def p9 = file('x').text.readLines().collect { l -> l.trim() }
                def p10 = Math.max(1, 2.0)
                def p11 = List.of(1, 2)
                def p12 = String.valueOf(1)
                def p13 = Integer.parseInt('1') + 'a'
                def p14 = new File('x').name.foo()
                def p15 = new java.util.Date().foo()
                def p16 = System.getenv('X').size()
                def p17 = [1, 2].stream().map { x -> x }.toList()
                def p18 = file('x').getName().size()
                def p19 = file('x').extension.foo()
                def p20 = file('x').getExtension().foo()
                def p21 = 13.GB.toBytes() + 'x'
                def p22 = 'a'.tokenize(',').first().foo()
                def p23 = [a: 1].each { k, val -> println(k.size() + val) }
                def p24 = [a: 1].collect { e -> e.key.size() }
            }
            """, Map.of(),
            "error 12:7-12:11 Unrecognized method `size` for type String",
            "error 13:19-13:20 Argument with type Integer is not compatible with parameter of type String",
            "error 14:28-14:41 Closure with signature (?, ?) -> ? is not compatible with expected signature: (E) -> R",
            "error 15:15-15:23 List expression has inconsistent element types -- some elements have type Integer while others have type String",
            "error 15:33-15:46 Closure with signature (?, ?) -> ? is not compatible with expected signature: (E) -> R",
            "error 16:50-16:54 Unrecognized method `size` for type String",
            "error 17:38-17:69 Closure with signature (Integer, Integer) -> ? is not compatible with expected signature: (E) -> R",
            "error 18:26-18:44 Closure with signature (String) -> ? is not compatible with expected signature: (E) -> R",
            "error 19:26-19:34 Closure with signature () -> ? is not compatible with expected signature: (E) -> R",
            "error 20:26-20:36 Closure with signature () -> ? is not compatible with expected signature: (E) -> R",
            "error 26:15-26:42 The `+` operator is not defined for operands with types Integer and String",
            "error 27:15-27:33 Unrecognized property `name` for type File",
            "error 28:36-28:39 Unrecognized method `foo` for type java.util.Date",
            "error 29:34-29:38 Unrecognized method `size` for type String",
            "error 30:22-30:28 Unrecognized method `stream` for type List<Integer>",
            "error 31:35-31:39 Unrecognized method `size` for type String",
            "error 32:35-32:38 Unrecognized method `foo` for type String",
            "error 33:40-33:43 Unrecognized method `foo` for type String",
            "error 34:15-34:36 The `+` operator is not defined for operands with types Integer and String",
            "error 35:41-35:44 Unrecognized method `foo` for type String",
            "error 36:49-36:53 Unrecognized method `size` for type String",
            "error 36:5-36:64 Cannot assign the result of a call that does not return a value",
            "error 37:22-37:29 Unrecognized method `collect` for type Map<String, Integer>",
            "warning 13:9+1 Variable was declared but not used",
            "warning 14:33+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 14:9+1 Variable was declared but not used",
            "warning 15:38+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 15:9+2 Variable was declared but not used",
            "warning 16:40+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 16:9+2 Variable was declared but not used",
            "warning 17:40+1 Parameter was not used -- prefix with `_` to suppress warning",
            "warning 17:9+2 Variable was declared but not used",
            "warning 18:9+2 Variable was declared but not used",
            "warning 19:9+2 Variable was declared but not used",
            "warning 20:28+2 Implicit closure parameter is deprecated, declare an explicit parameter instead",
            "warning 20:9+2 Variable was declared but not used",
            "warning 21:9+2 Variable was declared but not used",
            "warning 22:9+2 Variable was declared but not used",
            "warning 23:9+3 Variable was declared but not used",
            "warning 24:9+3 Variable was declared but not used",
            "warning 25:9+3 Variable was declared but not used",
            "warning 26:9+3 Variable was declared but not used",
            "warning 27:9+3 Variable was declared but not used",
            "warning 28:9+3 Variable was declared but not used",
            "warning 29:9+3 Variable was declared but not used",
            "warning 30:9+3 Variable was declared but not used",
            "warning 31:9+3 Variable was declared but not used",
            "warning 32:9+3 Variable was declared but not used",
            "warning 33:9+3 Variable was declared but not used",
            "warning 34:9+3 Variable was declared but not used",
            "warning 35:9+3 Variable was declared but not used",
            "warning 36:9+3 Variable was declared but not used",
            "warning 37:9+3 Variable was declared but not used",
            "warning 3:8+1 Parameter was not used -- prefix with `_` to suppress warning");
    }

    /** Calls to an included pipeline and its params as a record type. */
    @Test
    void includedPipeline() {
        var others = Map.of(
            "pipe.nf", """
                nextflow.enable.types = true

                params {
                    input: String
                    opt: Integer = 1
                    nul: String?
                }

                workflow {
                    main:
                    ch = channel.of(params.input)

                    publish:
                    out = ch
                }

                output {
                    out: Channel<String> {
                        path 'x'
                    }
                }
                """);
        assertLint("""
            nextflow.enable.types = true

            include { workflow as PIPE } from './pipe.nf'
            include { params as PipeParams } from './pipe.nf'

            workflow {
                main:
                def r = PIPE(record(input: 'x'))
                r.out.view()
                PIPE()
                PIPE(1)
                PIPE(record(input: 1, nope: 2))
                PIPE(record(other: 1))
                def pp: PipeParams = record(input: 'x')
                println(pp.input.size())
            }
            """, others,
            "error 10:5-10:11 Pipeline `PIPE` should be called with a record",
            "error 11:10-11:11 Pipeline `PIPE` should be called with a record, but received a Integer",
            "error 12:10-12:35 Param `input` expects a String but received a Integer",
            "error 12:10-12:35 Param `nope` is not defined by pipeline `PIPE`",
            "error 13:10-13:26 Param `other` is not defined by pipeline `PIPE`",
            "error 13:5-13:27 Pipeline `PIPE` requires the following params: input",
            "error 15:22-15:26 Unrecognized method `size` for type String?",
            "error 9:5-9:10 Unrecognized property `out` for type Channel<String>");
    }

    /** A declared Object or a wildcard type argument is not untyped: its members are unknown. */
    @Test
    void objectAndWildcards() {
        assertLint("""
            nextflow.enable.types = true

            process P {
                input:
                x: Integer

                output:
                y: Integer = task.accelerator.request + 1

                script:
                def a = task.previousTrace
                def b = a.foo + 1
                def c = task.pod[0] + 1
                \"""
                echo ${x}
                \"""
            }

            workflow {
                main:
                def k = groupKey('a', 2)
                def k2 = k + 1
                k.foo()
                def xs = file('a.csv').splitCsv()
                xs[0] + 1
                xs.first().foo()
                def m: Object = 1
                m + 1
                m.bar()
                def e = []
                e + 1
                e.first() + 1
            }
            """, Map.of(),
            "error 12:13-12:22 The `+` operator is not defined for operands with types ? and Integer",
            "error 13:13-13:28 The `+` operator is not defined for operands with types ? and Integer",
            "error 22:14-22:19 The `+` operator is not defined for operands with types ? and Integer",
            "error 23:7-23:10 Unrecognized method `foo` for type ?",
            "error 25:5-25:14 The `+` operator is not defined for operands with types ? and Integer",
            "error 26:16-26:19 Unrecognized method `foo` for type ?",
            "error 28:5-28:10 The `+` operator is not defined for operands with types ? and Integer",
            "error 29:7-29:10 Unrecognized method `bar` for type ?",
            "error 31:5-31:10 The `+` operator is not defined for operands with types List<E> and Integer",
            "error 8:18-8:46 The `+` operator is not defined for operands with types ? and Integer",
            "warning 12:9+1 Variable was declared but not used",
            "warning 13:9+1 Variable was declared but not used",
            "warning 22:9+2 Variable was declared but not used");
    }

    /** The overloads of a static method of a Java class are tried in the order of its class file. */
    @Test
    void staticMethodOverloads() {
        assertLint("""
            nextflow.enable.types = true

            workflow {
                main:
                def a = 1
                def b = 2
                def c = Math.min(a, b)
                c = 'x'
                def d = Math.min(1, 2)
                d = 'y'
                def e: String = Math.max(1.0, 2.0)
                a = Math.min(a, 3)
            }
            """, Map.of(),
            "error 10:5-10:12 Assignment target with type Integer cannot be assigned to value with type String",
            "error 11:5-11:39 Assignment target with type String cannot be assigned to value with type Float",
            "error 8:5-8:12 Assignment target with type Integer cannot be assigned to value with type String",
            "warning 11:9+1 Variable was declared but not used");
    }

    /** The `%` operator is defined for numbers (the Groovy-based checker lost it with Groovy 5). */
    @Test
    void remainderOperator() {
        assertLint("""
            nextflow.enable.types = true

            workflow {
                main:
                def a: Integer = 1
                def b = a % 2
                def c = a + 1
                println(b + c)
            }

            def f1(n: Integer) -> Boolean {
                return n % 2 == 0
            }

            def f2(n: Integer) {
                return n + 2
            }

            def f3(n: Integer, s: String, p: Path, m: Map<String,Integer>, l: List<Integer>) {
                println(s + 'x')
                println(s.size())
                println(n.intdiv(2))
                println(p.name)
                println(m.size())
                println(l + [1])
                println(n * 2)
            }

            def f4(n: Integer) -> Integer {
                def x: Integer = n
                return x % 2
            }

            process P {
                input:
                x: Integer

                output:
                y: Integer = x % 2

                script:
                "echo ${x % 3}"
            }
            """, Map.of(),
            "error 21:15-21:19 Unrecognized method `size` for type String");
    }

    /**
     * A wildcard type argument written in a script is untyped (unlike a
     * declared Object), and an enum type has the methods of java.lang.Enum.
     */
    @Test
    void scriptWildcardsAndEnums() {
        assertLint("""
            nextflow.enable.types = true

            enum Color { RED, GREEN }

            def f1(xs: List<?>, m: Map<String,?>, ys: List<Object>) {
                def a: Integer = xs[0]
                def b = m.x.y
                def c = xs.first().foo()
                def d: Integer = ys[0]
                println(a + b + c + d)
            }

            def f2(c: Color) -> String {
                def i: Integer = c.ordinal()
                def n: Integer = c.name()
                def o = c.compareTo(Color.GREEN)
                def v = Color.valueOf('RED')
                def w = Color.values()
                c.foo()
                println(i + n + o + v + w)
                return c.name()
            }
            """, Map.of(),
            "error 15:5-15:30 Assignment target with type Integer cannot be assigned to value with type String",
            "error 17:19-17:26 Function `valueOf` expects 2 argument(s) but received 1",
            "error 18:19-18:25 Unrecognized method `values` for type Color",
            "error 19:7-19:10 Unrecognized method `foo` for type Color",
            "error 9:5-9:27 Assignment target with type Integer cannot be assigned to value with type ?");
    }

}
