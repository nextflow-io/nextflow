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

package nextflow.script

import java.nio.file.Files

import nextflow.util.ArrayBag
import nextflow.util.HashBag

import test.Dsl2Spec

import static test.ScriptHelper.*

/**
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class DataflowTypesTest extends Dsl2Spec {

    def 'should allow legacy workflow to call legacy process/workflow' () {
        given:
        def folder = Files.createTempDirectory('test')

        folder.resolve('main.nf').text = '''
            include { foo ; bar } from './module.nf'

            workflow {
                ch = channel.of(1, 2, 3)
                bar(foo(ch))
            }
            '''

        folder.resolve('module.nf').text = '''
            process foo {
                input:
                val x

                output:
                val y

                exec:
                y = x * 2
            }

            workflow bar {
                take:
                ys

                emit:
                ys.map { y -> y % 3 }
            }
            '''

        when:
        runScript(folder.resolve('main.nf'))
        then:
        noExceptionThrown()

        cleanup:
        folder?.deleteDir()
    }

    def 'should allow legacy workflow to call typed process/workflow' () {
        given:
        def folder = Files.createTempDirectory('test')

        folder.resolve('main.nf').text = '''
            include { foo ; bar } from './module.nf'

            workflow {
                ch = channel.of(1, 2, 3)
                bar(foo(ch))
            }
            '''

        folder.resolve('module.nf').text = '''
            nextflow.enable.types = true

            process foo {
                input:
                x: Integer

                output:
                y: Integer

                exec:
                y = x * 2
            }

            workflow bar {
                take:
                ys: Channel<Integer>

                emit:
                ys.map { y -> y * 2 }
            }
            '''

        when:
        runScript(folder.resolve('main.nf'))
        then:
        noExceptionThrown()

        cleanup:
        folder?.deleteDir()
    }

    def 'should allow typed workflow to call legacy process/workflow' () {
        given:
        def folder = Files.createTempDirectory('test')

        folder.resolve('main.nf').text = '''
            nextflow.enable.types = true

            include { foo ; bar } from './module.nf'

            workflow {
                ch = channel.of(1, 2, 3)
                bar(foo(ch))
            }
            '''

        folder.resolve('module.nf').text = '''
            process foo {
                input:
                val x

                output:
                val y

                exec:
                y = x * 2
            }

            workflow bar {
                take:
                ys

                emit:
                ys.map { y -> y % 3 }
            }
            '''

        when:
        runScript(folder.resolve('main.nf'))
        then:
        noExceptionThrown()

        cleanup:
        folder?.deleteDir()
    }

    def 'should allow typed workflow to call typed process/workflow' () {
        given:
        def folder = Files.createTempDirectory('test')

        folder.resolve('main.nf').text = '''
            nextflow.enable.types = true

            include { foo ; bar } from './module.nf'

            workflow {
                ch = channel.of(1, 2, 3)
                bar(foo(ch))
            }
            '''

        folder.resolve('module.nf').text = '''
            nextflow.enable.types = true

            process foo {
                input:
                x: Integer

                output:
                y: Integer

                exec:
                y = x * 2
            }

            workflow bar {
                take:
                ys: Channel<Integer>

                emit:
                ys.map { y -> y * 2 }
            }
            '''

        when:
        runScript(folder.resolve('main.nf'))
        then:
        noExceptionThrown()

        cleanup:
        folder?.deleteDir()
    }

    def 'should access multiple named outputs of legacy process as record in typed workflow' () {
        given:
        def folder = Files.createTempDirectory('test')

        folder.resolve('main.nf').text = '''
            nextflow.enable.types = true

            include { foo } from './module.nf'

            workflow {
                r = foo(channel.of(1, 2, 3))
                r.zeta.map { v -> "zeta:$v" }
                    .mix(r.alpha.map { v -> "alpha:$v" })
                    .mix(r.mid.map { v -> "mid:$v" })
                    .collect()
            }
            '''

        folder.resolve('module.nf').text = '''
            process foo {
                input:
                val x

                output:
                val a, emit: zeta
                val b, emit: alpha
                val c, emit: mid

                exec:
                a = "zeta-$x"
                b = "alpha-$x"
                c = "mid-$x"
            }
            '''

        when:
        def result = runScript(folder.resolve('main.nf'))
        then:
        result.val.sort() == ['alpha:alpha-1', 'alpha:alpha-2', 'alpha:alpha-3', 'mid:mid-1', 'mid:mid-2', 'mid:mid-3', 'zeta:zeta-1', 'zeta:zeta-2', 'zeta:zeta-3']

        cleanup:
        folder?.deleteDir()
    }

    def 'should validate record fields of process record input' () {
        when:
        runScript('''
            nextflow.enable.types = true

            record Sample {
                id: String
                fastq: Path?
            }

            process foo {
                input:
                sample: Sample

                exec:
                true
            }

            workflow {
                foo(record(fastq: null))
            }
            ''')
        then:
        def e = thrown(Exception)
        e.message.contains('input field `id` at index 0 cannot be null')
    }

    def 'should allow typed workflow to call function with dataflow parameters' () {
        when:
        def result = runScript('''
            nextflow.enable.types = true

            workflow {
                ch = addSuffix(channel.of('a', 'b'))
                collectAll(ch)
            }

            def addSuffix(ch: Channel<String>) -> Channel<String> {
                return ch.map { s -> s + '_x' }
            }

            def collectAll(ch: Channel<String>) -> Value<Bag<String>> {
                return ch.collect()
            }
            ''')
        then:
        result.val instanceof HashBag
        result.val.sort() == ['a_x', 'b_x']
    }

    def 'should allow typed workflow to call function with value parameter' () {
        when:
        def result = runScript('''
            nextflow.enable.types = true

            workflow {
                sizeOf(channel.of(1, 2).collect())
            }

            def sizeOf(v: Value<Bag<Integer>>) -> Value<Integer> {
                return v.map { b -> b.size() }
            }
            ''')
        then:
        result.val == 2
    }

    def 'should allow typed workflow to call included function with untyped parameter' () {
        given:
        def folder = Files.createTempDirectory('test')

        folder.resolve('main.nf').text = '''
            nextflow.enable.types = true

            include { gather } from './module.nf'

            workflow {
                gather(channel.of('a', 'b'))
            }
            '''

        folder.resolve('module.nf').text = '''
            nextflow.enable.types = true

            def gather(ch) {
                return ch.collect()
            }
            '''

        when:
        def result = runScript(folder.resolve('main.nf'))
        then:
        result.val instanceof HashBag
        result.val.sort() == ['a', 'b']

        cleanup:
        folder?.deleteDir()
    }

    def 'should allow typed workflow to call included legacy function' () {
        given:
        def folder = Files.createTempDirectory('test')

        folder.resolve('main.nf').text = '''
            nextflow.enable.types = true

            include { gather } from './module.nf'

            workflow {
                gather(channel.of('a', 'b'))
            }
            '''

        folder.resolve('module.nf').text = '''
            def gather(ch) {
                return ch.collect()
            }
            '''

        when:
        def result = runScript(folder.resolve('main.nf'))
        then:
        result.val instanceof ArrayBag
        result.val.sort() == ['a', 'b']

        cleanup:
        folder?.deleteDir()
    }

    def 'should allow legacy workflow to call and pipe typed function' () {
        given:
        def folder = Files.createTempDirectory('test')

        folder.resolve('main.nf').text = '''
            include { addSuffix ; collectAll } from './module.nf'

            workflow {
                direct = addSuffix(channel.of('a', 'b')).toSortedList()
                piped = channel.of('a', 'b') | addSuffix | collectAll
                [direct, piped]
            }
            '''

        folder.resolve('module.nf').text = '''
            nextflow.enable.types = true

            def addSuffix(ch: Channel<String>) -> Channel<String> {
                return ch.map { s -> s + '_x' }
            }

            def collectAll(ch: Channel<String>) -> Value<Bag<String>> {
                return ch.collect()
            }
            '''

        when:
        def result = runScript(folder.resolve('main.nf'))
        then:
        result[0].val == ['a_x', 'b_x']
        result[1].val instanceof HashBag
        result[1].val.sort() == ['a_x', 'b_x']

        cleanup:
        folder?.deleteDir()
    }

    def 'should spread multi-output process into typed function parameters' () {
        given:
        def folder = Files.createTempDirectory('test')

        folder.resolve('main.nf').text = '''
            include { tagBoth } from './module.nf'

            process foo {
                input:
                val x

                output:
                val a
                val b

                exec:
                a = x
                b = x * 10
            }

            workflow {
                foo(channel.of(1, 2))
                tagBoth(foo.out).toSortedList()
            }
            '''

        folder.resolve('module.nf').text = '''
            nextflow.enable.types = true

            def tagBoth(a: Channel<Integer>, b: Channel<Integer>) -> Channel<String> {
                return a.map { v -> 'a:' + v }.mix(b.map { v -> 'b:' + v })
            }
            '''

        when:
        def result = runScript(folder.resolve('main.nf'))
        then:
        result.val == ['a:1', 'a:2', 'b:10', 'b:20']

        cleanup:
        folder?.deleteDir()
    }

    def 'should dispatch functions overloaded on record and tuple parameters' () {
        when:
        def result = runScript('''
            nextflow.enable.types = true

            workflow {
                [f(record(id: 1)), f(tuple(1, 2))]
            }

            def f(r: Record) -> String {
                return 'record'
            }

            def f(t: Tuple) -> String {
                return 'tuple'
            }
            ''')
        then:
        result == ['record', 'tuple']
    }

}
