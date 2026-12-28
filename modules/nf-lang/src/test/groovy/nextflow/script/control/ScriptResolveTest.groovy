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

package nextflow.script.control

import java.nio.file.Path

import org.codehaus.groovy.syntax.SyntaxException
import spock.lang.Shared
import spock.lang.Specification
import test.TestUtils

import static test.TestUtils.deleteDir
import static test.TestUtils.tempDir
import static test.TestUtils.tempFile

/**
 * @see nextflow.script.control.ScriptResolveVisitor
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class ScriptResolveTest extends Specification {

    @Shared
    ScriptParser scriptParser

    def setupSpec() {
        scriptParser = new ScriptParser()
    }

    List<SyntaxException> check(String contents) {
        return TestUtils.check(scriptParser, contents)
    }

    List<SyntaxException> check(Path projectDir, List<Path> files) {
        final parser = new ScriptParser(projectDir)
        return TestUtils.check(parser, files)
    }

    def 'should report an error for conflicting declarations' () {
        when:
        def errors = check(
            '''\
            def hello() {
            }

            workflow hello {
            }
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 4
        errors[0].getStartColumn() == 1
        errors[0].getOriginalMessage() == '`hello` is already declared'

        when:
        errors = check(
            '''\
            def hello(x) {
                def x = 'world'
            }
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 2
        errors[0].getStartColumn() == 9
        errors[0].getOriginalMessage() == '`x` is already declared'

        when:
        errors = check(
            '''\
            workflow hello {
                take:
                x

                main:
                def x = 'world'
            }
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 6
        errors[0].getStartColumn() == 9
        errors[0].getOriginalMessage() == '`x` is already declared'
    }

    def 'should resolve a DSL function inherited from a supertype that is not first in the extends list'() {
        when: """`file()` reaches a process output through OutputDslV2 -> FileOutputDsl. Resolution
                 used to follow getInterfaces()[0] only, so this resolved purely because that parent
                 happened to sit first -- and a later `extends A, FileOutputDsl` would have broken
                 `file()` in every process output block in every pipeline, silently."""
        def errors = check(
            '''\
            nextflow.enable.types = true

            process CHECK {
                input:
                x: String
                output:
                file('report.md')
                script:
                "true"
            }
            '''
        )

        then: 'it resolves, whatever position the declaring supertype occupies'
        errors.size() == 0
    }

    def 'should report an error for an unrecognized process directive' () {
        when:
        def errors = check(
            '''\
            process hello {
                cpu 8

                input:
                stdout

                output:
                stdin

                script:
                ""
            }
            '''
        )
        then:
        errors.size() == 3
        errors[0].getStartLine() == 2
        errors[0].getStartColumn() == 5
        errors[0].getOriginalMessage() == 'Unrecognized process directive `cpu`'
        errors[1].getStartLine() == 5
        errors[1].getStartColumn() == 5
        errors[1].getOriginalMessage() == 'Unrecognized process input qualifier `stdout`'
        errors[2].getStartLine() == 8
        errors[2].getStartColumn() == 5
        errors[2].getOriginalMessage() == 'Unrecognized process output qualifier `stdin`'
    }

    def 'should allow stdin and stdout to be used without parens' () {
        when:
        def errors = check(
            '''\
            process hello {
                input:
                tuple val(id), stdin

                output:
                tuple val(id), stdout

                script:
                ""
            }
            '''
        )
        then:
        errors.size() == 0
    }

    def 'should report an error for an undefined variable' () {
        when:
        def errors = check(
            '''\
            println(x)
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 1
        errors[0].getStartColumn() == 9
        errors[0].getOriginalMessage() == '`x` is not defined'

        when:
        errors = check(
            '''\
            def hello() {
                x = 'hello'
            }
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 2
        errors[0].getStartColumn() == 5
        errors[0].getOriginalMessage() == '`x` was assigned but not declared'

        when:
        errors = check(
            '''\
            workflow {
                [1, 2, 3].each { i ->
                    x = 'hello'
                }
            }
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 3
        errors[0].getStartColumn() == 9
        errors[0].getOriginalMessage() == 'Variables in a closure should be declared with `def`'

        when:
        errors = check(
            '''\
            workflow hello {
                emit:
                x
            }
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 3
        errors[0].getStartColumn() == 5
        errors[0].getOriginalMessage() == '`x` is not defined'

        when:
        errors = check(
            '''\
            workflow hello {
                emit:
                x = y
            }
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 3
        errors[0].getStartColumn() == 9
        errors[0].getOriginalMessage() == '`y` is not defined'

        when:
        errors = check(
            '''\
            workflow hello {
                emit:
                x + y
            }
            '''
        )
        then:
        errors.size() == 2
        errors[0].getStartLine() == 3
        errors[0].getStartColumn() == 5
        errors[0].getOriginalMessage() == '`x` is not defined'
        errors[1].getStartLine() == 3
        errors[1].getStartColumn() == 9
        errors[1].getOriginalMessage() == '`y` is not defined'
    }

    def 'should warn about a process `when` section' () {
        given:
        def source = '''\
            nextflow.enable.types = true

            process hello {
                when:
                task.ext.when

                exec:
                println 'hello!'
            }
            '''
        when:
        def result = scriptParser.parse('main.nf', source.stripIndent())
        scriptParser.analyze()
        def errors = TestUtils.getErrors(result)
        def warnings = TestUtils.getWarnings(result)
        then:
        errors.size() == 0
        warnings.size() == 1
        warnings[0].contains('The `when` section is deprecated')
    }

    def 'should warn when a publish statement has a type annotation' () {
        given:
        def source = '''\
            nextflow.enable.types = true

            workflow {
                main:
                ch = channel.of(1)

                publish:
                a: Channel<Integer> = ch
            }

            output {
                a: Channel<Integer> {
                    path 'a'
                }
            }
            '''
        when:
        def result = scriptParser.parse('main.nf', source.stripIndent())
        scriptParser.analyze()
        def errors = TestUtils.getErrors(result)
        def warnings = TestUtils.getWarnings(result)
        then:
        errors.size() == 0
        warnings.size() == 1
        warnings[0].contains('Workflow output type should be declared in the output block')
    }

    def 'should not warn when a workflow emits a channel by name' () {
        given:
        def source = '''\
            workflow example {
                main:
                output = channel.value('hi')

                emit:
                output
            }
            '''
        when:
        def result = scriptParser.parse('main.nf', source.stripIndent())
        scriptParser.analyze()
        def errors = TestUtils.getErrors(result)
        def warnings = TestUtils.getWarnings(result)
        then:
        errors.size() == 0
        warnings.size() == 0
    }

    def 'should not warn when a typed output names a variable from the body' () {
        given:
        def source = '''\
            nextflow.enable.types = true

            process foo {
                output:
                message: String

                exec:
                message = 'hi'
            }

            workflow example {
                main:
                result = foo()

                emit:
                result: Value<String>
            }
            '''
        when:
        def result = scriptParser.parse('main.nf', source.stripIndent())
        scriptParser.analyze()
        def errors = TestUtils.getErrors(result)
        def warnings = TestUtils.getWarnings(result)
        then:
        errors.size() == 0
        warnings.size() == 0
    }

    def 'should report an error when a typed output names an undefined variable' () {
        when:
        def errors = check(
            '''\
            nextflow.enable.types = true

            workflow hello {
                emit:
                x: Channel<String>
            }
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 5
        errors[0].getStartColumn() == 5
        errors[0].getOriginalMessage() == '`x` is not defined'
    }

    def 'should report an error when a process or workflow is used as a variable in a typed script' () {
        when:
        def errors = check(
            '''\
            nextflow.enable.types = true

            process hello {
                exec:
                true
            }

            workflow greet {
            }

            workflow {
                channel.empty().mix(hello)
                def x = greet
            }
            '''
        )
        then:
        errors.size() == 2
        errors[0].getStartLine() == 12
        errors[0].getStartColumn() == 25
        errors[0].getOriginalMessage() == 'Process `hello` cannot be used as a variable'
        errors[1].getStartLine() == 13
        errors[1].getStartColumn() == 13
        errors[1].getOriginalMessage() == 'Workflow `greet` cannot be used as a variable'

        when:
        errors = check(
            '''\
            process hello {
                exec:
                true
            }

            workflow {
                channel.empty().mix(hello)
            }
            '''
        )
        then:
        errors.size() == 0
    }

    def 'should report an error for process .out property in a typed script' () {
        when:
        def errors = check(
            '''\
            nextflow.enable.types = true

            process hello {
                output:
                stdout()

                script:
                ''
            }

            workflow {
                hello()
                hello.out
            }
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 13
        errors[0].getStartColumn() == 5
        errors[0].getOriginalMessage() == 'Process `hello` cannot be used as a variable'
    }

    def 'should report an error for an undefined function' () {
        when:
        def errors = check(
            '''\
            hello('world')
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 1
        errors[0].getStartColumn() == 1
        errors[0].getOriginalMessage() == '`hello` is not defined'
    }

    def 'should report an error for an undefined type' () {
        when:
        def errors = check(
            '''\
            'hello' as FooBar
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 1
        errors[0].getStartColumn() == 1
        errors[0].getOriginalMessage() == '`FooBar` is not defined'

        when:
        errors = check(
            '''\
            [] as List<FooBar>
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 1
        errors[0].getStartColumn() == 1
        errors[0].getOriginalMessage() == '`FooBar` is not defined'

        when:
        errors = check(
            '''\
            [:] as Map<Foo,Bar>
            '''
        )
        then:
        errors.size() == 2
        errors[0].getStartLine() == 1
        errors[0].getStartColumn() == 1
        errors[0].getOriginalMessage() == '`Foo` is not defined'
        errors[1].getStartLine() == 1
        errors[1].getStartColumn() == 1
        errors[1].getOriginalMessage() == '`Bar` is not defined'

        when:
        errors = check(
            '''\
            x = new FooBar()
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 1
        errors[0].getStartColumn() == 5
        errors[0].getOriginalMessage() == '`FooBar` is not defined'
    }

    def 'should report an error for an invalid process invocation' () {
        when:
        def errors = check(
            '''\
            process hello {
                script:
                """
                echo hello
                """
            }

            def greet() {
                hello()
            }
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 9
        errors[0].getStartColumn() == 5
        errors[0].getOriginalMessage() == 'Processes can only be called from a workflow'

        when:
        errors = check(
            '''\
            process hello {
                script:
                """
                echo hello
                """
            }

            workflow {
                [1, 2, 3].each { i ->
                    hello()
                }
            }
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 10
        errors[0].getStartColumn() == 9
        errors[0].getOriginalMessage() == 'Processes cannot be called from within a closure'
    }

    def 'should allow a typed process call in a map closure' () {
        when:
        def errors = check(
            '''\
            nextflow.enable.types = true

            process hello {
                input:
                x: Integer

                output:
                x

                exec:
                true
            }

            workflow {
                channel.of(1, 2, 3)
                    .map { v -> v > 1 ? hello(v) : v }
                    .map { v -> v + 1 }
            }
            '''
        )
        then:
        errors.size() == 0
    }

    def 'should report an error for an unsupported process call in a closure' () {
        when:
        def errors = check(
            """\
            nextflow.enable.types = true

            process hello {
                input:
                x: Integer

                output:
                x

                exec:
                true
            }

            workflow {
                $SOURCE
            }
            """
        )
        then:
        errors.size() == 1
        errors[0].getOriginalMessage() == 'Processes cannot be called from within a closure'

        where:
        SOURCE << [
            // only `map` is supported
            'channel.of(1).filter { v -> hello(v) }',
            // nested closure
            'channel.of([1]).map { v -> v.collect { x -> hello(x) } }',
            // operator in a nested closure
            '[1].each { v -> channel.of(v).map { x -> hello(x) } }',
        ]
    }

    def 'should check process calls in an `iterate` call' () {
        when:
        def errors = check(
            """\
            nextflow.enable.types = true

            process update {
                input:
                x: Integer

                output:
                x + 1

                exec:
                true
            }

            process check {
                input:
                x: Integer

                output:
                x > 3

                exec:
                true
            }

            workflow {
                $SOURCE
            }
            """
        )
        then:
        errors*.getOriginalMessage() == (ERROR ? [ERROR] : [])

        where:
        SOURCE                                                                                                  | ERROR
        'channel.of(1).map { v -> iterate(v, until: { x -> check(x) }) { x -> update(x) } }'                    | null
        'channel.of(1).map { v -> iterate(v, maxIterations: 3) { x -> update(x) } }'                            | null
        'channel.of(1).map { v -> iterate(v) { x -> update(x) } }'                                              | null
        // before, after, and in a nested loop
        'channel.of(1).map { v -> check(iterate(update(v), maxIterations: 3) { x -> x + 1 }) }'                 | null
        'channel.of(1).map { v -> iterate(v, maxIterations: 3) { x -> iterate(x, maxIterations: 3) { y -> update(y) } } }' | null
        // one call site per process across the operator
        'channel.of(1).map { v -> iterate(v, until: { x -> update(x) }) { x -> update(x) } }'                   | 'Process `update` cannot be called more than once in the same operator -- include it with a different alias'
        'channel.of(1).map { v -> iterate(update(v), maxIterations: 3) { x -> update(x) } }'                    | 'Process `update` cannot be called more than once in the same operator -- include it with a different alias'
        // other closures in a loop
        'channel.of(1).map { v -> iterate(v) { x -> [x].collect { y -> update(y) }.first() } }'                 | 'Processes cannot be called from within a closure'
        'channel.of(1).map { v -> [v].collect { x -> iterate(x) { y -> update(y) } } }'                         | 'Processes can only be called with `iterate` in the closure of a `map` operator in a typed workflow'
        // outside of a `map` closure
        'iterate(1) { x -> update(x) }'                                                                         | 'Processes can only be called with `iterate` in the closure of a `map` operator in a typed workflow'
        'channel.of(1).filter { v -> iterate(v) { x -> update(x) } }'                                           | 'Processes can only be called with `iterate` in the closure of a `map` operator in a typed workflow'
    }

    def 'should report an error for a process that is called twice in the same closure' () {
        when:
        def errors = check(
            '''\
            nextflow.enable.types = true

            process hello {
                input:
                x: Integer

                output:
                x

                exec:
                true
            }

            workflow {
                channel.of(1).map { v -> v > 1 ? hello(v) : hello(v + 1) }
            }
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 15
        errors[0].getOriginalMessage() == 'Process `hello` cannot be called more than once in the same operator -- include it with a different alias'
    }

    def 'should report an error for a process call in a closure in a legacy workflow' () {
        when:
        def errors = check(
            '''\
            process hello {
                input:
                val x

                exec:
                true
            }

            workflow {
                channel.of(1).map { v -> hello(v) }
            }
            '''
        )
        then:
        errors.size() == 1
        errors[0].getOriginalMessage() == 'Processes cannot be called from within a closure'
    }

    def 'should report an error for a return statement in a workflow body' () {
        when:
        def errors = check(
            '''\
            workflow {
                main:
                if( params.help )
                    return

                publish:
                nums = channel.of(1, 2, 3)
            }
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 4
        errors[0].getStartColumn() == 9
        errors[0].getOriginalMessage() == 'Return statement cannot be used in a workflow body -- use `exit()` instead'
    }

    def 'should not report an error for a return statement in a closure' () {
        when:
        def errors = check(
            '''\
            workflow {
                main:
                nums = channel.of(1, 2, 3).map { v ->
                    if( v == 2 )
                        return 0
                    return v
                }

                publish:
                out = nums
            }
            '''
        )
        then:
        errors.size() == 0
    }

    def 'should report an error for an invalid workflow invocation' () {
        when:
        def errors = check(
            '''\
            workflow hello {
            }

            def greet() {
                hello()
            }
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 5
        errors[0].getStartColumn() == 5
        errors[0].getOriginalMessage() == 'Workflows can only be called from a workflow'

        when:
        errors = check(
            '''\
            workflow hello {
            }

            workflow {
                [1, 2, 3].each { i ->
                    hello()
                }
            }
            '''
        )
        then:
        errors.size() == 1
        errors[0].getStartLine() == 6
        errors[0].getStartColumn() == 9
        errors[0].getOriginalMessage() == 'Workflows cannot be called from within a closure'
    }

    def 'should recognize fully-qualified class name' () {
        when:
        def errors = check(
            '''\
            new groovy.json.JsonSlurper()
            '''
        )
        then:
        errors.size() == 0

        when:
        errors = check(
            '''\
            new groovy.json.JsonGenerator.Options()
            '''
        )
        then:
        errors.size() == 0
    }

    def 'should not resolve a callable as a variable outside a workflow' () {
        given:
        def root = tempDir()
        def module = 'def basename(x) { \'hi\' }\n'

        // an included function cannot be referenced as a variable
        when:
        def a = tempFile(root, 'a/main.nf',
            '''\
            include { basename } from './utils'

            process FOO {
                shell:
                "echo ${basename}"
            }

            workflow { FOO() }
            ''')
        tempFile(root, 'a/utils.nf', module)
        errors = check(root.resolve('a'), [a, root.resolve('a/utils.nf')])
        then:
        errors.size() == 1
        errors[0].getStartLine() == 5
        errors[0].getOriginalMessage() == '`basename` is not defined'

        // an implicit declaration in a process shadows an included name
        when:
        def b = tempFile(root, 'b/main.nf',
            '''\
            include { basename } from './utils'

            process FOO {
                shell:
                basename = basename(task)
                "echo ${basename}"
            }

            workflow { FOO() }
            ''')
        tempFile(root, 'b/utils.nf', module)
        def errors = check(root.resolve('b'), [b, root.resolve('b/utils.nf')])
        then:
        errors.size() == 0

        // an explicit declaration shadows an included function
        when:
        def c = tempFile(root, 'c/main.nf',
            '''\
            include { basename } from './utils'

            process FOO {
                shell:
                def basename = basename(task)
                "echo ${basename}"
            }

            workflow { FOO() }
            ''')
        tempFile(root, 'c/utils.nf', module)
        errors = check(root.resolve('c'), [c, root.resolve('c/utils.nf')])
        then:
        errors.size() == 0

        cleanup:
        deleteDir(root)
    }

    def 'should resolve a callable as a variable in a workflow' () {
        given:
        def root = tempDir()
        def main = tempFile(root, 'main.nf',
            '''\
            include { BAR } from './modules/bar'

            workflow {
                BAR()
                BAR.out.view()
            }
            ''')
        def module = tempFile(root, 'modules/bar/main.nf',
            '''\
            process BAR {
                output:
                stdout

                script:
                "echo bar"
            }
            ''')

        when:
        def errors = check(root, [main, module])
        then:
        errors.size() == 0

        cleanup:
        deleteDir(root)
    }

    def 'should resolve every typed process output directive after the file/files extraction'() {
        when:
        // `file`/`files` now come from the shared FileOutputDsl rather than being declared on
        // ProcessDsl.OutputDslV2. This pins that the process-only three (`env`/`eval`/`stdout`)
        // survived the extraction; WHICH `file` resolves is pinned separately in AgentToGroovyTest,
        // because a global `ScriptDsl.file` matches by name and would mask a broken scope here
        def errors = check(
            '''\
            nextflow.enable.types = true

            process FOO {
                input:
                x: String

                output:
                report: Path = file('report.md')
                notes: Set<Path> = files(hidden: true, '*.txt')
                home: String = env('HOME')
                lines: String = eval('wc -l report.md')
                log: String = stdout()

                script:
                "true"
            }
            ''')

        then:
        errors.size() == 0
    }

    def 'should resolve piped operators in the entry workflow with a params block' () {
        when:
        def errors = check(
            '''\
            params {
                greeting: String = 'hello'
            }

            workflow {
                channel.of(1, 2) | view
            }
            '''
        )
        then:
        errors.size() == 0
    }

}
