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

import nextflow.Global
import nextflow.Nextflow
import nextflow.Session
import nextflow.dag.DAG
import nextflow.exception.ScriptRuntimeException
import spock.lang.Timeout
import test.Dsl2Spec

import static test.ScriptHelper.runScript
/**
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
@Timeout(30)
class IterateFunctionTest extends Dsl2Spec {

    static final String PROCESSES = '''
        nextflow.enable.types = true

        process ADD {
            input:
            x: Integer
            y: Integer

            output:
            x + y

            exec:
            true
        }

        process CHECK {
            input:
            x: Integer

            output:
            x >= 10

            exec:
            true
        }

        process FAIL_AT_3 {
            input:
            x: Integer

            output:
            x + 2

            exec:
            if( x == 3 )
                throw new nextflow.exception.ProcessFailedException('three')
        }
        '''

    private static List values(channel) {
        final result = []
        def value
        while( (value = channel.val) != nextflow.Channel.STOP )
            result << value
        return result.toSorted()
    }

    private static Object run(Map directives = [:], String body) {
        return runScript(PROCESSES + "workflow { $body }", config: [process: directives])
    }

    def 'should repeat a step until a condition is met' () {
        expect:
        Nextflow.iterate(1, until: { v -> v >= 10 }) { v -> v * 2 } == 16
        Nextflow.iterate(42, until: { v -> v >= 10 }) { v -> v * 2 } == 42
        Nextflow.iterate(1, maxIterations: 3) { v -> v * 2 } == 8
        Nextflow.iterate(1, maxIterations: 0) { v -> v * 2 } == 1
        Nextflow.iterate(1, until: { v -> v >= 10 }, maxIterations: 3) { v -> v * 2 } == 8
    }

    def 'should iterate on each value independently' () {
        expect:
        values(run(SOURCE)) == RESULT

        where:
        SOURCE                                                                                                      | RESULT
        // the number of iterations depends on the value, and can be zero
        'channel.of(1, 8, 9, 42).map { n -> iterate(n, until: { v -> v >= 10 }) { v -> ADD(v, 4) } }'               | [12, 13, 13, 42]
        // both closures call processes
        'channel.of(1, 8, 42).map { n -> iterate(n, until: { v -> CHECK(v) }) { v -> ADD(v, 4) } }'                 | [12, 13, 42]
        // only the condition calls a process
        'channel.of(1, 8).map { n -> iterate(n, until: { v -> CHECK(v) }) { v -> v + 1 } }'                         | [10, 10]
        // no process calls
        'channel.of(1, 8).map { n -> iterate(n, until: { v -> v >= 10 }) { v -> v + 1 } }'                          | [10, 10]
        // fixed number of iterations
        'channel.of(1, 8).map { n -> iterate(n, maxIterations: 3) { v -> ADD(v, 1) } }'                             | [4, 11]
        // the last state is returned when the limit is reached
        'channel.of(1, 8).map { n -> iterate(n, until: { v -> v >= 10 }, maxIterations: 3) { v -> ADD(v, 1) } }'    | [4, 10]
        // the step can use variables from the enclosing closure
        'channel.of(1, 2).map { n -> iterate(0, maxIterations: 3) { v -> ADD(v, n) } }'                             | [3, 6]
        // process calls before and after the loop
        'channel.of(1, 8).map { n -> CHECK(iterate(ADD(n, 1), maxIterations: 2) { v -> v + 1 }) }'                  | [false, true]
        // nested loops
        'channel.of(1, 2).map { n -> iterate(n, maxIterations: 2) { v -> iterate(v, maxIterations: 3) { w -> ADD(w, 1) } } }' | [7, 8]
        // conditional loop
        'channel.of(1, 8).map { n -> n > 5 ? iterate(n, maxIterations: 2) { v -> ADD(v, 1) } : n }'                 | [1, 10]
    }

    def 'should iterate on a dataflow value' () {
        expect:
        run('channel.value(1).map { n -> iterate(n, until: { v -> v >= 10 }) { v -> ADD(v, 4) } }').val == 13
    }

    def 'should destructure tuples in both closures' () {
        when:
        def result = run('channel.value(tuple(1, 5)).map { t -> iterate(t, until: { a, b -> a >= b }) { a, b -> tuple(ADD(a, 1), b) } }')
        then:
        result.val == [5, 5]
    }

    def 'should drop a value when a task failure is ignored' () {
        when: '1 and 3 fail in the loop, 2 and 4 do not'
        def result = run('''
            channel.of(1, 2, 3, 4).map { n ->
                iterate(n, until: { v -> v >= 10 }) { v ->
                    try {
                        FAIL_AT_3(v)
                    }
                    catch( Throwable e ) {
                        v
                    }
                }
            }
            ''', errorStrategy: 'ignore')
        then:
        values(result) == [10, 10]
    }

    def 'should stop a loop without process calls when the run is stopped' () {
        given: 'one value fails while the other loops forever'
        def before = loopThreads()
        when:
        run('''
            channel.of(1, 3).map { n -> iterate(n) { v -> v == 3 ? FAIL_AT_3(v) : v } }
            ''')
        then:
        def e = thrown(Exception)
        e.message.contains('three') || e.cause?.message?.contains('three')
        and: 'no loop is left running'
        new spock.util.concurrent.PollingConditions(timeout: 10).eventually {
            assert loopThreads() <= before
        }
    }

    private static int loopThreads() {
        Thread.getAllStackTraces().values().count { trace -> trace.any { it.className == IterateFunction.name && it.methodName == 'apply' } }
    }

    def 'should reject invalid options' () {
        when:
        Nextflow.iterate(OPTS, 1) { v -> v }
        then:
        def e = thrown(ScriptRuntimeException)
        e.message.contains(ERROR)

        where:
        OPTS                    | ERROR
        [limit: 3]              | 'does not support the option `limit`'
        [until: 3]              | 'expected a closure for the `until` option'
        [maxIterations: 'a']    | 'expected an integer for the `maxIterations` option'
    }

    def 'should add each process to the DAG once' () {
        when:
        def result = run('channel.of(1).map { n -> iterate(n, until: { v -> CHECK(v) }) { v -> ADD(v, 4) } }')
        def dag = (Global.session as Session).dag
        def processes = dag.vertices.findAll { v -> v.type == DAG.Type.PROCESS }
        then:
        values(result) == [13]
        processes*.label.toSorted() == ['ADD', 'CHECK']
        dag.edges.findAll { e -> e.from in processes }*.to*.label.unique() == ['map']
    }

}
