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

package nextflow.dataflow.ops

import java.util.concurrent.CountDownLatch
import java.util.concurrent.atomic.AtomicInteger

import nextflow.Global
import nextflow.Session
import nextflow.dag.DAG
import nextflow.exception.DuplicateProcessInvocation
import spock.lang.Timeout
import test.Dsl2Spec

import static test.ScriptHelper.runScript
/**
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
@Timeout(30)
class ProcessMapOpTest extends Dsl2Spec {

    /** Shared with the test scripts */
    static CountDownLatch latch
    static AtomicInteger calls = new AtomicInteger()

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

        process STATS {
            input:
            record(id: String, value: Integer)

            output:
            id: String = id
            twice: Integer = value * 2

            exec:
            true
        }

        process FAIL_ODD {
            input:
            x: Integer

            output:
            x

            exec:
            nextflow.dataflow.ops.ProcessMapOpTest.calls.incrementAndGet()
            if( x % 2 == 1 && task.attempt < 2 )
                throw new nextflow.exception.ProcessFailedException("odd: $x")
        }

        process MEET {
            input:
            x: Integer

            output:
            x

            exec:
            nextflow.dataflow.ops.ProcessMapOpTest.latch.countDown()
            if( !nextflow.dataflow.ops.ProcessMapOpTest.latch.await(10, java.util.concurrent.TimeUnit.SECONDS) )
                throw new IllegalStateException('closures are not concurrent')
        }
        '''

    private static List values(channel) {
        final result = []
        def value
        while( (value = channel.val) != nextflow.Channel.STOP )
            result << value
        return result.toSorted()
    }

    private static Object run(Map directives = [:], String workflow) {
        calls.set(0)
        return runScript(PROCESSES + workflow, config: [process: directives])
    }

    def 'should call processes for some values' () {
        when:
        def result = run('''
            workflow {
                channel.of(1, 2, 3).map { v ->
                    def a = v > 1 ? ADD(v, 10) : v
                    v == 3 ? ADD(a, 100) : a
                }
            }
            ''')
        then:
        values(result) == [1, 12, 113]
    }

    def 'should return multiple outputs as a record' () {
        when:
        def result = run('''
            workflow {
                channel.of(record(id: 'a', value: 1), record(id: 'b', value: 2)).map { r ->
                    def stats = STATS(r)
                    "${r.id}-${stats.id}-${stats.twice}".toString()
                }
            }
            ''')
        then:
        values(result) == ['a-a-2', 'b-b-4']
    }

    def 'should call a process for a dataflow value' () {
        when:
        def result = run('''
            workflow {
                channel.value(1).map { v -> ADD(v, 1) }
            }
            ''')
        then:
        result.val == 2
    }

    def 'should call processes in chained operators' () {
        when:
        def result = run('''
            workflow {
                channel.of(1, 2)
                    .map { v -> ADD(v, 1) }
                    .combine( channel.value(5) )
                    .map { v, w -> STATS(record(id: 'x', value: v * w)).twice }
            }
            ''')
        then:
        values(result) == [20, 30]
    }

    def 'should complete with an empty source' () {
        when:
        def result = run('''
            workflow {
                channel.empty().map { v -> ADD(v, 1) }
            }
            ''')
        then:
        values(result) == []
    }

    def 'should execute closures concurrently' () {
        given:
        latch = new CountDownLatch(50)
        when:
        def result = run('''
            workflow {
                channel.of(1..50).map { v -> MEET(v) }
            }
            ''')
        then:
        values(result) == (1..50).toList()
    }

    def 'should drop a value when the task failure is ignored' () {
        when:
        def result = run('''
            workflow {
                channel.of(1, 2, 3, 4).map { v ->
                    try {
                        FAIL_ODD(v)
                    }
                    catch( Throwable e ) {
                        -1
                    }
                }
            }
            ''', errorStrategy: 'ignore')
        then:
        values(result) == [2, 4]
    }

    def 'should wait for a task to be retried' () {
        when:
        def result = run('''
            workflow {
                channel.of(1, 2, 3).map { v -> FAIL_ODD(v) }
            }
            ''', errorStrategy: 'retry', maxRetries: 2)
        then:
        values(result) == [1, 2, 3]
        calls.get() == 5
    }

    def 'should abort the run when a task fails' () {
        when:
        run('''
            workflow {
                channel.of(1).map { v -> FAIL_ODD(v) }
            }
            ''')
        then:
        def e = thrown(Exception)
        e.message.contains('odd: 1')  || e.cause?.message?.contains('odd: 1')
    }

    def 'should abort the run when the closure fails' () {
        when:
        run('''
            workflow {
                channel.of(1).map { v ->
                    ADD(v, 1)
                    throw new IllegalStateException('oops')
                }
            }
            ''')
        then:
        def e = thrown(IllegalStateException)
        e.message == 'oops'
    }

    def 'should not call a process twice in the same workflow' () {
        when:
        run('''
            workflow {
                ADD(1, 1)
                channel.of(1).map { v -> ADD(v, 1) }
            }
            ''')
        then:
        thrown(DuplicateProcessInvocation)
    }

    def 'should use the workflow scope in the process name and add the process to the DAG' () {
        when:
        def result = run('''
            workflow FLOW {
                take:
                ch: Channel<Integer>

                main:
                ch2 = ch.map { v -> v > 100 ? ADD(v, 1) : v }

                emit:
                ch2
            }

            workflow {
                FLOW( channel.of(1) )
            }
            ''')
        def dag = (Global.session as Session).dag
        def process = dag.vertices.find { v -> v.type == DAG.Type.PROCESS }
        then:
        values(result) == [1]
        process.label == 'FLOW:ADD'
        process.process.name == 'FLOW:ADD'
        dag.edges.any { e -> e.to.is(process) }
        dag.edges.find { e -> e.from.is(process) }.to.label == 'map'
    }

}
