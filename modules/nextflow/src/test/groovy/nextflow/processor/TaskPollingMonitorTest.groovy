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

package nextflow.processor


import java.nio.file.Path
import java.util.concurrent.CopyOnWriteArrayList
import java.util.concurrent.CountDownLatch
import java.util.concurrent.ExecutorService
import java.util.concurrent.LinkedBlockingQueue
import java.util.concurrent.TimeUnit
import java.util.concurrent.atomic.AtomicBoolean
import java.util.concurrent.locks.ReentrantLock

import nextflow.Session
import nextflow.exception.ProcessFailedException
import nextflow.exception.ProcessUnrecoverableException
import nextflow.executor.AbstractGridExecutor
import nextflow.executor.ExecutorConfig
import nextflow.executor.GridTaskHandler
import nextflow.script.BaseScript
import nextflow.script.ProcessConfig
import nextflow.util.Duration
import nextflow.util.MemoryUnit
import nextflow.util.RateUnit
import nextflow.util.ThrottlingExecutor
import spock.lang.Specification
import spock.lang.Unroll
/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class TaskPollingMonitorTest extends Specification {

    def testCreate() {

        setup:
        def name = 'hello'
        def session = Mock(Session)
        def config = new ExecutorConfig(pollInterval: '1h', queueSize: 11, dumpInterval: '3h')

        def defSize = 99
        def defPollDuration = Duration.of('44s')
        when:
        def monitor = TaskPollingMonitor.create(session, config, name, defSize, defPollDuration)
        then:
        monitor.name == 'hello'
        monitor.pollIntervalMillis == Duration.of('1h').toMillis()
        monitor.capacity == 11
        monitor.dumpInterval ==  Duration.of('3h')

    }

    def 'should create a rate limiter for the given rate format'() {

        given:
        def session = Mock(Session)
        def config = new ExecutorConfig(submitRateLimit: RATE)
        def monitor = new TaskPollingMonitor(name:'local', session: session, config: config, pollInterval: '1s', capacity: 100)

        when:
        def limit = monitor.createSubmitRateLimit()
        then:
        limit ? Math.round(limit.getRate()) : null == EXPECTED

        where:
        RATE            | EXPECTED
        '1'             | 1                         // 1 per second
        '5'             | 5                         // 5 per second
        '100 min'       | 100 / 60                  // 100 per minute
        '100 / 1 s'     | 100                       // 100 per second
        '100 / 2 s'     | 50                        // 100 per 2 seconds
        '200 / sec'     | 200                       // 200 per second
        '600 / 5'       | 600i / 5l as double       // 600 per 5 seconds
        '600 / 5min'    | 600 / (5 * 60)            // 600 per 5 minutes

    }


    def 'check equals and hash code' () {
        expect:
        new RateUnit(2.1) == new RateUnit(2.1)
        new RateUnit(2.1).hashCode() == new RateUnit(2.1).hashCode()
        new RateUnit(2.1) != new RateUnit(3.3)
        new RateUnit(2.1).hashCode() != new RateUnit(3.3).hashCode()
    }

    def 'should stringify' () {
        expect:
        new RateUnit(0.1).toString() == '0.10/sec'
        new RateUnit(2.1).toString() == '2.10/sec'
        new RateUnit(123.4).toString() == '123.40/sec'
    }

    def 'should cancel running jobs' () {
        given:
        def session = Mock(Session) { canSubmitTasks() >> true }
        def monitor = new TaskPollingMonitor(name:'foo', session: session, pollInterval: Duration.of('1min'))
        def spy = Spy(monitor)
        and:
        def handler = Mock(TaskHandler) { getTask() >> Mock(TaskRun) }
        and:
        spy.submit(handler)

        when:
        spy.cleanup()
        then:
        1 * session.disableJobsCancellation >> false
        and:
        1 * handler.kill()
        1 * session.notifyTaskComplete(handler)
    }

    def 'should not cancel running jobs' () {
        given:
        def session = Mock(Session) { canSubmitTasks() >> true }
        def monitor = new TaskPollingMonitor(name:'foo', session: session, pollInterval: Duration.of('1min'))
        def spy = Spy(monitor)
        and:
        def handler = Mock(TaskHandler) { getTask() >> Mock(TaskRun) }
        and:
        spy.submit(handler)

        when:
        spy.cleanup()
        then:
        1 * session.disableJobsCancellation >> true
        and:
        0 * handler.killTask() >> null
        0 * session.notifyTaskComplete(handler) >> null
    }

    def 'should submit a job array' () {
        given:
        def session = Mock(Session) { canSubmitTasks() >> true }
        def monitor = Spy(new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min')))
        and:
        def handler = Mock(TaskHandler) {
            getTask() >> Mock(TaskRun)
        }
        def arrayHandler = Mock(TaskHandler) {
            getTask() >> Mock(TaskArrayRun) {
                children >> (1..3).collect( i -> handler )
            }
        }

        when:
        monitor.submit(arrayHandler)
        then:
        1 * arrayHandler.prepareLauncher()
        1 * arrayHandler.submit()
        0 * handler.prepareLauncher()
        0 * handler.submit()
        3 * session.notifyTaskSubmit(handler)
    }

    @Unroll
    def 'should throw error if job array size exceeds queue size [capacity: #CAPACITY, array: #ARRAY_SIZE]' () {
        given:
        def session = Mock(Session)
        def monitor = Spy(new TaskPollingMonitor(name: 'foo', session: session, capacity: CAPACITY, pollInterval: Duration.of('1min')))
        and:
        def processor = Mock(TaskProcessor)
        def arrayHandler = Mock(TaskHandler) {
            getTask() >> Mock(TaskArrayRun) {
                getName() >> TASK_NAME
                getArraySize() >> ARRAY_SIZE
                getProcessor() >> processor
            }
        }

        when:
        monitor.canSubmit(arrayHandler)
        then:
        def e = thrown(IllegalArgumentException)
        e.message.contains("Process '$TASK_NAME' declares array size ($ARRAY_SIZE) which exceeds the executor queue size ($CAPACITY)")

        where:
        CAPACITY | ARRAY_SIZE | TASK_NAME
        10       | 15         | 'test_array'
        5        | 10         | 'large_array'
        1        | 2          | 'small_array'
    }

    @Unroll
    def 'should validate array size accounting in queue capacity [capacity: #CAPACITY, running: #RUNNING_COUNT, array: #ARRAY_SIZE]' () {
        given:
        def session = Mock(Session)
        def monitor = Spy(new TaskPollingMonitor(name: 'foo', session: session, capacity: CAPACITY, pollInterval: Duration.of('1min')))
        and:
        def processor = Mock(TaskProcessor)
        def regularHandler = Mock(TaskHandler) {
            getTask() >> Mock(TaskRun) {
                getProcessor() >> processor
            }
            canForkProcess() >> CAN_FORK
            isReady() >> IS_READY
        }
        def arrayHandler = Mock(TaskHandler) {
            getTask() >> Mock(TaskArrayRun) {
                getArraySize() >> ARRAY_SIZE
                getProcessor() >> processor
            }
            canForkProcess() >> CAN_FORK
            isReady() >> IS_READY
        }

        and:
        RUNNING_COUNT.times { monitor.runningQueue.add(regularHandler) }

        expect:
        monitor.runningQueue.size() == RUNNING_COUNT
        monitor.canSubmit(regularHandler) == REGULAR_EXPECTED
        monitor.canSubmit(arrayHandler) == ARRAY_EXPECTED

        where:
        CAPACITY | RUNNING_COUNT | ARRAY_SIZE | CAN_FORK | IS_READY | REGULAR_EXPECTED | ARRAY_EXPECTED
        10       | 6             | 5          | true     | true     | true             | false     // Array too big (6+5>10)
        10       | 5             | 5          | true     | true     | true             | true      // Array fits exactly (5+5=10)
        10       | 9             | 1          | true     | true     | true             | true      // Both fit (9+1=10)
        10       | 10            | 1          | true     | true     | false            | false     // Queue full (10+1>10)
        5        | 4             | 1          | true     | true     | true             | true      // Both fit (4+1=5)
        5        | 4             | 2          | true     | true     | true             | false     // Array too big (4+2>5)
        0        | 5             | 10         | true     | true     | true             | true      // Unlimited capacity
        10       | 5             | 3          | false    | true     | false            | false     // Cannot fork
        10       | 5             | 3          | true     | false    | false            | false     // Not ready
    }

    def 'should not limit resources by default'() {
        given:
        def session = Mock(Session)
        def config = new ExecutorConfig(cpus: 1, memory: '1GB')

        expect:
        TaskPollingMonitor.create(session, config, 'k8s', 100, Duration.of('5 sec')).resourceTracker == null
    }

    def 'should limit submission by cpus and memory'() {
        given:
        def session = Mock(Session) { canSubmitTasks() >> true }
        def tracker = new ResourceTracker(8, MemoryUnit.of('16GB').toBytes())
        def monitor = new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'), resourceTracker: tracker)
        def handler = Mock(TaskHandler) {
            getTask() >> new TaskRun(config: new TaskConfig(cpus: 4, memory: MemoryUnit.of('8GB')))
            canForkProcess() >> true
            isReady() >> true
        }

        when:
        monitor.submit(handler)
        monitor.submit(handler)
        then:
        2 * handler.submit()
        tracker.availableCpus() == 0
        tracker.availableMemory() == 0
        !monitor.canSubmit(handler)

        when:
        monitor.remove(handler)
        then:
        tracker.availableCpus() == 4
        tracker.availableMemory() == MemoryUnit.of('8GB').toBytes()
        monitor.canSubmit(handler)
    }

    def 'should fail when a task exceeds the executor resources'() {
        given:
        def monitor = new TaskPollingMonitor(name: 'foo', session: Mock(Session), pollInterval: Duration.of('1min'), resourceTracker: new ResourceTracker(8, 0))
        def handler = Mock(TaskHandler) {
            getTask() >> new TaskRun(config: new TaskConfig(cpus: 10))
        }

        when:
        monitor.canSubmit(handler)
        then:
        def e = thrown(ProcessUnrecoverableException)
        e.message == 'Task requirement exceeds available CPUs -- req: 10; avail: 8'
    }

    def 'should release job array resources as each child completes'() {
        given:
        def tracker = new ResourceTracker(8, MemoryUnit.of('16GB').toBytes())
        def monitor = new TaskPollingMonitor(name: 'foo', session: Mock(Session) { canSubmitTasks() >> true }, pollInterval: Duration.of('1min'), resourceTracker: tracker)
        def children = (1..3).collect {
            Mock(TaskHandler) {
                getTask() >> new TaskRun(config: new TaskConfig(cpus: 2, memory: MemoryUnit.of('2GB')))
            }
        }
        def array = Mock(TaskHandler) {
            getTask() >> Mock(TaskArrayRun) { getChildren() >> children }
        }

        when:
        monitor.submit(array)
        then:
        tracker.availableCpus() == 2
        tracker.availableMemory() == MemoryUnit.of('10GB').toBytes()

        when:
        monitor.remove(children[0])
        then:
        tracker.availableCpus() == 4
        tracker.availableMemory() == MemoryUnit.of('12GB').toBytes()

        when:
        monitor.remove(children[1])
        monitor.remove(children[2])
        monitor.remove(children[2])
        then:
        tracker.availableCpus() == 8
        tracker.availableMemory() == MemoryUnit.of('16GB').toBytes()
    }

    @Unroll
    def 'should finalize task when submission fails [errorStrategy: #STRATEGY]' () {
        given:
        def session = Mock(Session) {
            canSubmitTasks() >> true
            getExecService() >> Mock(ExecutorService)
        }
        def processor = new TaskProcessorTest.DummyProcessor('foo', session, Mock(BaseScript), new ProcessConfig([:]))
        processor.createStateObj()
        processor.state.update { StateObj it -> it.incSubmitted() }
        and:
        def task = new TaskRun(processor: processor, context: new TaskContext(processor), config: new TaskConfig(errorStrategy: STRATEGY, maxErrors: -1))
        def handler = Mock(TaskHandler, constructorArgs: [task]) {
            getTask() >> task
            canForkProcess() >> true
            isReady() >> true
            submit() >> { throw new ProcessFailedException("Error submitting process 'foo' for execution") }
        }
        and:
        def monitor = new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'))
        monitor.@pendingQueue << handler

        when:
        monitor.submitPendingTasks()
        processor.state.await()
        then:
        1 * session.notifyTaskComplete({ it == handler && it.task.failed })
        and:
        task.errorAction == ErrorStrategy.valueOf(STRATEGY.toUpperCase())
        processor.state.val.completed == COMPLETED

        where:
        STRATEGY    | COMPLETED
        'ignore'    | 1
        'retry'     | 0
    }

    def 'should finalize each child task when task array submission fails' () {
        given:
        def session = Mock(Session) {
            canSubmitTasks() >> true
            getExecService() >> Mock(ExecutorService)
        }
        def processor = new TaskProcessorTest.DummyProcessor('foo', session, Mock(BaseScript), new ProcessConfig([:]))
        processor.createStateObj()
        processor.state.update { StateObj it -> 3.times { n -> it.incSubmitted() } }
        and:
        def children = (1..3).collect {
            def task = new TaskRun(processor: processor, context: new TaskContext(processor), config: new TaskConfig(errorStrategy: 'ignore', maxErrors: -1))
            Mock(TaskHandler, constructorArgs: [task]) { getTask() >> task }
        }
        def array = new TaskArrayRun(processor: processor, context: new TaskContext(processor), config: new TaskConfig(errorStrategy: 'ignore', maxErrors: -1), children: children)
        def handler = Mock(TaskHandler, constructorArgs: [array]) {
            getTask() >> array
            canForkProcess() >> true
            isReady() >> true
            submit() >> { throw new ProcessFailedException("Error submitting process 'foo' for execution") }
        }
        and:
        def monitor = new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'))
        monitor.@pendingQueue << handler

        when:
        monitor.submitPendingTasks()
        processor.state.await()
        then:
        1 * session.notifyTaskComplete({ it == children[0] && it.task.failed })
        1 * session.notifyTaskComplete({ it == children[1] && it.task.failed })
        1 * session.notifyTaskComplete({ it == children[2] && it.task.failed })
        and:
        children.every { it.task.errorAction == ErrorStrategy.IGNORE }
        processor.state.val.completed == 3
    }

    def 'should report a failed submission before faulting the session' () {
        given:
        // a static one-shot: only the first failure since a reset is returned as a TaskFault
        TaskProcessor.reset()
        def session = Mock(Session) {
            canSubmitTasks() >> true
            getExecService() >> Mock(ExecutorService)
        }
        def processor = new TaskProcessorTest.DummyProcessor('foo', session, Mock(BaseScript), new ProcessConfig([:]))
        processor.createStateObj()
        processor.state.update { StateObj it -> it.incSubmitted() }
        and:
        def task = new TaskRun(processor: processor, context: new TaskContext(processor), config: new TaskConfig(errorStrategy: 'terminate'))
        def handler = Mock(TaskHandler, constructorArgs: [task]) {
            getTask() >> task
            canForkProcess() >> true
            isReady() >> true
            submit() >> { throw new ProcessFailedException("Failed to submit process to grid scheduler for execution") }
        }
        and:
        def monitor = new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'))
        monitor.@pendingQueue << handler

        when:
        monitor.submitPendingTasks()
        then: 'the task is reported first: the fault ends the run, and observers send nothing after that'
        1 * session.notifyTaskComplete({ it == handler && it.task.failed })
        then:
        1 * session.fault(_ as TaskFault, handler)
        0 * session.fault(*_)
    }

    def 'should report every child of a failed task array submission before faulting the session' () {
        given:
        // a static one-shot: only the first failure since a reset is returned as a TaskFault
        TaskProcessor.reset()
        def session = Mock(Session) {
            canSubmitTasks() >> true
            getExecService() >> Mock(ExecutorService)
        }
        def processor = new TaskProcessorTest.DummyProcessor('foo', session, Mock(BaseScript), new ProcessConfig([:]))
        processor.createStateObj()
        processor.state.update { StateObj it -> 3.times { n -> it.incSubmitted() } }
        and:
        def children = (1..3).collect {
            def task = new TaskRun(processor: processor, context: new TaskContext(processor), config: new TaskConfig(errorStrategy: 'terminate'))
            Mock(TaskHandler, constructorArgs: [task]) { getTask() >> task }
        }
        def array = new TaskArrayRun(processor: processor, context: new TaskContext(processor), config: new TaskConfig(errorStrategy: 'terminate'), children: children)
        def handler = Mock(TaskHandler, constructorArgs: [array]) {
            getTask() >> array
            canForkProcess() >> true
            isReady() >> true
            submit() >> { throw new ProcessFailedException("Failed to submit process to grid scheduler for execution") }
        }
        and:
        def monitor = new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'))
        monitor.@pendingQueue << handler

        when:
        monitor.submitPendingTasks()
        then:
        1 * session.notifyTaskComplete({ it == children[0] && it.task.failed })
        1 * session.notifyTaskComplete({ it == children[1] && it.task.failed })
        1 * session.notifyTaskComplete({ it == children[2] && it.task.failed })
        then: 'one fault, once every child is reported'
        1 * session.fault(_ as TaskFault, children[0])
        0 * session.fault(*_)
    }

    @Unroll
    def 'should release fork slot when submission fails [errorStrategy: #STRATEGY]' () {
        given:
        def session = Mock(Session) {
            canSubmitTasks() >> true
            getExecService() >> Mock(ExecutorService)
        }
        def processor = new TaskProcessorTest.DummyProcessor('foo', session, Mock(BaseScript), new ProcessConfig([maxForks: 1]))
        processor.createStateObj()
        processor.state.update { StateObj it -> it.incSubmitted() }
        and:
        def task = new TaskRun(processor: processor, context: new TaskContext(processor), config: new TaskConfig(errorStrategy: STRATEGY, maxErrors: -1))
        def handler = Mock(TaskHandler, constructorArgs: [task]) {
            getTask() >> task
            canForkProcess() >> true
            isReady() >> true
            submit() >> { throw new ProcessFailedException("Error submitting process 'foo' for execution") }
        }
        and:
        def monitor = new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'))
        monitor.@pendingQueue << handler

        when:
        monitor.submitPendingTasks()
        then:
        processor.forksCount.sum() == 0

        where:
        STRATEGY << ['ignore', 'retry']
    }

    def 'should release fork slot when task array submission fails' () {
        given:
        def session = Mock(Session) {
            canSubmitTasks() >> true
            getExecService() >> Mock(ExecutorService)
        }
        def processor = new TaskProcessorTest.DummyProcessor('foo', session, Mock(BaseScript), new ProcessConfig([maxForks: 1]))
        processor.createStateObj()
        processor.state.update { StateObj it -> 3.times { n -> it.incSubmitted() } }
        and:
        def children = (1..3).collect {
            def task = new TaskRun(processor: processor, context: new TaskContext(processor), config: new TaskConfig(errorStrategy: 'ignore', maxErrors: -1))
            Mock(TaskHandler, constructorArgs: [task]) { getTask() >> task }
        }
        def array = new TaskArrayRun(processor: processor, context: new TaskContext(processor), config: new TaskConfig(errorStrategy: 'ignore', maxErrors: -1), children: children)
        def handler = Mock(TaskHandler, constructorArgs: [array]) {
            getTask() >> array
            canForkProcess() >> true
            isReady() >> true
            submit() >> { throw new ProcessFailedException("Error submitting process 'foo' for execution") }
        }
        and:
        def monitor = new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'))
        monitor.@pendingQueue << handler

        when:
        monitor.submitPendingTasks()
        processor.state.await()
        then:
        processor.state.val.completed == 3
        processor.forksCount.sum() == 0
    }

    def 'should not release fork slot when task is rejected before submission' () {
        given:
        def session = Mock(Session) {
            canSubmitTasks() >> true
            getExecService() >> Mock(ExecutorService)
        }
        def processor = new TaskProcessorTest.DummyProcessor('foo', session, Mock(BaseScript), new ProcessConfig([maxForks: 1]))
        processor.createStateObj()
        processor.state.update { StateObj it -> it.incSubmitted() }
        and:
        def task = new TaskRun(processor: processor, context: new TaskContext(processor), config: new TaskConfig(errorStrategy: 'ignore', maxErrors: -1, cpus: 16))
        def handler = Mock(TaskHandler, constructorArgs: [task]) {
            getTask() >> task
            canForkProcess() >> true
            isReady() >> true
        }
        and:
        def monitor = new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'), resourceTracker: new ResourceTracker(8, 0))
        monitor.@pendingQueue << handler

        when:
        monitor.submitPendingTasks()
        processor.state.await()
        then:
        0 * handler.submit()
        processor.state.val.completed == 1
        processor.forksCount.sum() == 0
    }
    @Unroll
    def 'should finalize task when checking its status fails [errorStrategy: #STRATEGY]' () {
        given:
        def session = Mock(Session) {
            getExecService() >> Mock(ExecutorService)
        }
        def processor = new TaskProcessorTest.DummyProcessor('foo', session, Mock(BaseScript), new ProcessConfig([maxForks: 1]))
        processor.createStateObj()
        processor.state.update { StateObj it -> it.incSubmitted() }
        processor.forksCount.increment()
        and:
        def task = new TaskRun(processor: processor, context: new TaskContext(processor), config: new TaskConfig(errorStrategy: STRATEGY, maxErrors: -1))
        def handler = Mock(TaskHandler, constructorArgs: [task]) {
            getTask() >> task
            checkIfRunning() >> { throw new ProcessFailedException("Process 'foo' failed") }
        }
        and:
        def monitor = new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'))
        monitor.@pendingLock = new ReentrantLock()
        monitor.@slotAvail = monitor.@pendingLock.newCondition()
        monitor.runningQueue.add(handler)

        when:
        monitor.checkAllTasks([handler])
        processor.state.await()
        then:
        1 * handler.kill()
        1 * session.notifyTaskComplete(handler)
        and:
        task.errorAction == ErrorStrategy.valueOf(STRATEGY.toUpperCase())
        processor.state.val.completed == COMPLETED
        processor.forksCount.sum() == 0
        monitor.runningQueue.isEmpty()

        where:
        STRATEGY    | COMPLETED
        'ignore'    | 1
        'retry'     | 0
    }

    def 'should not finalize task twice when an error is raised after it was finalized' () {
        given:
        def session = Mock(Session) {
            getExecService() >> Mock(ExecutorService)
        }
        def processor = new TaskProcessorTest.DummyProcessor('foo', session, Mock(BaseScript), new ProcessConfig([:]))
        processor.createStateObj()
        processor.state.update { StateObj it -> it.incSubmitted() }
        and:
        def task = new TaskRun(processor: processor, context: new TaskContext(processor), config: new TaskConfig(errorStrategy: 'ignore', maxErrors: -1))
        task.error = new Exception('Task failed')
        def handler = Mock(TaskHandler, constructorArgs: [task]) {
            getTask() >> task
            checkIfCompleted() >> true
        }
        and:
        def monitor = new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'))
        monitor.@pendingLock = new ReentrantLock()
        monitor.@slotAvail = monitor.@pendingLock.newCondition()
        monitor.@enableAsyncFinalizer = false
        monitor.runningQueue.add(handler)

        when:
        monitor.checkAllTasks([handler])
        processor.state.await()
        then:
        1 * session.notifyTaskComplete(handler) >> { throw new RuntimeException('Failed to notify task completion') }
        and:
        task.errorAction == ErrorStrategy.TERMINATE
        processor.state.val.completed == 1
    }

    def 'should skip submit if session stops accepting submissions during prepareLauncher' () {
        given:
        def accepting = new AtomicBoolean(true)
        def session = Mock(Session) {
            canSubmitTasks() >> { accepting.get() }
        }
        def monitor = new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'))
        def handler = Mock(TaskHandler) {
            getTask() >> new TaskRun()
            prepareLauncher() >> { accepting.set(false) }
        }

        when:
        monitor.submit(handler)

        then:
        0 * handler.submit()
        0 * handler.kill()
        0 * session.notifyTaskSubmit(_)
        monitor.runningQueue.isEmpty()
    }

    def 'should kill late in-flight submission completed after cleanup even when session is not aborted' () {
        given:
        def enteredSubmit = new CountDownLatch(1)
        def releaseSubmit = new CountDownLatch(1)
        def accepting = new AtomicBoolean(true)
        def session = Mock(Session) {
            canSubmitTasks() >> { accepting.get() }
            isAborted() >> false
            disableJobsCancellation >> false
        }
        def monitor = new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'))
        def task = new TaskRun()
        def handler = Mock(TaskHandler) {
            getTask() >> task
            submit() >> {
                enteredSubmit.countDown()
                assert releaseSubmit.await(5, TimeUnit.SECONDS)
            }
        }

        when: 'submit is in flight while cleanup() closes the monitor'
        def submitter = Thread.start { monitor.submit(handler) }
        assert enteredSubmit.await(5, TimeUnit.SECONDS)
        accepting.set(false)
        monitor.cleanup()
        releaseSubmit.countDown()
        submitter.join(5_000)

        then: 'late job is killed once, never admitted to runningQueue, and emits no submit/complete events'
        !submitter.isAlive()
        1 * handler.kill()
        task.aborted
        monitor.runningQueue.isEmpty()
        0 * session.notifyTaskSubmit(_)
        0 * session.notifyTaskComplete(_)
    }

    def 'should guarantee notifyTaskSubmit completes before cleanup notifies task completion' () {
        given:
        def enteredNotify = new CountDownLatch(1)
        def releaseNotify = new CountDownLatch(1)
        def events = new CopyOnWriteArrayList<String>()
        def task = new TaskRun()
        def handler = Mock(TaskHandler) { getTask() >> task }
        def session = Mock(Session) {
            canSubmitTasks() >> true
            disableJobsCancellation >> false
            notifyTaskSubmit(_) >> {
                enteredNotify.countDown()
                assert releaseNotify.await(5, TimeUnit.SECONDS)
                events << 'submit'
            }
            notifyTaskComplete(_) >> {
                events << 'complete'
            }
        }
        def monitor = new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'))

        when: 'cleanup starts while notifyTaskSubmit is in progress'
        def submitter = Thread.start { monitor.submit(handler) }
        assert enteredNotify.await(5, TimeUnit.SECONDS)
        def cleaner = Thread.start { monitor.cleanup() }
        // give cleaner a moment to block on admissionLock before releasing notifyTaskSubmit
        Thread.sleep(50)
        releaseNotify.countDown()
        submitter.join(5_000)
        cleaner.join(5_000)

        then:
        !submitter.isAlive()
        !cleaner.isAlive()
        1 * handler.kill()
        events == ['submit', 'complete']
        monitor.runningQueue.isEmpty()
    }

    def 'should survive concurrent queue drain in cleanup without NPE and still flush batch kill' () {
        given:
        def session = Mock(Session) { disableJobsCancellation >> false }
        def monitor = new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'))
        def executor = Mock(AbstractGridExecutor) {
            getName() >> 'slurm'
            getConfig() >> new ExecutorConfig([:])
        }
        def h1 = new GridTaskHandler(new TaskRun(workDir: Path.of('/tmp')), executor)
        h1.jobId = 'job-1'
        // Simulate another thread emptying runningQueue between a size() check and poll()
        def racingQueue = new LinkedBlockingQueue<TaskHandler>([h1]) {
            private boolean simulatedRace = false
            @Override int size() {
                final sz = super.size()
                if( sz == 0 && !simulatedRace ) {
                    simulatedRace = true
                    return 1
                }
                return sz
            }
        }
        monitor.@runningQueue = racingQueue

        when:
        monitor.cleanup()

        then:
        noExceptionThrown()
        1 * executor.killTask(['job-1'])
    }

    def 'should kill all array children when cleanup closes monitor during array submit' () {
        given:
        def enteredSubmit = new CountDownLatch(1)
        def releaseSubmit = new CountDownLatch(1)
        def session = Mock(Session) {
            canSubmitTasks() >> true
            disableJobsCancellation >> false
        }
        def monitor = new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'))
        def childTasks = (1..3).collect { new TaskRun() }
        def children = childTasks.collect { t -> Mock(TaskHandler) { getTask() >> t } }
        def arrayHandler = Mock(TaskHandler) {
            getTask() >> Mock(TaskArrayRun) { getChildren() >> children }
            submit() >> {
                enteredSubmit.countDown()
                assert releaseSubmit.await(5, TimeUnit.SECONDS)
            }
        }

        when:
        def submitter = Thread.start { monitor.submit(arrayHandler) }
        assert enteredSubmit.await(5, TimeUnit.SECONDS)
        monitor.cleanup()
        releaseSubmit.countDown()
        submitter.join(5_000)

        then:
        !submitter.isAlive()
        children.each { 1 * it.kill() }
        childTasks.every { it.aborted }
        monitor.runningQueue.isEmpty()
        0 * session.notifyTaskSubmit(_)
    }

    def 'should deliver late kill to ThrottlingExecutor reaper even when submitter thread is interrupted' () {
        given:
        def reaper = ThrottlingExecutor.create(new ThrottlingExecutor.Options().withPoolSize(1).withQueueSize(10).withPoolName('test-reaper'))
        def reaperRan = new CountDownLatch(1)
        def interruptedAfterSubmit = new AtomicBoolean(false)
        def session = Mock(Session) {
            canSubmitTasks() >> true
            disableJobsCancellation >> false
        }
        def monitor = new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'))
        def handler = Mock(TaskHandler) {
            getTask() >> new TaskRun()
            submit() >> {
                monitor.cleanup()
                Thread.currentThread().interrupt()
            }
            kill() >> {
                reaper.submit({ reaperRan.countDown() } as Runnable)
            }
        }

        when:
        def t = Thread.start {
            monitor.submit(handler)
            interruptedAfterSubmit.set(Thread.currentThread().isInterrupted())
        }
        t.join(5_000)

        then:
        reaperRan.await(5, TimeUnit.SECONDS)
        interruptedAfterSubmit.get()

        cleanup:
        reaper.shutdownNow()
    }

    def 'should respect disableJobsCancellation on late in-flight submission' () {
        given:
        def session = Mock(Session) {
            canSubmitTasks() >> true
            disableJobsCancellation >> true
        }
        def monitor = new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'))
        def handler = Mock(TaskHandler) {
            getTask() >> new TaskRun()
            submit() >> { monitor.cleanup() }
        }

        when:
        monitor.submit(handler)

        then:
        0 * handler.kill()
        0 * session.notifyTaskSubmit(_)
        monitor.runningQueue.isEmpty()
    }

    def 'should ignore submit error in submitPendingTasks once monitor stops accepting submissions' () {
        given:
        def session = Mock(Session) {
            canSubmitTasks() >> true
            disableJobsCancellation >> false
            getExecService() >> Mock(ExecutorService)
        }
        def processor = new TaskProcessorTest.DummyProcessor('foo', session, Mock(BaseScript), new ProcessConfig([maxForks: 1]))
        processor.createStateObj()
        def task1 = new TaskRun(processor: processor, context: new TaskContext(processor), config: new TaskConfig())
        def task2 = new TaskRun(processor: processor, context: new TaskContext(processor), config: new TaskConfig())
        def handler1 = Mock(TaskHandler, constructorArgs: [task1]) {
            getTask() >> task1
            canForkProcess() >> true
            isReady() >> true
        }
        def handler2 = Mock(TaskHandler, constructorArgs: [task2]) {
            getTask() >> task2
            canForkProcess() >> true
            isReady() >> true
        }
        def submitAttempted = new AtomicBoolean(false)
        TaskPollingMonitor monitor
        monitor = Spy(new TaskPollingMonitor(name: 'foo', session: session, pollInterval: Duration.of('1min'))) {
            submit(handler1) >> {
                submitAttempted.set(true)
                monitor.cleanup()
                throw new java.util.concurrent.RejectedExecutionException('pool shutting down')
            }
        }
        monitor.@pendingQueue.addAll([handler1, handler2])

        when:
        monitor.submitPendingTasks()

        then:
        submitAttempted.get()
        0 * monitor.notifyTaskComplete(_)
        0 * session.notifyTaskComplete(_)
        0 * monitor.submit(handler2)
        processor.forksCount.sum() == 0
        processor.state.val.completed == 0
        monitor.@pendingQueue.size() == 1
        monitor.@pendingQueue.peek().is(handler2)
    }
}
