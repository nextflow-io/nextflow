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

package nextflow.executor

import java.nio.file.Path
import java.util.concurrent.CountDownLatch
import java.util.concurrent.TimeUnit
import java.util.concurrent.atomic.AtomicBoolean
import java.util.concurrent.atomic.AtomicInteger

import nextflow.Session
import nextflow.SysEnv
import nextflow.cloud.aws.batch.AwsBatchExecutor
import nextflow.cloud.aws.batch.AwsOptions
import nextflow.cloud.aws.util.S3PathFactory
import nextflow.processor.ParallelPollingMonitor
import nextflow.processor.TaskHandler
import nextflow.processor.TaskRun
import nextflow.util.ThrottlingExecutor
import spock.lang.Specification
import spock.lang.Unroll
/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class AwsBatchExecutorTest extends Specification {

    def 'should check is fusion' () {
        given:
        SysEnv.push(ENV)
        and:
        def sess = Mock(Session) {
            getConfig() >> CONFIG
        }
        def executor = new AwsBatchExecutor(session: sess)

        expect:
        executor.isFusionEnabled() == EXPECTED

        cleanup:
        SysEnv.pop()

        where:
        CONFIG                      | ENV                           | EXPECTED
        [:]                         | [:]                           | false
        [fusion:[enabled: true]]    | [:]                           | true
        [fusion:[enabled: false]]   | [FUSION_ENABLED:'true']   | false     // <-- config has priority
        [:]                         | [FUSION_ENABLED:'true']   | true
        [:]                         | [FUSION_ENABLED:'false']  | false

    }

    def 'should validate shouldDeleteJob method' () {
        given:
        def executor = Spy(AwsBatchExecutor)

        expect:
        executor.shouldDeleteJob('job-1')
        executor.shouldDeleteJob('job-2')
        executor.shouldDeleteJob('job-3')
        and:
        !executor.shouldDeleteJob('job-1')
        !executor.shouldDeleteJob('job-1')
        !executor.shouldDeleteJob('job-2')
        !executor.shouldDeleteJob('job-2')
        !executor.shouldDeleteJob('job-3')
        !executor.shouldDeleteJob('job-3')
    }

    def 'should get array index variable and start' () {
        given:
        def executor = Spy(AwsBatchExecutor)
        expect:
        executor.getArrayIndexName() == 'AWS_BATCH_JOB_ARRAY_INDEX'
        executor.getArrayIndexStart() == 0
    }

    @Unroll
    def 'should get array task id' () {
        given:
        def executor = Spy(AwsBatchExecutor)
        expect:
        executor.getArrayTaskId(JOB_ID, TASK_INDEX) == EXPECTED

        where:
        JOB_ID      | TASK_INDEX    | EXPECTED
        'foo'       | 1             | 'foo:1'
        'bar'       | 2             | 'bar:2'
    }

    protected Path s3(String path) {
        S3PathFactory.parse('s3:/' + path)
    }

    @Unroll
    def 'should get array task id' () {
        given:
        def executor = Spy(AwsBatchExecutor) {
            isFusionEnabled()>>FUSION
            isWorkDirDefaultFS()>>DEFAULT_FS
        }
        and:
        def handler = Mock(TaskHandler) {
            getTask() >> Mock(TaskRun) { getWorkDir() >> WORK_DIR }
        }
        expect:
        executor.getArrayWorkDir(handler) == EXPECTED

        where:
        FUSION  | DEFAULT_FS  | WORK_DIR              | EXPECTED
        false   | false       | s3('/foo/work/dir')   | 's3://foo/work/dir'
        true    | false       | s3('/foo/work/dir')   | '/fusion/s3/foo/work/dir'
        false   | true        | Path.of('/nfs/work')  | '/nfs/work'
    }

    def 'should get array launch command' (){
        given:
        def executor = Spy(AwsBatchExecutor) {
            isFusionEnabled()>>FUSION
            isWorkDirDefaultFS()>>DEFAULT_FS
            getAwsOptions() >> Mock(AwsOptions) {
                getS5cmdPath() >> { S5CMD ? 's5cmd' : null }
                getAwsCli() >> { 'aws' }
            }
        }
        expect:
        executor.getArrayLaunchCommand(TASK_DIR) == EXPECTED

        where:
        FUSION  | DEFAULT_FS  | S5CMD   | TASK_DIR            | EXPECTED
        false   | false       | false   | 's3://foo/work/dir' | 'bash -o pipefail -c \'trap "[[ -n \\$pid ]] && kill -TERM \\$pid" TERM; trap "{ ret=$?; aws s3 cp --only-show-errors .command.log s3://foo/work/dir/.command.log||true; exit $ret; }" EXIT; aws s3 cp --only-show-errors s3://foo/work/dir/.command.run - | bash > >(tee .command.log) 2>&1 & pid=$!; wait $pid\''
        false   | false       | true    | 's3://foo/work/dir' | 'bash -o pipefail -c \'trap "[[ -n \\$pid ]] && kill -TERM \\$pid" TERM; trap "{ ret=$?; s5cmd cp .command.log s3://foo/work/dir/.command.log||true; exit $ret; }" EXIT; s5cmd cat s3://foo/work/dir/.command.run | bash > >(tee .command.log) 2>&1 & pid=$!; wait $pid\''
        and:
        true    | false       | false   | '/fusion/work/dir'  | 'bash /fusion/work/dir/.command.run'
        false   | true        | false   | '/nfs/work/dir'     | 'bash /nfs/work/dir/.command.run > /nfs/work/dir/.command.log 2>&1'
    }

    def 'should let in-flight submission deliver terminateJob to reaper before reaper shuts down' () {
        given:
        def submitter = ThrottlingExecutor.create(new ThrottlingExecutor.Options().withPoolSize(1).withQueueSize(10).withPoolName('test-submitter'))
        def reaper = ThrottlingExecutor.create(new ThrottlingExecutor.Options().withPoolSize(1).withQueueSize(10).withPoolName('test-reaper'))
        def executor = new AwsBatchExecutor()
        executor.@submitter = submitter
        executor.@reaper = reaper

        def accepting = new AtomicBoolean(true)
        def session = Mock(Session) {
            canSubmitTasks() >> { accepting.get() }
            disableJobsCancellation >> false
        }
        def monitor = new ParallelPollingMonitor(submitter, [session: session, name: 'awsbatch', pollInterval: '1sec'])

        def enteredSubmit = new CountDownLatch(1)
        def releaseSubmit = new CountDownLatch(1)
        def reaperKilled = new AtomicBoolean(false)
        def queuedSubmitted = new AtomicInteger(0)

        def inFlightHandler = Mock(TaskHandler) {
            getTask() >> new TaskRun()
            submit() >> {
                enteredSubmit.countDown()
                assert releaseSubmit.await(5, TimeUnit.SECONDS)
            }
            kill() >> {
                reaper.submit({ reaperKilled.set(true) } as Runnable)
            }
        }
        def queuedHandler = Mock(TaskHandler) {
            getTask() >> new TaskRun()
            submit() >> { queuedSubmitted.incrementAndGet() }
        }

        when: 'one submission is in flight and another is queued when abort + cleanup + shutdown occur'
        monitor.submit(inFlightHandler)
        assert enteredSubmit.await(5, TimeUnit.SECONDS)
        monitor.submit(queuedHandler)

        accepting.set(false)
        monitor.cleanup()

        def shutdownThread = Thread.start { executor.shutdown() }
        // wait until shutdownGracefully() has drained the queued submission before releasing the in-flight RPC
        def deadline = System.currentTimeMillis() + 5_000
        while( !submitter.getQueue().isEmpty() && System.currentTimeMillis() < deadline ) {
            Thread.sleep(10)
        }
        releaseSubmit.countDown()
        shutdownThread.join(5_000)

        then: 'in-flight job was killed via reaper before shutdown returned, and queued job was drained before executing'
        !shutdownThread.isAlive()
        reaperKilled.get()
        queuedSubmitted.get() == 0
        !monitor.hasInFlightSubmissions()
        0 * queuedHandler.prepareLauncher()
        submitter.isTerminated()
        reaper.isTerminated()
    }

}
