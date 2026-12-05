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

package nextflow.cloud.google.batch

import java.nio.file.Path
import java.util.concurrent.CountDownLatch
import java.util.concurrent.TimeUnit
import java.util.concurrent.atomic.AtomicBoolean

import com.google.cloud.storage.contrib.nio.CloudStorageFileSystem
import nextflow.Session
import nextflow.SysEnv
import nextflow.cloud.google.batch.client.BatchClient
import nextflow.cloud.google.batch.logging.BatchLogging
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
class GoogleBatchExecutorTest extends Specification {

    def 'should check is fusion' () {
        given:
        SysEnv.push(ENV)
        and:
        def sess = Mock(Session) {
            getConfig() >> CONFIG
        }
        def executor = new GoogleBatchExecutor(session: sess)

        expect:
        executor.isFusionEnabled() == EXPECTED

        cleanup:
        SysEnv.pop()

        where:
        CONFIG                      | ENV                       | EXPECTED
        [:]                         | [:]                       | false
        [fusion:[enabled: true]]    | [:]                       | true
        [fusion:[enabled: false]]   | [FUSION_ENABLED:'true']   | false     // <-- config has priority
        [:]                         | [FUSION_ENABLED:'true']   | true
        [:]                         | [FUSION_ENABLED:'false']  | false
    }

    @Unroll
    def 'should check cloudinfo enabled' () {
        given:
        SysEnv.push(ENV)
        and:
        def sess = Mock(Session) { getConfig() >> [:] }
        def executor = new GoogleBatchExecutor(session: sess)

        expect:
        executor.isCloudinfoEnabled() == EXPECTED

        cleanup:
        SysEnv.pop()

        where:
        ENV                             | EXPECTED
        [:]                             | true
        [NXF_CLOUDINFO_ENABLED:'true']  | true
        [NXF_CLOUDINFO_ENABLED:'false'] | false
    }

    def 'should get array index variable and start' () {
        given:
        def executor = Spy(GoogleBatchExecutor)
        expect:
        executor.getArrayIndexName() == 'BATCH_TASK_INDEX'
        executor.getArrayIndexStart() == 0
    }

    @Unroll
    def 'should get array task id' () {
        given:
        def executor = Spy(GoogleBatchExecutor)
        expect:
        executor.getArrayTaskId(JOB_ID, TASK_INDEX) == EXPECTED

        where:
        JOB_ID      | TASK_INDEX    | EXPECTED
        'foo'       | 1             | '1'
        'bar'       | 2             | '2'
    }

    protected Path gs(String str) {
        def b = str.tokenize('/')[0]
        def p = str.tokenize('/')[1..-1].join('/')
        CloudStorageFileSystem.forBucket(b).getPath('/'+p)
    }

    @Unroll
    def 'should get array task id' () {
        given:
        def executor = Spy(GoogleBatchExecutor) {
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
        false   | false       | gs('/foo/work/dir')   | '/mnt/disks/foo/work/dir'
        true    | false       | gs('/foo/work/dir')   | '/fusion/gs/foo/work/dir'
        false   | true        | Path.of('/nfs/work')  | '/nfs/work'
    }

    def 'should get array launch command' (){
        given:
        def executor = Spy(GoogleBatchExecutor) {
            isFusionEnabled()>>FUSION
            isWorkDirDefaultFS()>>DEFAULT_FS
        }
        expect:
        executor.getArrayLaunchCommand(TASK_DIR) == EXPECTED

        where:
        FUSION  | DEFAULT_FS  | TASK_DIR            | EXPECTED
        false   | false       | 'gs://foo/work/dir' | '/bin/bash -o pipefail -c \'trap "{ cp .command.log gs://foo/work/dir/.command.log; }" EXIT; /bin/bash gs://foo/work/dir/.command.run 2>&1 | tee .command.log\''
        true    | false       | '/fusion/work/dir'  | 'bash /fusion/work/dir/.command.run'
        false   | true        | '/nfs/work/dir'     | 'bash /nfs/work/dir/.command.run > /nfs/work/dir/.command.log 2>&1'
    }

    def 'should validate shouldDeleteJob method' () {
        given:
        def executor = Spy(GoogleBatchExecutor)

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

    def 'should let in-flight submission deliver deleteJob to reaper before reaper and client shut down' () {
        given:
        def submitter = ThrottlingExecutor.create(new ThrottlingExecutor.Options().withPoolSize(1).withQueueSize(10).withPoolName('gbatch-submitter'))
        def reaper = ThrottlingExecutor.create(new ThrottlingExecutor.Options().withPoolSize(1).withQueueSize(10).withPoolName('gbatch-reaper'))
        def client = Mock(BatchClient)
        def logging = Mock(BatchLogging)
        def executor = new GoogleBatchExecutor()
        executor.@submitter = submitter
        executor.@reaper = reaper
        executor.@client = client
        executor.@logging = logging

        def accepting = new AtomicBoolean(true)
        def session = Mock(Session) {
            canSubmitTasks() >> { accepting.get() }
            disableJobsCancellation >> false
        }
        def monitor = new ParallelPollingMonitor(submitter, [session: session, name: 'google-batch', pollInterval: '1sec'])

        def enteredSubmit = new CountDownLatch(1)
        def releaseSubmit = new CountDownLatch(1)
        def clientClosed = new AtomicBoolean(false)
        def reaperSawOpenClient = new AtomicBoolean(false)
        def inFlightHandler = Mock(TaskHandler) {
            getTask() >> new TaskRun()
            submit() >> {
                enteredSubmit.countDown()
                assert releaseSubmit.await(5, TimeUnit.SECONDS)
            }
            kill() >> {
                reaper.submit({
                    reaperSawOpenClient.set(!clientClosed.get())
                    client.deleteJob('job-1')
                } as Runnable)
            }
        }
        def queuedHandler = Mock(TaskHandler) { getTask() >> new TaskRun() }

        when:
        monitor.submit(inFlightHandler)
        assert enteredSubmit.await(5, TimeUnit.SECONDS)
        monitor.submit(queuedHandler)

        accepting.set(false)
        monitor.cleanup()

        def shutdownThread = Thread.start { executor.shutdown() }
        def deadline = System.currentTimeMillis() + 5_000
        while( !submitter.getQueue().isEmpty() && System.currentTimeMillis() < deadline ) {
            Thread.sleep(10)
        }
        releaseSubmit.countDown()
        shutdownThread.join(5_000)

        then:
        !shutdownThread.isAlive()
        reaperSawOpenClient.get()
        !monitor.hasInFlightSubmissions()
        0 * queuedHandler.prepareLauncher()
        0 * queuedHandler.submit()
        1 * client.deleteJob('job-1')
        1 * client.shutdown() >> { clientClosed.set(true) }
        1 * logging.close()
        submitter.isTerminated()
        reaper.isTerminated()
    }
}
