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

package io.seqera.executor

import test.OutputCapture
import org.junit.Rule
import com.google.common.hash.HashCode
import io.seqera.config.ExecutorOpts
import io.seqera.config.SchedulingOpts
import io.seqera.sched.api.schema.v1b1.AcceleratorTypeV1b1
import io.seqera.sched.api.schema.v1b1.AcceleratorV1b1
import io.seqera.sched.api.schema.v1b1.AttemptMachineV1b1
import io.seqera.sched.api.schema.v1b1.GetTaskResponseV1b1
import io.seqera.sched.api.schema.v1b1.PredictionModelV1b1
import io.seqera.sched.api.schema.v1b1.PriceModelV1b1 as SchedPriceModel
import io.seqera.sched.api.schema.v1b1.ProvisioningV1b1
import io.seqera.sched.api.schema.v1b1.ResourcesV1b1
import io.seqera.sched.api.schema.v1b1.TaskAttemptV1b1
import io.seqera.sched.api.schema.v1b1.TaskStatusV1b1 as SchedTaskStatus
import io.seqera.sched.api.schema.v1b1.TaskSubmissionV1b1
import io.seqera.sched.api.schema.v1b1.TaskV1b1
import io.seqera.sched.client.SchedClient
import nextflow.cloud.types.CloudMachineInfo
import nextflow.executor.res.AcceleratorResource
import nextflow.cloud.types.PriceModel
import nextflow.util.Duration
import nextflow.util.MemoryUnit
import nextflow.exception.ProcessException
import nextflow.processor.TaskConfig
import nextflow.processor.TaskId
import nextflow.processor.TaskProcessor
import nextflow.processor.TaskRun
import nextflow.processor.TaskStatus
import nextflow.Global
import nextflow.fusion.FusionConfig
import spock.lang.Specification
import spock.lang.Unroll

import java.nio.file.Paths
import java.time.Instant
import java.time.OffsetDateTime
import java.time.ZoneOffset

/**
 * Tests for SeqeraTaskHandler metadata fetching functionality
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class SeqeraTaskHandlerTest extends Specification {

    @Rule
    OutputCapture capture = new OutputCapture()

    def 'should return null for getMachineInfo when cachedTask is null'() {
        given:
        def handler = createHandler()

        expect:
        handler.getMachineInfo() == null
    }

    def 'should return null for getMachineInfo when attempts list is empty'() {
        given:
        def handler = createHandler()
        handler.cachedTask = new TaskV1b1().attempts([])

        expect:
        handler.getMachineInfo() == null
    }

    def 'should return null for getMachineInfo when last attempt has no machine info'() {
        given:
        def handler = createHandler()
        def attempt = new TaskAttemptV1b1()
            .index(1)
            .nativeId('arn:aws:ecs:us-east-1:123:task/abc')
            .status(SchedTaskStatus.SUCCEEDED)
        handler.cachedTask = new TaskV1b1().attempts([attempt])

        expect:
        handler.getMachineInfo() == null
    }

    def 'should extract machine info from last task attempt'() {
        given:
        def handler = createHandler()
        def machineInfo = new AttemptMachineV1b1()
            .type('m5.large')
            .zone('us-east-1a')
            .priceModel(SchedPriceModel.SPOT)
        def attempt = new TaskAttemptV1b1()
            .index(1)
            .nativeId('arn:aws:ecs:us-east-1:123:task/abc')
            .status(SchedTaskStatus.SUCCEEDED)
            .machine(machineInfo)
        handler.cachedTask = new TaskV1b1().attempts([attempt])

        when:
        def result = handler.getMachineInfo()

        then:
        result != null
        result.type == 'm5.large'
        result.zone == 'us-east-1a'
        result.priceModel == PriceModel.spot
    }

    def 'should cache machine info after first retrieval'() {
        given:
        def handler = createHandler()
        def machineInfo = new AttemptMachineV1b1()
            .type('c5.xlarge')
            .zone('eu-west-1b')
            .priceModel(SchedPriceModel.STANDARD)
        def attempt = new TaskAttemptV1b1()
            .index(1)
            .nativeId('arn:aws:ecs:eu-west-1:123:task/xyz')
            .status(SchedTaskStatus.SUCCEEDED)
            .machine(machineInfo)
        handler.cachedTask = new TaskV1b1().attempts([attempt])

        when:
        def first = handler.getMachineInfo()
        // Clear the cached task state
        handler.cachedTask = null
        def second = handler.getMachineInfo()

        then:
        first.is(second)
    }

    def 'should use last attempt when multiple attempts exist'() {
        given:
        def handler = createHandler()
        def info1 = new AttemptMachineV1b1().type('m5.large').zone('us-east-1a').priceModel(SchedPriceModel.SPOT)
        def info2 = new AttemptMachineV1b1().type('c5.xlarge').zone('us-east-1b').priceModel(SchedPriceModel.STANDARD)
        def attempt1 = new TaskAttemptV1b1().index(1).nativeId('task-1').status(SchedTaskStatus.FAILED).machine(info1)
        def attempt2 = new TaskAttemptV1b1().index(2).nativeId('task-2').status(SchedTaskStatus.SUCCEEDED).machine(info2)
        handler.cachedTask = new TaskV1b1().attempts([attempt1, attempt2])

        when:
        def result = handler.getMachineInfo()

        then:
        result.type == 'c5.xlarge'
        result.zone == 'us-east-1b'
        result.priceModel == PriceModel.standard
    }

    def 'should return null for getNumSpotInterruptions when task not completed'() {
        given:
        def handler = createHandler()
        handler.taskId = 'task-123'
        handler.status = TaskStatus.RUNNING
        handler.cachedTask = new TaskV1b1().spotInterruptions(2)

        expect:
        handler.getNumSpotInterruptions() == null
    }

    def 'should return null for getNumSpotInterruptions when cachedTask is null'() {
        given:
        def handler = createHandler()
        handler.taskId = 'task-123'
        handler.status = TaskStatus.COMPLETED

        expect:
        handler.getNumSpotInterruptions() == null
    }

    def 'should return spot interruptions count from task state'() {
        given:
        def handler = createHandler()
        handler.taskId = 'task-123'
        handler.status = TaskStatus.COMPLETED
        handler.cachedTask = new TaskV1b1().spotInterruptions(3)

        expect:
        handler.getNumSpotInterruptions() == 3
    }

    def 'should return zero spot interruptions when none occurred'() {
        given:
        def handler = createHandler()
        handler.taskId = 'task-123'
        handler.status = TaskStatus.COMPLETED
        handler.cachedTask = new TaskV1b1().spotInterruptions(0)

        expect:
        handler.getNumSpotInterruptions() == 0
    }

    def 'should return null for getLogStreamId when cachedTask is null'() {
        given:
        def handler = createHandler()

        expect:
        handler.getLogStreamId() == null
    }

    def 'should return log stream id from cached task state'() {
        given:
        def handler = createHandler()
        handler.cachedTask = new TaskV1b1().logStreamId('log-stream-abc123')

        expect:
        handler.getLogStreamId() == 'log-stream-abc123'
    }

    def 'should return null for getNativeId when cachedTask is null'() {
        given:
        def handler = createHandler()

        expect:
        handler.getNativeId() == null
    }

    def 'should return task id from cached task state'() {
        given:
        def handler = createHandler()
        handler.cachedTask = new TaskV1b1().id('tsk-abc123')

        expect:
        handler.getNativeId() == 'tsk-abc123'
    }

    def 'should populate trace record with metadata'() {
        given:
        def handler = createHandlerForTraceTest()
        handler.taskId = 'task-123'
        handler.status = TaskStatus.COMPLETED
        def machineInfo = new AttemptMachineV1b1()
            .type('m5.large')
            .zone('us-east-1a')
            .priceModel(SchedPriceModel.SPOT)
        def resources = new ResourcesV1b1().cpus(2d).memoryMiB(4096)
        def attempt = new TaskAttemptV1b1()
            .index(1)
            .nativeId('arn:aws:ecs:us-east-1:123:task/abc')
            .status(SchedTaskStatus.SUCCEEDED)
            .machine(machineInfo)
            .resources(resources)
        handler.cachedTask = new TaskV1b1()
            .id('tsk-xyz789')
            .attempts([attempt])
            .spotInterruptions(2)
            .logStreamId('log-stream-xyz')

        when:
        def trace = handler.getTraceRecord()

        then:
        trace.get('native_id') == 'tsk-xyz789'
        trace.getMachineInfo().type == 'm5.large'
        trace.getNumSpotInterruptions() == 2
        trace.getLogStreamId() == 'log-stream-xyz'
        trace.getResourceAllocation() == [cpuShares: 2048, memoryMiB: 4096]
        trace.getExecutorName() == 'seqera/aws'
    }

    def 'should report the configured provider in the trace executor name: #provider'() {
        given:
        def handler = createHandlerForTraceTest(provider)
        handler.taskId = 'task-123'
        handler.status = TaskStatus.COMPLETED

        expect:
        handler.getTraceRecord().getExecutorName() == expected

        where:
        provider | expected
        'aws'    | 'seqera/aws'
        'azure'  | 'seqera/azure'
        'gcp'    | 'seqera/gcp'
        'AZURE'  | 'seqera/azure'
        ' Gcp '  | 'seqera/gcp'
        ''       | 'seqera/aws'
        null     | 'seqera/aws'
    }

    def 'should anchor the trace start on the last attempt and report the retry time: #desc'() {
        given: 'Nextflow saw the task RUNNING at t=100s and complete at t=1000s'
        def handler = createHandlerForTraceTest()
        handler.taskId = 'task-123'
        handler.status = TaskStatus.COMPLETED
        handler.submitTimeMillis = 50_000
        handler.startTimeMillis = 100_000
        handler.completeTimeMillis = 1_000_000
        handler.cachedTask = new TaskV1b1().attempts(starts.collect { Long ms ->
            new TaskAttemptV1b1().startedAt(ms != null ? OffsetDateTime.ofInstant(Instant.ofEpochMilli(ms), ZoneOffset.UTC) : null)
        })

        when:
        def trace = handler.getTraceRecord()

        then:
        trace.get('start') == start
        trace.get('realtime') == realtime
        trace.getNumAttempts() == attempts
        trace.getRetryTime() == retry

        where:
        desc                        | starts                 || start      | realtime | attempts | retry
        'single attempt'            | [100_000L]             || 100_000L   | 900_000L | 1        | null
        'reclaimed, then succeeded' | [100_000L, 700_000L]   || 700_000L   | 300_000L | 2        | 600_000L
        'last attempt never ran'    | [100_000L, null]       || 100_000L   | 900_000L | 2        | null
        'last start after complete' | [100_000L, 1_200_000L] || 1_000_000L | 0L       | 2        | 900_000L
        'last start not after seen' | [50_000L, 100_000L]    || 100_000L   | 900_000L | 2        | null
    }

    def 'should detect completion when batch submission fails'() {
        given:
        def error = new RuntimeException('Batch submission failed')
        def handler = createHandlerWithError(error)
        // Simulate batch submission failure - task has error and status is COMPLETED but never went through RUNNING
        handler.status = TaskStatus.COMPLETED

        expect:
        // checkIfCompleted should return true to allow proper error propagation
        handler.checkIfCompleted() == true
    }

    def 'should not detect completion for normal pending task'() {
        given:
        def handler = createHandler()
        // Normal task that has been submitted but not yet running
        handler.status = TaskStatus.SUBMITTED

        expect:
        // checkIfCompleted should return false - task is still pending
        handler.checkIfCompleted() == false
    }

    def 'should set task error with error message when failed with no exit code'() {
        given:
        Throwable capturedError = null
        Integer capturedExitStatus = null
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getConfig() >> Mock(TaskConfig)
            lazyName() >> 'test_task'
            setExitStatus(_) >> { args -> capturedExitStatus = args[0] }
            getExitStatus() >> { capturedExitStatus }
            setError(_) >> { args -> capturedError = args[0] }
            setStdout(_) >> {}
            setStderr(_) >> {}
        }
        def taskState = new TaskV1b1()
            .status(SchedTaskStatus.FAILED)
            .errorMessage('Container terminated with OOMKilled')
        def describeResponse = new GetTaskResponseV1b1().task(taskState)
        def client = Mock(SchedClient) {
            getTask(_) >> describeResponse
            getTaskLogs(_) >> null
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> client
            getRunResourceLabels() >> [:]
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            readExitFile() >> Integer.MAX_VALUE
        }
        handler.setBatchTaskId('task-123')
        handler.status = TaskStatus.RUNNING

        when:
        def completed = handler.checkIfCompleted()

        then:
        completed
        capturedExitStatus == Integer.MAX_VALUE
        capturedError instanceof ProcessException
        capturedError.message == 'Container terminated with OOMKilled'
    }

    def 'should set task error with fallback message when failed with no exit code and no error message'() {
        given:
        Throwable capturedError = null
        Integer capturedExitStatus = null
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getConfig() >> Mock(TaskConfig)
            lazyName() >> 'test_task'
            setExitStatus(_) >> { args -> capturedExitStatus = args[0] }
            getExitStatus() >> { capturedExitStatus }
            setError(_) >> { args -> capturedError = args[0] }
            setStdout(_) >> {}
            setStderr(_) >> {}
        }
        def taskState = new TaskV1b1()
            .status(SchedTaskStatus.FAILED)
        def describeResponse = new GetTaskResponseV1b1().task(taskState)
        def client = Mock(SchedClient) {
            getTask(_) >> describeResponse
            getTaskLogs(_) >> null
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> client
            getRunResourceLabels() >> [:]
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            readExitFile() >> Integer.MAX_VALUE
        }
        handler.setBatchTaskId('task-456')
        handler.status = TaskStatus.RUNNING

        when:
        def completed = handler.checkIfCompleted()

        then:
        completed
        capturedExitStatus == Integer.MAX_VALUE
        capturedError instanceof ProcessException
        capturedError.message == 'Task failed for unknown reason'
    }

    def 'should not set task error when failed with valid exit code'() {
        given:
        Throwable capturedError = null
        Integer capturedExitStatus = null
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getConfig() >> Mock(TaskConfig)
            lazyName() >> 'test_task'
            setExitStatus(_) >> { args -> capturedExitStatus = args[0] }
            getExitStatus() >> { capturedExitStatus }
            setError(_) >> { args -> capturedError = args[0] }
            setStdout(_) >> {}
            setStderr(_) >> {}
        }
        def taskState = new TaskV1b1()
            .status(SchedTaskStatus.FAILED)
            .errorMessage('Some error')
        def describeResponse = new GetTaskResponseV1b1().task(taskState)
        def client = Mock(SchedClient) {
            getTask(_) >> describeResponse
            getTaskLogs(_) >> null
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> client
            getRunResourceLabels() >> [:]
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            readExitFile() >> 1
        }
        handler.setBatchTaskId('task-789')
        handler.status = TaskStatus.RUNNING

        when:
        def completed = handler.checkIfCompleted()

        then:
        completed
        capturedExitStatus == 1
        capturedError == null
    }

    @Unroll
    def 'should handle the scheduler retry verdict [status=#STATUS; exit=#EXIT; retryable=#RETRYABLE; failCount=#FAIL_COUNT]'() {
        given:
        Throwable capturedError = null
        Integer capturedExitStatus = null
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getConfig() >> Mock(TaskConfig) { getMaxRetries() >> 3 }
            lazyName() >> 'test_task'
            getFailCount() >> FAIL_COUNT
            setExitStatus(_) >> { args -> capturedExitStatus = args[0] }
            getExitStatus() >> { capturedExitStatus }
            setError(_) >> { args -> capturedError = args[0] }
            setStdout(_) >> {}
            setStderr(_) >> {}
        }
        def taskState = new TaskV1b1()
            .status(STATUS)
            .exitCode(EXIT)
            .errorMessage('Fusion snapshot restore failed')
            .retryable(RETRYABLE)
            .retryReason(RETRYABLE ? 'SNAPSHOT_RESTORE_FAILED' : null)
        def describeResponse = new GetTaskResponseV1b1().task(taskState)
        def client = Mock(SchedClient) {
            getTask(_) >> describeResponse
            getTaskLogs(_) >> null
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> client
            getRunResourceLabels() >> [:]
        }
        def handler = new SeqeraTaskHandler(taskRun, executor)
        handler.setBatchTaskId('task-175')
        handler.status = TaskStatus.RUNNING

        when:
        def completed = handler.checkIfCompleted()

        then:
        completed
        capturedExitStatus == (EXIT != null ? EXIT : Integer.MAX_VALUE)
        capturedError?.getClass() == ERROR
        capturedError?.message == MESSAGE
        0 * taskRun.setAborted(_)

        where:
        STATUS                    | EXIT | RETRYABLE | FAIL_COUNT  | ERROR                    | MESSAGE
        SchedTaskStatus.FAILED    | 175  | true      | 0           | SeqeraRetryableException | 'Task failed with a retryable error (reason: SNAPSHOT_RESTORE_FAILED; exit: 175) -- Fusion snapshot restore failed'
        SchedTaskStatus.FAILED    | 175  | true      | 2           | SeqeraRetryableException | 'Task failed with a retryable error (reason: SNAPSHOT_RESTORE_FAILED; exit: 175) -- Fusion snapshot restore failed'
        SchedTaskStatus.FAILED    | 175  | true      | 3           | null                     | null
        SchedTaskStatus.FAILED    | null | true      | 3           | ProcessException         | 'Fusion snapshot restore failed'
        SchedTaskStatus.FAILED    | 175  | false     | 0           | null                     | null
        SchedTaskStatus.FAILED    | 175  | null      | 0           | null                     | null
        SchedTaskStatus.SUCCEEDED | 0    | true      | 0           | null                     | null
    }

    def 'should use scheduler API exit code when exit file is not available on a failed task'() {
        given:
        Throwable capturedError = null
        Integer capturedExitStatus = null
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getConfig() >> Mock(TaskConfig)
            lazyName() >> 'test_task'
            setExitStatus(_) >> { args -> capturedExitStatus = args[0] }
            getExitStatus() >> { capturedExitStatus }
            setError(_) >> { args -> capturedError = args[0] }
            setStdout(_) >> {}
            setStderr(_) >> {}
        }
        def taskState = new TaskV1b1()
            .status(SchedTaskStatus.FAILED)
            .exitCode(137)
        def describeResponse = new GetTaskResponseV1b1().task(taskState)
        def client = Mock(SchedClient) {
            getTask(_) >> describeResponse
            getTaskLogs(_) >> null
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> client
            getRunResourceLabels() >> [:]
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            readExitFile() >> Integer.MAX_VALUE
        }
        handler.setBatchTaskId('task-oom')
        handler.status = TaskStatus.RUNNING

        when:
        def completed = handler.checkIfCompleted()

        then:
        completed
        // the .exitcode file was unavailable, so the exit status comes from the scheduler API
        capturedExitStatus == 137
        // a real exit code is present, so no generic error is set
        capturedError == null
    }

    def 'should use scheduler API exit code when exit file is not available on a succeeded task'() {
        given:
        Throwable capturedError = null
        Integer capturedExitStatus = null
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getConfig() >> Mock(TaskConfig)
            lazyName() >> 'test_task'
            setExitStatus(_) >> { args -> capturedExitStatus = args[0] }
            getExitStatus() >> { capturedExitStatus }
            setError(_) >> { args -> capturedError = args[0] }
            setStdout(_) >> {}
            setStderr(_) >> {}
        }
        def taskState = new TaskV1b1()
            .status(SchedTaskStatus.SUCCEEDED)
            .exitCode(0)
        def describeResponse = new GetTaskResponseV1b1().task(taskState)
        def client = Mock(SchedClient) {
            getTask(_) >> describeResponse
            getTaskLogs(_) >> null
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> client
            getRunResourceLabels() >> [:]
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            readExitFile() >> Integer.MAX_VALUE
        }
        handler.setBatchTaskId('task-ok')
        handler.status = TaskStatus.RUNNING

        when:
        def completed = handler.checkIfCompleted()

        then:
        completed
        capturedExitStatus == 0
        capturedError == null
    }

    def 'should prefer the scheduler API exit code over the exit file when both are available'() {
        given:
        Throwable capturedError = null
        Integer capturedExitStatus = null
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getConfig() >> Mock(TaskConfig)
            lazyName() >> 'test_task'
            setExitStatus(_) >> { args -> capturedExitStatus = args[0] }
            getExitStatus() >> { capturedExitStatus }
            setError(_) >> { args -> capturedError = args[0] }
            setStdout(_) >> {}
            setStderr(_) >> {}
        }
        def taskState = new TaskV1b1()
            .status(SchedTaskStatus.FAILED)
            .exitCode(137)
        def describeResponse = new GetTaskResponseV1b1().task(taskState)
        def client = Mock(SchedClient) {
            getTask(_) >> describeResponse
            getTaskLogs(_) >> null
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> client
            getRunResourceLabels() >> [:]
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            readExitFile() >> 2
        }
        handler.setBatchTaskId('task-api')
        handler.status = TaskStatus.RUNNING

        when:
        def completed = handler.checkIfCompleted()

        then:
        completed
        // the scheduler API value (137) takes precedence over the .exitcode file (2)
        capturedExitStatus == 137
        capturedError == null
        // the exit file is not even read when the scheduler API reports a code
        0 * handler.readExitFile()
    }

    def 'should fall back to the exit file when the scheduler API reports no exit code'() {
        given:
        Throwable capturedError = null
        Integer capturedExitStatus = null
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getConfig() >> Mock(TaskConfig)
            lazyName() >> 'test_task'
            setExitStatus(_) >> { args -> capturedExitStatus = args[0] }
            getExitStatus() >> { capturedExitStatus }
            setError(_) >> { args -> capturedError = args[0] }
            setStdout(_) >> {}
            setStderr(_) >> {}
        }
        def taskState = new TaskV1b1()
            .status(SchedTaskStatus.SUCCEEDED)
        def describeResponse = new GetTaskResponseV1b1().task(taskState)
        def client = Mock(SchedClient) {
            getTask(_) >> describeResponse
            getTaskLogs(_) >> null
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> client
            getRunResourceLabels() >> [:]
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            readExitFile() >> 5
        }
        handler.setBatchTaskId('task-file')
        handler.status = TaskStatus.RUNNING

        when:
        def completed = handler.checkIfCompleted()

        then:
        completed
        // the scheduler API reported no exit code, so the .exitcode file (5) is used
        capturedExitStatus == 5
        capturedError == null
    }

    def 'should set index and hash on submitted task'() {
        given:
        TaskSubmissionV1b1 capturedTask = null
        def batchSubmitter = Mock(SeqeraBatchSubmitter) {
            submit(_, _) >> { handler, task -> capturedTask = task }
        }
        def seqeraConfig = Mock(ExecutorOpts) {
            getMachine() >> null
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getBatchSubmitter() >> batchSubmitter
            getSeqeraConfig() >> seqeraConfig
            getRunResourceLabels() >> [:]
        }
        def taskConfig = Mock(TaskConfig) {
            getCpus() >> 1
            getMemory() >> null
            getAccelerator() >> null
            getDisk() >> null
        }
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getConfig() >> taskConfig
            getContainer() >> 'ubuntu:latest'
            getContainerPlatform() >> null
            lazyName() >> 'test_task'
            getId() >> TaskId.of(42)
            getHash() >> HashCode.fromString('abcd1234')
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            fusionEnabled() >> true
            fusionSubmitCli() >> ['bash', '-c', 'echo hello']
            fusionLauncher() >> Mock(nextflow.fusion.FusionScriptLauncher) {
                fusionEnv() >> [:]
            }
        }

        when:
        handler.submit()

        then:
        1 * executor.ensureRunCreated()
        capturedTask != null
        capturedTask.getNextflow() != null
        capturedTask.getNextflow().getTaskId() == 42
        capturedTask.getNextflow().getHash() == 'abcd1234'
        capturedTask.getNextflow().getWorkDir() == '/work/ab/cd1234'
    }

    def 'should handle null task id and hash'() {
        given:
        TaskSubmissionV1b1 capturedTask = null
        def batchSubmitter = Mock(SeqeraBatchSubmitter) {
            submit(_, _) >> { handler, task -> capturedTask = task }
        }
        def seqeraConfig = Mock(ExecutorOpts) {
            getMachine() >> null
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getBatchSubmitter() >> batchSubmitter
            getSeqeraConfig() >> seqeraConfig
            getRunResourceLabels() >> [:]
        }
        def taskConfig = Mock(TaskConfig) {
            getCpus() >> 1
            getMemory() >> null
            getAccelerator() >> null
            getDisk() >> null
        }
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getConfig() >> taskConfig
            getContainer() >> 'ubuntu:latest'
            getContainerPlatform() >> null
            lazyName() >> 'test_task'
            getId() >> null
            getHash() >> null
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            fusionEnabled() >> true
            fusionSubmitCli() >> ['bash', '-c', 'echo hello']
            fusionLauncher() >> Mock(nextflow.fusion.FusionScriptLauncher) {
                fusionEnv() >> [:]
            }
        }

        when:
        handler.submit()

        then:
        capturedTask != null
        capturedTask.getNextflow() != null
        capturedTask.getNextflow().getTaskId() == null
        capturedTask.getNextflow().getHash() == null
        capturedTask.getNextflow().getWorkDir() == '/work/ab/cd1234'
    }

    def 'should return only fusion env when no config environment'() {
        given:
        def seqeraConfig = Mock(ExecutorOpts) {
            getTaskEnvironment() >> null
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getSeqeraConfig() >> seqeraConfig
            getRunResourceLabels() >> [:]
        }
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getConfig() >> Mock(TaskConfig)
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            fusionLauncher() >> Mock(nextflow.fusion.FusionScriptLauncher) {
                fusionEnv() >> [FUSION_KEY: 'fusion_val']
            }
        }

        when:
        def result = handler.getTaskEnvironment()

        then:
        result == [FUSION_KEY: 'fusion_val']
    }

    def 'should merge config environment with fusion env'() {
        given:
        def seqeraConfig = Mock(ExecutorOpts) {
            getTaskEnvironment() >> [MY_VAR: 'my_val', OTHER: 'other_val']
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getSeqeraConfig() >> seqeraConfig
            getRunResourceLabels() >> [:]
        }
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getConfig() >> Mock(TaskConfig)
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            fusionLauncher() >> Mock(nextflow.fusion.FusionScriptLauncher) {
                fusionEnv() >> [FUSION_KEY: 'fusion_val']
            }
        }

        when:
        def result = handler.getTaskEnvironment()

        then:
        result == [MY_VAR: 'my_val', OTHER: 'other_val', FUSION_KEY: 'fusion_val']
    }

    def 'should give fusion env precedence over config environment'() {
        given:
        def seqeraConfig = Mock(ExecutorOpts) {
            getTaskEnvironment() >> [SHARED_KEY: 'config_val', MY_VAR: 'my_val']
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getSeqeraConfig() >> seqeraConfig
            getRunResourceLabels() >> [:]
        }
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getConfig() >> Mock(TaskConfig)
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            fusionLauncher() >> Mock(nextflow.fusion.FusionScriptLauncher) {
                fusionEnv() >> [SHARED_KEY: 'fusion_val']
            }
        }

        when:
        def result = handler.getTaskEnvironment()

        then:
        result == [MY_VAR: 'my_val', SHARED_KEY: 'fusion_val']
    }

    def 'should return null for getResourceAllocation when cachedTask is null'() {
        given:
        def handler = createHandler()

        expect:
        handler.getResourceAllocation() == null
    }

    def 'should return allocated resources from last task attempt'() {
        given:
        def handler = createHandler()
        def resources = new ResourcesV1b1()
            .cpus(2d)
            .memoryMiB(4096)
            .accelerator(new AcceleratorV1b1().count(1).type(AcceleratorTypeV1b1.GPU).name('nvidia-l4').cuda('12.2'))
            .maxDurationSecs(3600)
        def attempt = new TaskAttemptV1b1()
            .index(1)
            .nativeId('task-1')
            .status(SchedTaskStatus.SUCCEEDED)
            .resources(resources)
        handler.cachedTask = new TaskV1b1().attempts([attempt])

        when:
        def result = handler.getResourceAllocation()

        then:
        result != null
        result == [
            cpuShares: 2048, memoryMiB: 4096,
            acceleratorCount: 1, acceleratorType: 'GPU', acceleratorName: 'nvidia-l4', acceleratorCuda: '12.2',
            time: '3600s'
        ]
    }

    def 'should use last attempt resources when multiple attempts exist'() {
        given:
        def handler = createHandler()
        def resources1 = new ResourcesV1b1().cpus(1d).memoryMiB(2048)
        def resources2 = new ResourcesV1b1().cpus(4d).memoryMiB(8192)
        def attempt1 = new TaskAttemptV1b1().index(1).nativeId('task-1').status(SchedTaskStatus.FAILED).resources(resources1)
        def attempt2 = new TaskAttemptV1b1().index(2).nativeId('task-2').status(SchedTaskStatus.SUCCEEDED).resources(resources2)
        handler.cachedTask = new TaskV1b1().attempts([attempt1, attempt2])

        when:
        def result = handler.getResourceAllocation()

        then:
        result.cpuShares == 4096
        result.memoryMiB == 8192
    }

    def 'should fallback to the task allocation when no attempts'() {
        given:
        def handler = createHandler()
        def resources = new ResourcesV1b1().cpus(1d).memoryMiB(2048).maxDurationSecs(3600)
        handler.cachedTask = new TaskV1b1()
            .attempts([])
            .allocation(resources)

        when:
        def result = handler.getResourceAllocation()

        then:
        result.cpuShares == 1024
        result.memoryMiB == 2048
        result.time == '3600s'
    }

    def 'should fallback to the task allocation when last attempt has no resources'() {
        given:
        def handler = createHandler()
        def attempt = new TaskAttemptV1b1().index(1).nativeId('task-1').status(SchedTaskStatus.SUCCEEDED)
        def resources = new ResourcesV1b1().cpus(0.5d).memoryMiB(1024)
        handler.cachedTask = new TaskV1b1()
            .attempts([attempt])
            .allocation(resources)

        when:
        def result = handler.getResourceAllocation()

        then:
        result.cpuShares == 512
        result.memoryMiB == 1024
    }

    def 'should return granted time from the task allocation'() {
        given:
        def handler = createHandler()
        handler.cachedTask = new TaskV1b1()
            .allocation(new ResourcesV1b1().maxDurationSecs(7200))

        expect:
        handler.getGrantedTime() == Duration.of('2h').toMillis()
    }

    def 'should fallback to config time when cachedTask is null'() {
        given:
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getConfig() >> Mock(TaskConfig) { getTime() >> Duration.of('6h') }
        }
        def executor = Mock(SeqeraExecutor) { getClient() >> Mock(SchedClient); getRunResourceLabels() >> [:] }
        def handler = new SeqeraTaskHandler(taskRun, executor)

        expect:
        handler.getGrantedTime() == Duration.of('6h').toMillis()
    }

    def 'should request memory only when the directive declares a usable figure: #scenario'() {
        given:
        def taskConfig = Mock(TaskConfig) { getMemory() >> memory }
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getConfig() >> taskConfig
            getProcessor() >> Mock(TaskProcessor) { getName() >> 'test_process' }
        }
        def executor = Mock(SeqeraExecutor) { getClient() >> Mock(SchedClient); getRunResourceLabels() >> [:] }
        def handler = new SeqeraTaskHandler(taskRun, executor)

        expect: 'an unusable figure leaves the axis unset, so the scheduler applies and reports its own default'
        handler.memoryMiB() == expected

        where:
        scenario                            | memory                     | expected
        'declared'                          | MemoryUnit.of('2 GB')      | 2048
        'absent'                            | null                       | null
        'exactly 1 MiB'                     | MemoryUnit.of('1 MB')      | 1
        // Exactly zero is the only invalid figure that can reach here: MemoryUnit(long) asserts
        // non-negative, and TaskConfig maps a falsy directive to null, so only the string form
        // survives -- its *string* is truthy
        'string-form zero, the only real 0' | MemoryUnit.of('0 GB')      | null
        // A positive sub-MiB directive truncates to 0 and is forwarded on purpose: normalising a
        // non-positive request is the scheduler's job, and restating it here would split one rule
        // across two codebases. nf-core/bwa/index computes `6.B * fasta.size()`, which lands here
        // for the small reference a test profile supplies
        'positive but sub-MiB'              | MemoryUnit.of(6) * 100_000 | 0
    }

    def 'submit should leave memoryMiB unset when the process declares no memory'() {
        given:
        TaskSubmissionV1b1 capturedTask = null
        def batchSubmitter = Mock(SeqeraBatchSubmitter) {
            submit(_, _) >> { args -> capturedTask = args[1] as TaskSubmissionV1b1 }
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getBatchSubmitter() >> batchSubmitter
            getSeqeraConfig() >> Mock(ExecutorOpts) { getMachine() >> null }
            getRunResourceLabels() >> [:]
        }
        def taskConfig = Mock(TaskConfig) {
            getCpus() >> 2
            getMemory() >> null
            getAccelerator() >> null
            getDisk() >> null
        }
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getConfig() >> taskConfig
            getContainer() >> 'ubuntu:latest'
            getContainerPlatform() >> null
            lazyName() >> 'test_task'
            getId() >> TaskId.of(1)
            getHash() >> HashCode.fromString('abcd1234')
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            fusionEnabled() >> true
            fusionSubmitCli() >> ['bash', '-c', 'echo hello']
            fusionLauncher() >> Mock(nextflow.fusion.FusionScriptLauncher) { fusionEnv() >> [:] }
        }

        when:
        handler.submit()

        then: 'the axis reaches the scheduler absent, not as a fabricated figure'
        capturedTask != null
        capturedTask.getResources().getMemoryMiB() == null
        capturedTask.getResources().getCpus() == 2d
    }

    def 'submit should forward the accelerator cuda release'() {
        given:
        TaskSubmissionV1b1 capturedTask = null
        def batchSubmitter = Mock(SeqeraBatchSubmitter) {
            submit(_, _) >> { args -> capturedTask = args[1] as TaskSubmissionV1b1 }
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getBatchSubmitter() >> batchSubmitter
            getSeqeraConfig() >> Mock(ExecutorOpts) { getMachine() >> null }
            getRunResourceLabels() >> [:]
        }
        def taskConfig = Mock(TaskConfig) {
            getCpus() >> 1
            getMemory() >> null
            getAccelerator() >> new AcceleratorResource([request: 1, type: 'nvidia-l4', cuda: '12.2'])
            getDisk() >> null
            getTime() >> Duration.of('4h')
        }
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getConfig() >> taskConfig
            getContainer() >> 'ubuntu:latest'
            getContainerPlatform() >> null
            lazyName() >> 'test_task'
            getId() >> TaskId.of(1)
            getHash() >> HashCode.fromString('abcd1234')
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            fusionEnabled() >> true
            fusionSubmitCli() >> ['bash', '-c', 'echo hello']
            fusionLauncher() >> Mock(nextflow.fusion.FusionScriptLauncher) { fusionEnv() >> [:] }
        }

        when:
        handler.submit()

        then:
        def accelerator = capturedTask.getResources().getAccelerator()
        accelerator.count == 1
        accelerator.type == AcceleratorTypeV1b1.GPU
        accelerator.name == 'nvidia-l4'
        accelerator.cuda == '12.2'
        capturedTask.getResources().getMaxDurationSecs() == 14400
    }

    def 'should forward the time directive in whole seconds, rounded up: #time'() {
        given:
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getConfig() >> Mock(TaskConfig) { getTime() >> time }
        }
        def handler = new SeqeraTaskHandler(taskRun, Mock(SeqeraExecutor) { getClient() >> Mock(SchedClient) })

        expect:
        handler.maxDurationSecs() == expected

        where:
        time                     || expected
        Duration.of('4h')        || 14400
        Duration.of('1h 30m')    || 5400
        Duration.of('500ms')     || 1
        Duration.of('0s')        || null
        null                     || null
    }

    def 'should build resource limits from task config'() {
        given:
        def taskConfig = Mock(TaskConfig) {
            getResourceLimit('memory') >> MemoryUnit.of('2 GB')
            getResourceLimit('cpus') >> 4
        }
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getConfig() >> taskConfig
        }
        def executor = Mock(SeqeraExecutor) { getClient() >> Mock(SchedClient); getRunResourceLabels() >> [:] }
        def handler = new SeqeraTaskHandler(taskRun, executor)

        when:
        def result = handler.toResourceLimits()

        then:
        result != null
        result.memoryMiB == 2048
        result.cpus == 4d
    }

    def 'should build resource limits with only memory'() {
        given:
        def taskConfig = Mock(TaskConfig) {
            getResourceLimit('memory') >> MemoryUnit.of('800 MB')
            getResourceLimit('cpus') >> null
        }
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getConfig() >> taskConfig
        }
        def executor = Mock(SeqeraExecutor) { getClient() >> Mock(SchedClient); getRunResourceLabels() >> [:] }
        def handler = new SeqeraTaskHandler(taskRun, executor)

        when:
        def result = handler.toResourceLimits()

        then:
        result != null
        result.memoryMiB == 800
        result.cpus == null
    }

    def 'should return null resource limits when no limits defined'() {
        given:
        def taskConfig = Mock(TaskConfig) {
            getResourceLimit('memory') >> null
            getResourceLimit('cpus') >> null
        }
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getConfig() >> taskConfig
        }
        def executor = Mock(SeqeraExecutor) { getClient() >> Mock(SchedClient); getRunResourceLabels() >> [:] }
        def handler = new SeqeraTaskHandler(taskRun, executor)

        when:
        def result = handler.toResourceLimits()

        then:
        result == null
    }

    def 'should include resource limits in submitted task'() {
        given:
        TaskSubmissionV1b1 capturedTask = null
        def batchSubmitter = Mock(SeqeraBatchSubmitter) {
            submit(_, _) >> { handler, task -> capturedTask = task }
        }
        def seqeraConfig = Mock(ExecutorOpts) {
            getMachine() >> null
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getBatchSubmitter() >> batchSubmitter
            getSeqeraConfig() >> seqeraConfig
            getRunResourceLabels() >> [:]
        }
        def taskConfig = Mock(TaskConfig) {
            getCpus() >> 1
            getMemory() >> null
            getAccelerator() >> null
            getDisk() >> null
            getResourceLimit('memory') >> MemoryUnit.of('2 GB')
            getResourceLimit('cpus') >> null
        }
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getConfig() >> taskConfig
            getContainer() >> 'ubuntu:latest'
            getContainerPlatform() >> null
            lazyName() >> 'test_task'
            getId() >> TaskId.of(1)
            getHash() >> HashCode.fromString('abcd1234')
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            fusionEnabled() >> true
            fusionSubmitCli() >> ['bash', '-c', 'echo hello']
            fusionLauncher() >> Mock(nextflow.fusion.FusionScriptLauncher) {
                fusionEnv() >> [:]
            }
        }

        when:
        handler.submit()

        then:
        capturedTask != null
        capturedTask.getResources().getLimits() != null
        capturedTask.getResources().getLimits().memoryMiB == 2048
        capturedTask.getResources().getLimits().cpus == null
    }

    def 'submit attaches labels containing only the per-task delta'() {
        given:
        TaskSubmissionV1b1 captured = null
        def batchSubmitter = Mock(SeqeraBatchSubmitter) {
            submit(_, _) >> { args -> captured = args[1] as TaskSubmissionV1b1 }
        }
        def taskConfig = Mock(TaskConfig) {
            getCpus() >> 2
            getMemory() >> MemoryUnit.of('1 GB')
            getAccelerator() >> null
            getResourceLabels() >> [team: 'a', region: 'us-east-1']
            getResourceLimit('memory') >> null
            getResourceLimit('cpus') >> null
            getDisk() >> null
        }
        def taskRun = Mock(TaskRun) {
            getConfig() >> taskConfig
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getContainer() >> 'docker.io/library/alpine:3'
            getContainerPlatform() >> 'linux/amd64'
            getId() >> TaskId.of(1)
            getHash() >> HashCode.fromInt(1)
            lazyName() >> 'sample_task'
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getBatchSubmitter() >> batchSubmitter
            getSeqeraConfig() >> Mock(ExecutorOpts) {
                getMachine() >> null
                getTaskEnvironment() >> [:]
            }
            getRunResourceLabels() >> [team: 'a']
            ensureRunCreated() >> {}
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            fusionEnabled() >> true
            fusionLauncher() >> Mock(nextflow.fusion.FusionScriptLauncher) {
                fusionEnv() >> [:]
            }
            fusionSubmitCli() >> ['/bin/sh', '-c', 'true']
        }

        when:
        handler.submit()

        then:
        captured != null
        captured.getLabels() == [region: 'us-east-1']
    }

    def 'submit sends the snapshot setting even when snapshots are off'() {
        given:
        TaskSubmissionV1b1 captured = null
        def batchSubmitter = Mock(SeqeraBatchSubmitter) {
            submit(_, _) >> { args -> captured = args[1] as TaskSubmissionV1b1 }
        }
        def taskConfig = Mock(TaskConfig) {
            getCpus() >> 2
            getMemory() >> MemoryUnit.of('1 GB')
            getAccelerator() >> null
            getResourceLabels() >> [team: 'a', region: 'us-east-1']
            getResourceLimit('memory') >> null
            getResourceLimit('cpus') >> null
            getDisk() >> null
        }
        def taskRun = Mock(TaskRun) {
            getConfig() >> taskConfig
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getContainer() >> 'docker.io/library/alpine:3'
            getContainerPlatform() >> 'linux/amd64'
            getId() >> TaskId.of(1)
            getHash() >> HashCode.fromInt(1)
            lazyName() >> 'sample_task'
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getBatchSubmitter() >> batchSubmitter
            getSeqeraConfig() >> Mock(ExecutorOpts) {
                getMachine() >> null
                getTaskEnvironment() >> [:]
            }
            getRunResourceLabels() >> [team: 'a']
            ensureRunCreated() >> {}
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            fusionEnabled() >> true
            fusionLauncher() >> Mock(nextflow.fusion.FusionScriptLauncher) {
                fusionEnv() >> [:]
            }
            fusionSubmitCli() >> ['/bin/sh', '-c', 'true']
        }

        when:
        handler.submit()

        then:
        captured != null
        // a run created by the launcher may have snapshots on, so off must be sent explicitly
        captured.getFusion().getSnapshot() == false
    }

    def 'submit maps secret directive names to tower-<workflowId> references'() {
        given:
        TaskSubmissionV1b1 captured = null
        def batchSubmitter = Mock(SeqeraBatchSubmitter) {
            submit(_, _) >> { args -> captured = args[1] as TaskSubmissionV1b1 }
        }
        def taskConfig = Mock(TaskConfig) {
            getCpus() >> 1
            getMemory() >> MemoryUnit.of('1 GB')
            getAccelerator() >> null
            getResourceLabels() >> [:]
            getResourceLimit('memory') >> null
            getResourceLimit('cpus') >> null
            getDisk() >> null
            getSecret() >> ['DB_PWD', 'API_KEY']
        }
        def taskRun = Mock(TaskRun) {
            getConfig() >> taskConfig
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getContainer() >> 'docker.io/library/alpine:3'
            getContainerPlatform() >> 'linux/amd64'
            getId() >> TaskId.of(1)
            getHash() >> HashCode.fromInt(1)
            lazyName() >> 'sample_task'
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getBatchSubmitter() >> batchSubmitter
            getSeqeraConfig() >> Mock(ExecutorOpts) {
                getMachine() >> null
                getTaskEnvironment() >> [:]
            }
            getRunResourceLabels() >> [:]
            getWorkflowId() >> 'wf123'
            ensureRunCreated() >> {}
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            fusionEnabled() >> true
            fusionLauncher() >> Mock(nextflow.fusion.FusionScriptLauncher) {
                fusionEnv() >> [:]
            }
            fusionSubmitCli() >> ['/bin/sh', '-c', 'true']
        }

        when:
        handler.submit()

        then: 'each secret name maps to its cloud-store reference; no value is present'
        captured != null
        captured.getSecrets() == [DB_PWD: 'tower-wf123/DB_PWD', API_KEY: 'tower-wf123/API_KEY']
    }

    def 'submit sets no secrets when the secret directive is empty'() {
        given:
        TaskSubmissionV1b1 captured = null
        def batchSubmitter = Mock(SeqeraBatchSubmitter) {
            submit(_, _) >> { args -> captured = args[1] as TaskSubmissionV1b1 }
        }
        def taskConfig = Mock(TaskConfig) {
            getCpus() >> 1
            getMemory() >> MemoryUnit.of('1 GB')
            getAccelerator() >> null
            getResourceLabels() >> [:]
            getResourceLimit('memory') >> null
            getResourceLimit('cpus') >> null
            getDisk() >> null
            getSecret() >> []
        }
        def taskRun = Mock(TaskRun) {
            getConfig() >> taskConfig
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getContainer() >> 'docker.io/library/alpine:3'
            getContainerPlatform() >> 'linux/amd64'
            getId() >> TaskId.of(1)
            getHash() >> HashCode.fromInt(1)
            lazyName() >> 'sample_task'
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getBatchSubmitter() >> batchSubmitter
            getSeqeraConfig() >> Mock(ExecutorOpts) {
                getMachine() >> null
                getTaskEnvironment() >> [:]
            }
            getRunResourceLabels() >> [:]
            getWorkflowId() >> 'wf123'
            ensureRunCreated() >> {}
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            fusionEnabled() >> true
            fusionLauncher() >> Mock(nextflow.fusion.FusionScriptLauncher) {
                fusionEnv() >> [:]
            }
            fusionSubmitCli() >> ['/bin/sh', '-c', 'true']
        }

        when:
        handler.submit()

        then:
        captured != null
        captured.getSecrets() == null
    }

    def 'submit overlays seqera hints onto config-scope scheduling'() {
        given:
        TaskSubmissionV1b1 captured = null
        def handler = createSubmitHandler(
            hints: hints,
            scheduling: new SchedulingOpts([provisioning: 'ondemand']),
            onSubmit: { captured = it },
        )

        when:
        handler.submit()
        then:
        captured.getScheduling()?.getProvisioning() == expected

        where:
        hints                                                   | expected
        ['seqera/scheduling.provisioning': 'spotFirst']         | ProvisioningV1b1.SPOT_FIRST
        ['scheduling.provisioning': 'spotFirst']                | ProvisioningV1b1.SPOT_FIRST
        ['awsbatch/consumableResources': 'license-a=1']         | ProvisioningV1b1.ON_DEMAND
    }

    def 'submit fails on unknown seqera/-prefixed hint'() {
        given:
        def handler = createSubmitHandler(hints: ['seqera/scheduling.bogus': 'x'])

        when:
        handler.submit()
        then:
        def e = thrown(IllegalArgumentException)
        e.message.contains('seqera/scheduling.bogus')
    }

    def 'submit sets scheduling.predictionModel from the scheduling.predictionModel hint'() {
        given:
        TaskSubmissionV1b1 captured = null
        def handler = createSubmitHandler(
            hints: hints,
            onSubmit: { captured = it },
        )

        when:
        handler.submit()
        then:
        captured.getScheduling()?.getPredictionModel() == expected

        where:
        hints                                | expected
        ['seqera/scheduling.predictionModel': 'none']   | PredictionModelV1b1.NONE
        ['seqera/scheduling.predictionModel': 'qr/v3']  | PredictionModelV1b1.QR_V3
        ['scheduling.predictionModel': 'qr/v3']         | PredictionModelV1b1.QR_V3
        [:]                                             | null
    }

    def 'submit disables the prediction model when the process references task.memory'() {
        given:
        TaskSubmissionV1b1 captured = null
        def handler = createSubmitHandler(
            predictionModel: 'qr/v3',
            memoryReferenced: true,
            onSubmit: { captured = it },
        )

        when:
        handler.submit()
        then:
        captured.getScheduling()?.getPredictionModel() == PredictionModelV1b1.NONE
    }

    def 'submit keeps the run-level prediction model when the process does not reference task.memory'() {
        given:
        TaskSubmissionV1b1 captured = null
        def handler = createSubmitHandler(
            predictionModel: 'qr/v3',
            memoryReferenced: false,
            onSubmit: { captured = it },
        )

        when:
        handler.submit()
        then:
        captured.getScheduling()?.getPredictionModel() == null
    }

    @Unroll
    def 'submit does not disable the prediction model when the run-level model is #runModel'() {
        given:
        TaskSubmissionV1b1 captured = null
        def handler = createSubmitHandler(
            predictionModel: runModel,
            memoryReferenced: true,
            onSubmit: { captured = it },
        )

        when:
        handler.submit()
        then:
        captured.getScheduling()?.getPredictionModel() == null

        where:
        runModel << [null, '', 'none']
    }

    def 'submit disables the prediction model inherited by the run from the compute environment'() {
        given:
        TaskSubmissionV1b1 captured = null
        def handler = createSubmitHandler(
            // no model in the Nextflow config, the scheduler resolved the compute environment one
            predictionModel: null,
            runPredictionModel: 'qr/v3',
            memoryReferenced: true,
            onSubmit: { captured = it },
        )

        when:
        handler.submit()
        then:
        captured.getScheduling()?.getPredictionModel() == PredictionModelV1b1.NONE
    }

    def 'submit lets an explicit scheduling.predictionModel hint win over the task.memory check'() {
        given:
        TaskSubmissionV1b1 captured = null
        def handler = createSubmitHandler(
            predictionModel: 'qr/v3',
            memoryReferenced: true,
            hints: ['seqera/scheduling.predictionModel': 'qr/v3'],
            onSubmit: { captured = it },
        )

        when:
        handler.submit()
        then:
        captured.getScheduling()?.getPredictionModel() == PredictionModelV1b1.QR_V3
    }

    private SeqeraTaskHandler createSubmitHandler(Map args) {
        final hints = args.hints as Map<String,Object> ?: [:]
        final baseScheduling = args.scheduling as SchedulingOpts ?: new SchedulingOpts([predictionModel: args.predictionModel as String])
        final Closure onSubmit = args.onSubmit as Closure ?: {}
        final memoryReferenced = args.memoryReferenced as boolean

        def taskConfig = Mock(TaskConfig) {
            getCpus() >> 1
            getResourceLabels() >> [:]
            getResourceLimit(_) >> null
            getHints() >> hints
        }
        def taskRun = Mock(TaskRun) {
            getConfig() >> taskConfig
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getContainer() >> 'ubuntu:latest'
            getId() >> TaskId.of(1)
            getHash() >> HashCode.fromInt(1)
            isDirectiveReferenced('memory') >> memoryReferenced
            lazyName() >> 'sample_task'
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getBatchSubmitter() >> Mock(SeqeraBatchSubmitter) {
                submit(_, _) >> { a -> onSubmit.call(a[1] as TaskSubmissionV1b1) }
            }
            getSeqeraConfig() >> Mock(ExecutorOpts) {
                getScheduling() >> baseScheduling
            }
            getRunPredictionModel() >> (args.containsKey('runPredictionModel') ? args.runPredictionModel : args.predictionModel)
            getRunResourceLabels() >> [:]
        }
        return Spy(new SeqeraTaskHandler(taskRun, executor)) {
            fusionEnabled() >> true
            fusionSubmitCli() >> ['/bin/sh', '-c', 'true']
            fusionLauncher() >> Mock(nextflow.fusion.FusionScriptLauncher) {
                fusionEnv() >> [:]
            }
        }
    }

    def 'submit leaves labels unset when the task declares no labels of its own'() {
        given:
        TaskSubmissionV1b1 captured = null
        def batchSubmitter = Mock(SeqeraBatchSubmitter) {
            submit(_, _) >> { args -> captured = args[1] as TaskSubmissionV1b1 }
        }
        def autoLabels = ['nextflow.io/runName': 'crazy_darwin', 'nextflow.io/resume': 'false']
        // a real task config, so that the runtime merge of the auto labels is exercised
        def taskConfig = new TaskConfig([cpus: 2, memory: '1 GB'])
        taskConfig.setAutoResourceLabels(autoLabels)
        and:
        // the merge must have happened, otherwise the empty delta below would prove nothing
        assert taskConfig.getResourceLabels() == autoLabels
        and:
        def taskRun = Mock(TaskRun) {
            getConfig() >> taskConfig
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getContainer() >> 'docker.io/library/alpine:3'
            getContainerPlatform() >> 'linux/amd64'
            getId() >> TaskId.of(1)
            getHash() >> HashCode.fromInt(1)
            lazyName() >> 'sample_task'
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getBatchSubmitter() >> batchSubmitter
            getSeqeraConfig() >> Mock(ExecutorOpts) {
                getMachine() >> null
                getTaskEnvironment() >> [:]
            }
            // the run baseline holds the very same auto labels -- see
            // SeqeraExecutor#computeRunResourceLabels
            getRunResourceLabels() >> autoLabels
            ensureRunCreated() >> {}
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            fusionEnabled() >> true
            fusionLauncher() >> Mock(nextflow.fusion.FusionScriptLauncher) {
                fusionEnv() >> [:]
            }
            fusionSubmitCli() >> ['/bin/sh', '-c', 'true']
        }

        when:
        handler.submit()

        then: 'the auto labels are attached to the run, therefore not re-sent with every task'
        captured != null
        captured.getLabels() == null
    }

    def 'submit sends the task labels missing from the run baseline'() {
        given:
        TaskSubmissionV1b1 captured = null
        def batchSubmitter = Mock(SeqeraBatchSubmitter) {
            submit(_, _) >> { args -> captured = args[1] as TaskSubmissionV1b1 }
        }
        // a real task config, so that the runtime merge of the auto labels is exercised
        def taskConfig = new TaskConfig([cpus: 2, memory: '1 GB', resourceLabels: [team: 'genomics']])
        taskConfig.setAutoResourceLabels(['nextflow.io/runName': 'crazy_darwin', 'nextflow.io/resume': 'false'])
        def taskRun = Mock(TaskRun) {
            getConfig() >> taskConfig
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getContainer() >> 'docker.io/library/alpine:3'
            getContainerPlatform() >> 'linux/amd64'
            getId() >> TaskId.of(1)
            getHash() >> HashCode.fromInt(1)
            lazyName() >> 'sample_task'
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getBatchSubmitter() >> batchSubmitter
            getSeqeraConfig() >> Mock(ExecutorOpts) {
                getMachine() >> null
                getTaskEnvironment() >> [:]
            }
            // the run baseline only holds part of the labels carried by the task
            getRunResourceLabels() >> ['nextflow.io/runName': 'crazy_darwin']
            ensureRunCreated() >> {}
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            fusionEnabled() >> true
            fusionLauncher() >> Mock(nextflow.fusion.FusionScriptLauncher) {
                fusionEnv() >> [:]
            }
            fusionSubmitCli() >> ['/bin/sh', '-c', 'true']
        }

        when:
        handler.submit()

        then: 'only the delta against the run baseline is sent'
        captured != null
        captured.getLabels() == ['nextflow.io/resume': 'false', team: 'genomics']
    }

    def 'submit leaves labels unset when the task labels equal the run baseline'() {
        given:
        TaskSubmissionV1b1 captured = null
        def batchSubmitter = Mock(SeqeraBatchSubmitter) {
            submit(_, _) >> { args -> captured = args[1] as TaskSubmissionV1b1 }
        }
        def taskConfig = Mock(TaskConfig) {
            getCpus() >> 2
            getMemory() >> MemoryUnit.of('1 GB')
            getAccelerator() >> null
            getResourceLabels() >> [team: 'a']
            getResourceLimit('memory') >> null
            getResourceLimit('cpus') >> null
            getDisk() >> null
        }
        def taskRun = Mock(TaskRun) {
            getConfig() >> taskConfig
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getContainer() >> 'docker.io/library/alpine:3'
            getContainerPlatform() >> 'linux/amd64'
            getId() >> TaskId.of(1)
            getHash() >> HashCode.fromInt(1)
            lazyName() >> 'sample_task'
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getBatchSubmitter() >> batchSubmitter
            getSeqeraConfig() >> Mock(ExecutorOpts) {
                getMachine() >> null
                getTaskEnvironment() >> [:]
            }
            getRunResourceLabels() >> [team: 'a']
            ensureRunCreated() >> {}
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            fusionEnabled() >> true
            fusionLauncher() >> Mock(nextflow.fusion.FusionScriptLauncher) {
                fusionEnv() >> [:]
            }
            fusionSubmitCli() >> ['/bin/sh', '-c', 'true']
        }

        when:
        handler.submit()

        then:
        captured != null
        captured.getLabels() == null
    }

    /**
     * Creates a test handler with minimal mocked dependencies
     */
    private SeqeraTaskHandler createHandler() {
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getConfig() >> Mock(TaskConfig)
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getRunResourceLabels() >> [:]
        }
        return new SeqeraTaskHandler(taskRun, executor)
    }

    @Unroll
    def 'should validate max spot attempts' () {
        given:
        Global.config = [fusion: [enabled: true, snapshots: SNAPSHOTS]]
        def executor = Mock(SeqeraExecutor) { getClient() >> Mock(SchedClient); isFusionEnabled() >> true }
        def proc = Mock(TaskProcessor) { getExecutor() >> executor }
        def task = Mock(TaskRun) { getWorkDir() >> Paths.get('/work/ab/cd1234'); getProcessor() >> proc }
        def handler = new SeqeraTaskHandler(task, executor)

        expect:
        handler.maxSpotAttempts(ATTEMPTS != null ? new SchedulingOpts([maxSpotAttempts: ATTEMPTS]) : null, SNAPSHOTS) == EXPECTED

        cleanup:
        Global.config = null

        where:
        ATTEMPTS    | SNAPSHOTS | EXPECTED
        null        | false     | 0
        0           | false     | 0
        2           | false     | 2
        and:
        null        | true      | FusionConfig.DEFAULT_SNAPSHOT_MAX_SPOT_ATTEMPTS
        0           | true      | FusionConfig.DEFAULT_SNAPSHOT_MAX_SPOT_ATTEMPTS
        2           | true      | 2
    }

    @Unroll
    def 'should map the task fusion settings' () {
        expect:
        SeqeraTaskHandler.toFusion(ENABLED).getSnapshot() == ENABLED

        where:
        ENABLED << [false, true]
    }

    def 'should reject negative max spot attempts' () {
        given:
        Global.config = [fusion: [enabled: true, snapshots: true]]
        def executor = Mock(SeqeraExecutor) { getClient() >> Mock(SchedClient); isFusionEnabled() >> true }
        def proc = Mock(TaskProcessor) { getExecutor() >> executor }
        def task = Mock(TaskRun) { getWorkDir() >> Paths.get('/work/ab/cd1234'); getProcessor() >> proc }
        def handler = new SeqeraTaskHandler(task, executor)

        when:
        handler.maxSpotAttempts(new SchedulingOpts([maxSpotAttempts: -1]), true)

        then:
        def e = thrown(IllegalArgumentException)
        e.message.contains('maxSpotAttempts')
        e.message.contains('-1')

        cleanup:
        Global.config = null
    }

    /**
     * Creates a test handler with an error set on the task
     */
    private SeqeraTaskHandler createHandlerWithError(Throwable error) {
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getConfig() >> Mock(TaskConfig)
            getError() >> error
        }
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getRunResourceLabels() >> [:]
        }
        return new SeqeraTaskHandler(taskRun, executor)
    }

    /**
     * Creates a test handler with mocks sufficient for getTraceRecord()
     */
    private SeqeraTaskHandler createHandlerForTraceTest(String provider=null) {
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getName() >> 'seqera'
            getSeqeraConfig() >> new ExecutorOpts(endpoint: 'https://sched.example.com', backend: [type: provider])
            getRunResourceLabels() >> [:]
        }
        def processor = Mock(TaskProcessor) {
            getName() >> 'test_process'
            getExecutor() >> executor
        }
        def taskConfig = new TaskConfig(attempt: 1, cpus: 1)
        def taskRun = Mock(TaskRun) {
            getId() >> TaskId.of(1)
            getHashLog() >> 'ab/cd1234'
            getName() >> 'test_task'
            getExitStatus() >> 0
            getProcessor() >> processor
            getConfig() >> taskConfig
            getContainer() >> 'ubuntu:latest'
            getTraceScript() >> 'echo hello'
            getScratch() >> null
            getWorkDirStr() >> '/work/ab/cd1234'
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getEnvironmentStr() >> ''
            containerMeta() >> null
        }
        return new SeqeraTaskHandler(taskRun, executor)
    }

    def 'should skip the task cancel when the run is terminated on abort'() {
        given:
        def client = Mock(SchedClient)
        def executor = Mock(SeqeraExecutor) {
            getClient() >> client
        }
        def handler = new SeqeraTaskHandler(Mock(TaskRun) { getWorkDir() >> Paths.get('/work/ab/cd') }, executor)
        handler.taskId = 'tsk-1'

        when:
        handler.killTask()

        then:
        1 * executor.terminateRunOnAbort() >> true
        0 * client.cancelTask(_)
    }

    def 'should cancel the task when the run is not terminated'() {
        given:
        def client = Mock(SchedClient)
        def executor = Mock(SeqeraExecutor) {
            getClient() >> client
        }
        def handler = new SeqeraTaskHandler(Mock(TaskRun) { getWorkDir() >> Paths.get('/work/ab/cd') }, executor)
        handler.taskId = 'tsk-1'

        when:
        handler.killTask()

        then:
        1 * executor.terminateRunOnAbort() >> false
        1 * client.cancelTask('tsk-1')
    }

    def 'should cancel the task one by one on abort in a joined run'() {
        given:
        def client = Mock(SchedClient)
        def executor = new SeqeraExecutor()
        executor.session = Mock(nextflow.Session) { isAborted() >> true }
        executor.@client = client
        executor.@runId = 'run-given'
        executor.@givenRun = true
        def handler = new SeqeraTaskHandler(Mock(TaskRun) { getWorkDir() >> Paths.get('/work/ab/cd') }, executor)
        handler.taskId = 'tsk-1'

        when:
        handler.killTask()

        then: 'the run is the launcher\'s, so the task is cancelled on its own'
        0 * client.terminateRun(_, _)
        1 * client.cancelTask('tsk-1')
    }

    def 'should cancel a task killed while its batch was being sent once it gets its id'() {
        given:
        def client = Mock(SchedClient)
        def executor = Mock(SeqeraExecutor) {
            getClient() >> client
            terminateRunOnAbort() >> false
        }
        def handler = new SeqeraTaskHandler(Mock(TaskRun) { getWorkDir() >> Paths.get('/work/ab/cd'); lazyName() >> 'foo' }, executor)

        when: 'killed before the scheduler returns the task id'
        handler.killTask()

        then:
        0 * client.cancelTask(_)

        when: 'the id is set'
        handler.setBatchTaskId('tsk-2')

        then:
        1 * client.cancelTask('tsk-2')
    }

    def 'should not cancel a task that was not killed when it gets its id'() {
        given:
        def client = Mock(SchedClient)
        def executor = Mock(SeqeraExecutor) {
            getClient() >> client
        }
        def handler = new SeqeraTaskHandler(Mock(TaskRun) { getWorkDir() >> Paths.get('/work/ab/cd'); lazyName() >> 'foo' }, executor)

        when:
        handler.setBatchTaskId('tsk-3')

        then:
        0 * client.cancelTask(_)
        0 * executor.terminateRunOnAbort()
    }

    def 'should submit the task environment without logging its values' () {
        given:
        TaskSubmissionV1b1 submitted = null
        def executor = Mock(SeqeraExecutor) {
            getClient() >> Mock(SchedClient)
            getBatchSubmitter() >> Mock(SeqeraBatchSubmitter) { submit(_, _) >> { handler, task -> submitted = task } }
            getSeqeraConfig() >> Mock(ExecutorOpts) { getTaskEnvironment() >> [MY_VAR: 'my-secret-value'] }
            getRunResourceLabels() >> [:]
        }
        def taskRun = Mock(TaskRun) {
            getWorkDir() >> Paths.get('/work/ab/cd1234')
            getWorkDirStr() >> '/work/ab/cd1234'
            getConfig() >> Mock(TaskConfig) { getCpus() >> 1 }
            getContainer() >> 'ubuntu:latest'
            lazyName() >> 'test_task'
            getId() >> TaskId.of(42)
            getHash() >> HashCode.fromString('abcd1234')
        }
        def handler = Spy(new SeqeraTaskHandler(taskRun, executor)) {
            fusionEnabled() >> true
            fusionSubmitCli() >> ['true']
            fusionLauncher() >> Mock(nextflow.fusion.FusionScriptLauncher) { fusionEnv() >> [FUSION_LICENSE_TOKEN: 'my-license-token'] }
        }

        when:
        handler.submit()
        then:
        submitted.getEnvironment() == [MY_VAR: 'my-secret-value', FUSION_LICENSE_TOKEN: 'my-license-token']
        and:
        capture.toString().contains('environment: [MY_VAR:my-****, FUSION_LICENSE_TOKEN:my-****]')
        !capture.toString().contains('my-secret-value')
        !capture.toString().contains('my-license-token')
    }
}
