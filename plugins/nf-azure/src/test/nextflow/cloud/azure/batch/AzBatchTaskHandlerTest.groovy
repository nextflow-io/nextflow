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

package nextflow.cloud.azure.batch

import com.azure.compute.batch.models.BatchJob
import com.azure.compute.batch.models.BatchTask
import com.azure.compute.batch.models.BatchTaskState
import com.azure.core.exception.HttpResponseException
import com.azure.core.http.HttpResponse
import com.azure.json.JsonProviders
import com.sun.jna.platform.unix.X11
import nextflow.processor.TaskStatus

import java.nio.file.Path

import nextflow.cloud.types.CloudMachineInfo
import nextflow.cloud.types.PriceModel
import nextflow.exception.ProcessException
import nextflow.exception.ProcessUnrecoverableException
import nextflow.executor.BashWrapperBuilder
import nextflow.executor.Executor
import nextflow.processor.TaskConfig
import nextflow.processor.TaskProcessor
import nextflow.processor.TaskRun
import nextflow.script.BaseScript
import nextflow.script.ProcessConfig
import spock.lang.Specification
/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class AzBatchTaskHandlerTest extends Specification {

    def createTaskRun() {
        Mock(TaskRun) {
            name >> 'foo'
            workDir >> Path.of('/work/dir')
            container >> 'ubuntu'
        }
    }

    def 'should validate config' () {
        given:
        def exec = Mock(AzBatchExecutor)

        when:
        def task = Mock(TaskRun) {
            name >> 'foo'
            workDir >> Path.of('/work/dir')
        }
        and:
        new AzBatchTaskHandler(task, exec)
        then:
        def e = thrown(ProcessUnrecoverableException)
        e.message.startsWith('No container image specified for process foo')

        when:
        task = createTaskRun()
        and:
        new AzBatchTaskHandler(task, exec)
        then:
        noExceptionThrown()
    }

    def 'should submit task'() {
        given:
        def azure = Mock(AzBatchService)
        def executor = Mock(AzBatchExecutor)
        def processor = Mock(TaskProcessor) {
            getExecutor() >> executor
        }
        def task = createTaskRun()
        task.getProcessor() >> processor
        task.getConfig() >> Mock(TaskConfig)
        and:
        def handler = Spy(new AzBatchTaskHandler(task, executor)) {
            getBatchService() >> azure
        }

        when:
        handler.submit()

        then:
        1 * handler.createBashWrapper() >> Mock(BashWrapperBuilder)
        1 * handler.getBatchService() >> Mock(AzBatchService)
    }

    def 'should create the trace record' () {
        given:
        def exec = Mock(AzBatchExecutor) { getName() >> 'azurebatch' }
        def processor = Mock(TaskProcessor)
        processor.getExecutor() >> exec
        processor.getName() >> 'foo'
        processor.getConfig() >> new ProcessConfig(Mock(BaseScript))
        def task = createTaskRun()
        task.getProcessor() >> processor
        task.getConfig() >> GroovyMock(TaskConfig)
        def handler = Spy(new AzBatchTaskHandler(task, exec))
        handler.@taskKey = new AzTaskKey('job-123', 'nf-456')

        when:
        def trace = handler.getTraceRecord()
        then:
        1 * handler.isCompleted() >> false
        1 * handler.getMachineInfo() >> new CloudMachineInfo('Standard1', 'west-eu', PriceModel.standard)

        and:
        trace.native_id == 'job-123/nf-456'
        trace.executorName == 'azurebatch'
        trace.machineInfo.type == 'Standard1'
        trace.machineInfo.zone == 'west-eu'
        trace.machineInfo.priceModel == PriceModel.standard
    }

    def 'should check if completed with exit code from scheduler'() {
        given:
        def task = Spy(new TaskRun()){
            getContainer() >> 'ubuntu'
        }
        task.name = 'foo'
        task.workDir = Path.of('/tmp/wdir')
        def taskKey = new AzTaskKey('pool-123', 'job-456')
        def azTask = BatchTask.fromJson(JsonProviders.createReader('{"state":"completed","executionInfo":{"retryCount":0,"requeueCount":0,"exitCode":0}}'))

        def batchService = Mock(AzBatchService){
            getTask(taskKey) >> azTask
        }
        def executor = Mock(AzBatchExecutor){
            getBatchService() >> batchService
        }
        def handler = Spy(new AzBatchTaskHandler(task, executor)){
            deleteTask(_,_) >> { }
        }
        handler.status = TaskStatus.RUNNING
        handler.taskKey = taskKey

        when:
        def result = handler.checkIfCompleted()
        then:
        0 * handler.readExitFile()  // Should NOT read exit file when scheduler provides exit code
        and:
        result == true
        handler.task.exitStatus == 0
        handler.status == TaskStatus.COMPLETED

    }

    def 'should check if completed with non-zero exit code from scheduler'() {
        given:
        def task = Spy(new TaskRun()){
            getContainer() >> 'ubuntu'
        }
        task.name = 'foo'
        task.workDir = Path.of('/tmp/wdir')
        def taskKey = new AzTaskKey('pool-123', 'job-456')
        def azTask = BatchTask.fromJson(JsonProviders.createReader('{"state":"completed","executionInfo":{"retryCount":0,"requeueCount":0,"exitCode":137}}'))

        def batchService = Mock(AzBatchService){
            getTask(taskKey) >> azTask
        }
        def executor = Mock(AzBatchExecutor){
            getBatchService() >> batchService
        }
        def handler = Spy(new AzBatchTaskHandler(task, executor)){
            deleteTask(_,_) >> { }
        }
        handler.status = TaskStatus.RUNNING
        handler.taskKey = taskKey

        when:
        def result = handler.checkIfCompleted()
        then:
        0 * handler.readExitFile()  // Should NOT read exit file when scheduler provides exit code
        and:
        result == true
        handler.task.exitStatus == 137
        handler.status == TaskStatus.COMPLETED


    }

    def 'should check if completed and fallback to exit file when scheduler exit code is null'() {
        given:
        def task = Spy(new TaskRun()){
            getContainer() >> 'ubuntu'
        }
        task.name = 'foo'
        task.workDir = Path.of('/tmp/wdir')
        def taskKey = new AzTaskKey('pool-123', 'job-456')
        def azTask = BatchTask.fromJson(JsonProviders.createReader('{"state":"completed","executionInfo":{"retryCount":0,"requeueCount":0}}'))

        def batchService = Mock(AzBatchService){
            getTask(taskKey) >> azTask
        }
        def executor = Mock(AzBatchExecutor){
            getBatchService() >> batchService
        }
        def handler = Spy(new AzBatchTaskHandler(task, executor)){
            deleteTask(_,_) >> { }
        }
        handler.status = TaskStatus.RUNNING
        handler.taskKey = taskKey

        when:
        def result = handler.checkIfCompleted()

        then:
        1 * handler.readExitFile() >> 0     // Should read exit file as fallback
        and:
        result == true
        handler.task.exitStatus == 0
        handler.status == TaskStatus.COMPLETED
    }

    def 'should check if completed and no scheduler exit code neither .exitcode file'() {
        given:
        def task = Spy(new TaskRun()){
            getContainer() >> 'ubuntu'
        }
        task.name = 'foo'
        task.workDir = Path.of('/tmp/wdir')
        def taskKey = new AzTaskKey('pool-123', 'job-456')
        def azTask = BatchTask.fromJson(JsonProviders.createReader('{"state":"completed","executionInfo":{"retryCount":0,"requeueCount":0,"failureInfo":{"category":"userError","message":"Unknown error"}}}'))

        def batchService = Mock(AzBatchService){
            getTask(taskKey) >> azTask
        }
        def executor = Mock(AzBatchExecutor){
            getBatchService() >> batchService
        }
        def handler = Spy(new AzBatchTaskHandler(task, executor)){
            deleteTask(_,_) >> { }
        }
        handler.status = TaskStatus.RUNNING
        handler.taskKey = taskKey

        when:
        def result = handler.checkIfCompleted()

        then:
        1 * handler.readExitFile() >> Integer.MAX_VALUE     // Should read exit file as fallback
        and:
        result == true
        handler.task.exitStatus == Integer.MAX_VALUE
        handler.status == TaskStatus.COMPLETED
        handler.task.error.message == 'Unknown error'
    }

    private AzBatchTaskHandler pollingHandler(AzBatchService service, TaskStatus status, AzTaskKey key) {
        def task = Spy(new TaskRun(name: 'foo', workDir: Path.of('/tmp/wdir'))) {
            getContainer() >> 'ubuntu'
        }
        def exec = Mock(AzBatchExecutor) { getBatchService() >> service }
        def handler = Spy(new AzBatchTaskHandler(task, exec)) { deleteTask(_,_) >> { } }
        handler.status = status
        handler.taskKey = key
        return handler
    }

    def 'should fail a #STATUS task left active in a completed job' () {
        given:
        def key = new AzTaskKey('job-1', 'task-1')
        def service = Spy(new AzBatchService(Mock(AzBatchExecutor)))
        service.getJob('job-1') >> BatchJob.fromJson(JsonProviders.createReader('{"state":"completed","executionInfo":{"terminateReason":"MaxWallClockTimeExpiry"}}'))
        service.getTask(key) >> BatchTask.fromJson(JsonProviders.createReader("""{"state":"active","executionInfo":{"requeueCount":$REQUEUES}}"""))
        def handler = pollingHandler(service, STATUS, key)

        when:
        def running = handler.checkIfRunning()
        def completed = handler.checkIfCompleted()

        then:
        !running
        completed
        handler.isCompleted()
        handler.task.error instanceof ProcessException
        !(handler.task.error instanceof ProcessUnrecoverableException)
        handler.task.error.message.contains('job-1')
        handler.task.error.message.contains('task-1')
        handler.task.error.message.contains('MaxWallClockTimeExpiry')
        0 * service.terminate(_)

        where:
        STATUS               | REQUEUES
        TaskStatus.SUBMITTED | 0
        TaskStatus.RUNNING   | 1
    }

    def 'should share a job check without failing requeued tasks while the job is #STATE' () {
        given:
        def service = Spy(new AzBatchService(Mock(AzBatchExecutor)))
        def first = pollingHandler(service, TaskStatus.RUNNING, new AzTaskKey('job-1', 'task-1'))
        def second = pollingHandler(service, TaskStatus.RUNNING, new AzTaskKey('job-1', 'task-2'))

        when:
        def results = [first, second].collect { it.checkIfCompleted() }

        then:
        2 * service.getTask(_) >> BatchTask.fromJson(JsonProviders.createReader('{"state":"active","executionInfo":{"requeueCount":1}}'))
        1 * service.getJob('job-1') >> BatchJob.fromJson(JsonProviders.createReader("""{"state":"$STATE"}"""))
        results == [false, false]
        !first.task.error && !second.task.error

        where:
        STATE << ['active', 'terminating']
    }

    def 'should use the fresh task result when the job completes between polls' () {
        given:
        def key = new AzTaskKey('job-1', 'task-1')
        def service = Mock(AzBatchService)
        def handler = pollingHandler(service, STATUS, key)

        when:
        handler.checkIfRunning()
        def completed = handler.checkIfCompleted()

        then:
        1 * service.getTask(key) >> new BatchTask(state: BatchTaskState.ACTIVE)
        then:
        1 * service.jobCompletionMessage('job-1') >> "Azure Batch job 'job-1' completed"
        then:
        1 * service.getTask(key) >> BatchTask.fromJson(JsonProviders.createReader("""{"state":"completed","executionInfo":{"exitCode":$EXIT}}"""))
        completed
        handler.task.exitStatus == EXIT
        !handler.task.error

        where:
        STATUS               | EXIT
        TaskStatus.SUBMITTED | 0
        TaskStatus.RUNNING   | 137
    }

    def 'should keep polling a requeued task if the confirmation fails or the task recovers' () {
        given:
        def key = new AzTaskKey('job-1', 'task-1')
        def service = Mock(AzBatchService)
        def handler = pollingHandler(service, TaskStatus.RUNNING, key)
        def response = Mock(HttpResponse) { getStatusCode() >> 409 }

        when:
        def completed = handler.checkIfCompleted()

        then:
        1 * service.getTask(key) >> new BatchTask(state: BatchTaskState.ACTIVE)
        then:
        1 * service.jobCompletionMessage('job-1') >> "Azure Batch job 'job-1' completed"
        then:
        1 * service.getTask(key) >> {
            if( !STATE )
                throw new HttpResponseException('Conflict', response)
            new BatchTask(state: STATE)
        }
        !completed
        handler.isRunning()
        !handler.task.error

        where:
        STATE << [null, BatchTaskState.RUNNING, BatchTaskState.PREPARING]
    }

    def 'should fail a waiting task when its pool cannot allocate nodes' () {
        given:
        def task = Spy(new TaskRun()){
            getContainer() >> 'ubuntu'
        }
        task.name = 'foo'
        task.workDir = Path.of('/tmp/wdir')
        def taskKey = new AzTaskKey('job-1', 'task-1')
        def batchService = Mock(AzBatchService)
        def executor = Mock(AzBatchExecutor){
            getBatchService() >> batchService
        }
        def handler = new AzBatchTaskHandler(task, executor)
        handler.status = TaskStatus.SUBMITTED
        handler.taskKey = taskKey

        when:
        def running = handler.checkIfRunning()

        then:
        1 * batchService.getTask(taskKey) >> new BatchTask(state: BatchTaskState.ACTIVE)
        1 * batchService.poolAllocationError(taskKey) >> "Azure Batch pool 'pool-1' has resize errors and no agents are available - AccountVMSeriesCoreQuotaReached"
        1 * batchService.terminate(taskKey)
        !running
        handler.status == TaskStatus.COMPLETED
        task.error instanceof ProcessException
        task.error.message == "Azure Batch pool 'pool-1' has resize errors and no agents are available - AccountVMSeriesCoreQuotaReached"

        when:
        def completed = handler.checkIfCompleted()

        then:
        0 * batchService.getTask(_)
        completed
    }

    def 'should keep waiting when the pool has no blocking resize errors' () {
        given:
        def task = Spy(new TaskRun()){
            getContainer() >> 'ubuntu'
        }
        task.name = 'foo'
        task.workDir = Path.of('/tmp/wdir')
        def taskKey = new AzTaskKey('job-1', 'task-1')
        def batchService = Mock(AzBatchService)
        def executor = Mock(AzBatchExecutor){
            getBatchService() >> batchService
        }
        def handler = new AzBatchTaskHandler(task, executor)
        handler.status = TaskStatus.SUBMITTED
        handler.taskKey = taskKey

        when:
        def running = handler.checkIfRunning()

        then:
        1 * batchService.getTask(taskKey) >> new BatchTask(state: STATE)
        CHECKS * batchService.jobCompletionMessage('job-1') >> null
        CHECKS * batchService.poolAllocationError(taskKey) >> null
        running == RUNNING
        handler.status == (RUNNING ? TaskStatus.RUNNING : TaskStatus.SUBMITTED)

        where:
        STATE                       | CHECKS | RUNNING
        BatchTaskState.ACTIVE       | 1      | false
        BatchTaskState.PREPARING    | 0      | false
        BatchTaskState.RUNNING      | 0      | true
        BatchTaskState.COMPLETED    | 0      | true
    }
}
