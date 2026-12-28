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

import nextflow.exception.ProcessException
import nextflow.util.TestOnly

import java.nio.file.Path

import com.azure.compute.batch.models.BatchTask
import com.azure.compute.batch.models.BatchTaskExecutionInfo
import com.azure.compute.batch.models.BatchTaskState
import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import nextflow.cloud.types.CloudMachineInfo
import nextflow.exception.ProcessUnrecoverableException
import nextflow.executor.BashWrapperBuilder
import nextflow.fusion.FusionAwareTask
import nextflow.processor.TaskHandler
import nextflow.processor.TaskRun
import nextflow.processor.TaskStatus
import nextflow.trace.TraceRecord
/**
 * Implements a task handler for Azure Batch service
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Slf4j
@CompileStatic
class AzBatchTaskHandler extends TaskHandler implements FusionAwareTask {

    AzBatchExecutor executor

    private Path exitFile

    private Path outputFile

    private Path errorFile

    private volatile AzTaskKey taskKey

    private volatile long timestamp

    private volatile BatchTaskState taskState

    private BatchTaskExecutionInfo executionInfo

    private CloudMachineInfo machineInfo

    AzBatchTaskHandler(TaskRun task, AzBatchExecutor executor) {
        super(task)
        this.executor = executor
        this.outputFile = task.workDir.resolve(TaskRun.CMD_OUTFILE)
        this.errorFile = task.workDir.resolve(TaskRun.CMD_ERRFILE)
        this.exitFile = task.workDir.resolve(TaskRun.CMD_EXIT)
        validateConfiguration()
    }

    AzBatchService getBatchService() {
        return executor.batchService
    }

    void validateConfiguration() {
        if (!task.container) {
            throw new ProcessUnrecoverableException("No container image specified for process $task.name -- Either specify the container to use in the process definition or with 'process.container' value in your config")
        }
    }

    protected BashWrapperBuilder createBashWrapper() {
        return fusionEnabled()
                ? fusionLauncher()
                : new AzBatchScriptLauncher(task.toTaskBean(), executor)
    }

    @Override
    void submit() {
        log.debug "[AZURE BATCH] Submitting task $task.name - work-dir=${task.workDirStr}"
        createBashWrapper().build()
        // submit the task execution
        this.taskKey = batchService.submitTask(task)
        log.debug "[AZURE BATCH] Submitted task $task.name with taskId=$taskKey"
        // update the status
        this.status = TaskStatus.SUBMITTED
    }

    @Override
    boolean checkIfRunning() {
        if( !taskKey || !isSubmitted() )
            return false
        final state = taskState0(taskKey)
        // note, include complete status otherwise it hangs if the task
        // completes before reaching this check
        final running = state==BatchTaskState.RUNNING || state==BatchTaskState.COMPLETED
        log.trace "[AZURE BATCH] Task status $task.name taskId=$taskKey; running=$running"
        if( running )
            this.status = TaskStatus.RUNNING
        else if( state==BatchTaskState.ACTIVE )
            checkPoolAllocation()
        return running
    }

    /**
     * A task waiting on a pool that cannot allocate any node would otherwise stay queued
     * until the job max wall clock time, since the task wall clock only starts when it runs.
     * In that case the task is terminated and marked as completed with an error, so that
     * {@link #checkIfCompleted()} reports it to the task monitor
     */
    protected void checkPoolAllocation() {
        final error = batchService.poolAllocationError(taskKey)
        if( !error )
            return
        log.debug "[AZURE BATCH] Terminating task $task.name taskId=$taskKey - $error"
        task.error = new ProcessException(error)
        status = TaskStatus.COMPLETED
        try {
            kill()
        }
        catch( Throwable e ) {
            log.warn "Unable to terminate Azure Batch task $taskKey - ${e.message}", e
        }
    }

    @Override
    boolean checkIfCompleted() {
        assert taskKey
        if( !isRunning() )
            return isCompleted()
        final done = taskState0(taskKey)==BatchTaskState.COMPLETED
        if( done ) {
            // finalize the task
            final info = executionInfo
            // Try to get exit code from Azure batch API and fallback to .exitcode
            task.exitStatus = info?.exitCode != null ? info.exitCode : readExitFile()
            task.stdout = outputFile
            task.stderr = errorFile
            status = TaskStatus.COMPLETED
            if( task.exitStatus == Integer.MAX_VALUE && info?.failureInfo?.message) {
                final reason = info.failureInfo.message
                final unrecoverable = reason.contains('CannotPullContainer') && reason.contains('unauthorized')
                // when task exist code is not defined and there is a Azure Batch task failure raise an exception with Azure's failure message
                task.error = unrecoverable ? new ProcessUnrecoverableException(reason) : new ProcessException(reason)
            }
            deleteTask(taskKey, task)
        }
        return isCompleted()
    }

    private Boolean shouldDelete() {
        executor.azConfig.batch().deleteTasksOnCompletion
    }

    protected void deleteTask(AzTaskKey taskKey, TaskRun task) {
        if( !taskKey || shouldDelete()==Boolean.FALSE )
            return

        if( !task.isSuccess() && shouldDelete()==null ) {
            // preserve failed tasks for debugging purposes, unless deletion is explicitly enabled
            return
        }

        try {
            batchService.deleteTask(taskKey)
        }
        catch( Exception e ) {
            log.warn "Unable to cleanup batch task: $taskKey -- see the log file for details", e
        }
    }

    /**
     * A requeued task can remain ACTIVE even after its job completes. Re-read the
     * task after observing job completion so a racing task result takes precedence.
     */
    private BatchTask fetchTask(AzTaskKey key) {
        final current = batchService.getTask(key)
        if( current.state != BatchTaskState.ACTIVE )
            return current
        final message = batchService.jobCompletionMessage(key.jobId)
        if( !message )
            return current

        BatchTask fresh
        try {
            fresh = batchService.getTask(key)
        }
        catch( Exception e ) {
            log.debug "[AZURE BATCH] Unable to confirm task '${key.keyPair()}' - ${e.message}"
            return null
        }
        if( fresh?.state != BatchTaskState.ACTIVE )
            return fresh
        task.error = new ProcessException("$message while task '${key.taskId}' was still active")
        status = TaskStatus.COMPLETED
        return null
    }

    /**
     * Cache the task state for one second and retain the result of the completing read.
     */
    protected BatchTaskState taskState0(AzTaskKey key) {
        if( taskState == BatchTaskState.COMPLETED || (taskState && System.currentTimeMillis() - timestamp < 1_000) )
            return taskState
        final current = fetchTask(key)
        if( !current?.state )
            return null
        log.trace "[AZURE BATCH] Task: $key state=$current.state"
        if( current.state == BatchTaskState.COMPLETED )
            executionInfo = current.executionInfo
        taskState = current.state
        timestamp = System.currentTimeMillis()
        return taskState
    }

    protected int readExitFile() {
        try {
            exitFile.text as Integer
        }
        catch( Exception e ) {
            log.debug "[AZURE BATCH] Cannot read exit status for task: `$task.name` | ${e.message}"
            return Integer.MAX_VALUE
        }
    }

    @Override
    protected void killTask() {
        if( !taskKey )
            return
        batchService.terminate(taskKey)
    }

    @Override
    TraceRecord getTraceRecord() {
        def result = super.getTraceRecord()
        if( taskKey ) {
            result.put('native_id', taskKey.keyPair())
            result.machineInfo = getMachineInfo()
        }
        return result
    }

    protected CloudMachineInfo getMachineInfo() {
        if( machineInfo )
            return machineInfo
        if( taskKey ) {
            machineInfo = batchService.machineInfo(taskKey)
            log.trace "[AZURE BATCH] task=$taskKey => machineInfo=$machineInfo"
        }
        return machineInfo
    }

    @TestOnly
    protected setTaskKey(AzTaskKey key){
        this.taskKey = key
    }

}
