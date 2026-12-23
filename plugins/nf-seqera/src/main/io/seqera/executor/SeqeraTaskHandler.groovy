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

import java.nio.file.Path

import groovy.transform.CompileStatic
import groovy.transform.PackageScope
import groovy.util.logging.Slf4j
import io.seqera.config.SchedulingOpts
import io.seqera.executor.Labels
import io.seqera.sched.api.schema.v1b1.AcceleratorTypeV1b1
import io.seqera.sched.api.schema.v1b1.AcceleratorV1b1
import io.seqera.sched.api.schema.v1b1.FusionV1b1
import io.seqera.sched.api.schema.v1b1.GetTaskLogsResponseV1b1
import io.seqera.sched.api.schema.v1b1.NextflowV1b1
import io.seqera.sched.api.schema.v1b1.PredictionModelV1b1
import io.seqera.sched.api.schema.v1b1.ResourceLimitsV1b1
import io.seqera.sched.api.schema.v1b1.ResourcesV1b1
import io.seqera.sched.api.schema.v1b1.TaskStatusV1b1 as SchedTaskStatus
import io.seqera.sched.api.schema.v1b1.TaskSubmissionV1b1
import io.seqera.sched.api.schema.v1b1.TaskV1b1
import io.seqera.sched.client.SchedClient
import io.seqera.util.HintHelper
import io.seqera.util.SchemaMapperUtil
import nextflow.cloud.types.CloudMachineInfo
import nextflow.exception.ProcessException
import nextflow.exception.ProcessUnrecoverableException
import nextflow.util.MemoryUnit
import nextflow.fusion.FusionAwareTask
import nextflow.fusion.FusionConfig
import nextflow.processor.TaskHandler
import nextflow.processor.TaskRun
import nextflow.processor.TaskStatus
import nextflow.trace.TraceRecord
import nextflow.util.StringUtils
/**
 * Task handler for the Seqera scheduler executor.
 *
 * <p>Manages the lifecycle of a single task submitted to the Seqera scheduler,
 * including submission via batch submitter, status polling, completion handling,
 * and trace record enrichment with machine info and spot interruption metadata.
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Slf4j
@CompileStatic
class SeqeraTaskHandler extends TaskHandler implements FusionAwareTask {

    private SchedClient client

    private SeqeraExecutor executor

    private Path exitFile

    private Path outputFile

    private Path errorFile

    private volatile String taskId

    /**
     * Guards {@link #taskId} against {@link #killPending}, so a kill racing with the submission cancels the task once
     */
    private final Object submitLock = new Object()

    /**
     * Set when the task is killed before the scheduler returns its id: the task is cancelled as soon as
     * {@link #setBatchTaskId} sets it. See {@link #killTask()}
     */
    private boolean killPending

    /**
     * Cached task from the last getTask call, used for the retry verdict and trace record metadata
     */
    private volatile TaskV1b1 cachedTask

    /**
     * Cached machine info extracted from task attempts
     */
    private volatile CloudMachineInfo machineInfo

    SeqeraTaskHandler(TaskRun task, SeqeraExecutor executor) {
        super(task)
        this.client = executor.getClient()
        this.executor = executor
        // those files are access via NF runtime, keep based on CloudStoragePath
        this.outputFile = task.workDir.resolve(TaskRun.CMD_OUTFILE)
        this.errorFile = task.workDir.resolve(TaskRun.CMD_ERRFILE)
        this.exitFile = task.workDir.resolve(TaskRun.CMD_EXIT)
    }

    @Override
    void prepareLauncher() {
        assert fusionEnabled()
        final launcher = fusionLauncher()
        launcher.build()
    }

    @Override
    void submit() {
        executor.ensureRunCreated()
        // cpus needs no unspecified handling: TaskConfig.getCpus() already guarantees at least 1
        // and throws on a negative, so there is never an absent or non-positive value to forward.
        // memory has no such guarantee — see memoryMiB().
        final resources = new ResourcesV1b1()
            .cpus(task.config.getCpus() as Double)
            .memoryMiB(memoryMiB())
            .maxDurationSecs(maxDurationSecs())
            .accelerator(toAccelerator())
            // resource upper bounds for OOM retry scaling, from the process resourceLimits directive
            .limits(toResourceLimits())
        // build machine and scheduling settings merging config settings with task arch, disk, and snapshot settings
        // overlay any seqera/machine.* and seqera/scheduling.* hints on top of config-scope values (hints win)
        final hints = task.config.getHints()
        final machineOpts = HintHelper.overlayMachine(executor.getSeqeraConfig().machine, hints)
        final schedulingOpts = HintHelper.overlayScheduling(executor.getSeqeraConfig().scheduling, hints)
        // a `seqera/fusion.snapshot` hint turns Fusion snapshots on or off for this process
        final snapshotHint = HintHelper.resolveFusionSnapshot(hints)
        final snapshotEnabled = snapshotHint != null ? snapshotHint : fusionConfig().snapshotsEnabled()
        final machine = SchemaMapperUtil.toMachine(
            machineOpts,
            task.getContainerPlatform(),
            task.config.getDisk()
        )
        // per-task prediction model, in order of precedence:
        // - an explicit `seqera/scheduling.predictionModel` hint
        // - the automatic `task.memory` check, disabling the prediction
        // - null, so the task inherits the run-level model
        final predictionModelHint = HintHelper.resolvePredictionModel(task.config.getHints())
        final predictionModel = predictionModelHint ?: (shouldDisablePrediction() ? PredictionModelV1b1.NONE.getValue() : null)
        final scheduling = SchemaMapperUtil.toScheduling(schedulingOpts, maxSpotAttempts(schedulingOpts, snapshotEnabled), predictionModel)
        // validate container - Seqera executor requires all processes to specify a container image
        final container = task.getContainer()
        if( !container )
            throw new ProcessUnrecoverableException("Process `${task.lazyName()}` failed because the container image was not specified -- the Seqera executor requires all processes define a container image")
        // build the scheduler task with all required attributes
        final schedTask = new TaskSubmissionV1b1()
            .name(task.lazyName())       // process name for identification
            .image(container)             // container image to run
            .command(fusionSubmitCli())   // fusion-based command launcher
            .resources(resources)               // cpus, memory, accelerators and limits
            .machine(machine)                   // machine type and disk requirements
            .scheduling(scheduling)             // provisioning, spot attempts and prediction model
            .fusion(toFusion(snapshotEnabled))
            .nextflow(new NextflowV1b1()
                .taskId(task.id?.intValue())
                .hash(task.hash?.toString())
                .workDir(task.getWorkDirStr()))
        // attach per-task resource labels delta (over run-level baseline)
        final taskLabels = Labels.toStringMap(task.config.getResourceLabels())
        final delta = Labels.delta(taskLabels, executor.runResourceLabels)
        if( delta )
            schedTask.labels(delta)
        // attach pipeline secret references (never values) — resolved at the compute edge
        final secretRefs = buildSecretRefs()
        if( secretRefs )
            schedTask.secrets(secretRefs)
        // fusion + user-configured environment variables, set after logging the task
        // because their values can hold credentials e.g. the Fusion license token
        final environment = getTaskEnvironment()
        log.debug "[SEQERA] Enqueueing task for batch submission: ${schedTask}; environment: ${StringUtils.redactValues(environment)}"
        schedTask.environment(environment)
        // Enqueue for batch submission - status will be set by setBatchTaskId callback
        executor.getBatchSubmitter().submit(this, schedTask)
    }

    /**
     * Determine whether the resource prediction model must be disabled for this task.
     *
     * The prediction model can allocate less memory than the task requested. However the task script
     * is rendered *before* the task is scheduled, therefore a script referencing {@code task.memory}
     * carries the memory that was requested, not the one that has been allocated e.g. a JVM
     * {@code -Xmx} setting exceeding the container memory and failing with an out-of-memory error.
     *
     * The reference is observed while the command is rendered -- see
     * {@code TaskRun#isDirectiveReferenced} -- therefore it covers a value reached indirectly
     * through a dynamic directive e.g. {@code ext.args = { "-Xmx${task.memory.toGiga()}g" }},
     * but not a directive resolved after the command e.g. {@code beforeScript}.
     *
     * @return {@code true} when the task should be submitted with prediction model {@code none}
     */
    protected boolean shouldDisablePrediction() {
        // Nothing to disable unless the run enables a prediction model. Checking this first
        // also keeps the warning quiet for the runs where the resources are never adjusted,
        // which would otherwise report a problem that cannot happen. The model is the one the
        // scheduler resolved for the run, as it can come from the compute environment default
        final runModel = executor.getRunPredictionModel()
        if( !runModel || runModel == PredictionModelV1b1.NONE.getValue() )
            return false
        // Note only `memory` is checked. The scheduler can adjust the cpus as well, but a
        // stale `task.cpus` costs an over-subscribed thread pool whereas a stale
        // `task.memory` fails the task, and `task.cpus` is referenced by nearly every
        // process -- disabling the prediction for those would defeat the feature
        if( !task.isDirectiveReferenced('memory') )
            return false
        // warn once per process rather than once per task: the reference belongs to the
        // process definition, so every one of its tasks would otherwise report it
        log.warn1("Process `${task.processor?.name ?: task.lazyName()}` depends on the `task.memory` value -- resource prediction has been disabled for this process to prevent an under-allocation of the requested memory", firstOnly: true)
        return true
    }

    /**
     * The task Fusion settings. The snapshot setting is always sent, {@code true} or {@code false}: a task
     * without it inherits the run's, which follows the compute environment when the launcher created the run.
     *
     * @param snapshotEnabled whether the task runs with Fusion snapshots
     */
    protected static FusionV1b1 toFusion(boolean snapshotEnabled) {
        return new FusionV1b1().snapshot(snapshotEnabled)
    }

    protected int maxSpotAttempts(SchedulingOpts opts, boolean snapshotEnabled) {
        final result = opts?.maxSpotAttempts
        if( result != null && result < 0 )
            throw new IllegalArgumentException("Invalid maxSpotAttempts value: ${result} -- the value must be zero or a positive number")
        if( result )
            return result
        // when fusion snapshot is enabled max attempt should be > 0
        // to enable to allow snapshot retry the job execution in a new compute instance
        return snapshotEnabled ? FusionConfig.DEFAULT_SNAPSHOT_MAX_SPOT_ATTEMPTS : 0
    }

    /**
     * Build the map of container environment variable name to the pipeline secret store
     * reference for each {@code secret} process directive.
     *
     * Platform stores the secret value in the cloud secret store under
     * {@code tower-<workflowId>/<name>}; the executor sends only this reference and the
     * scheduler backend resolves the value at the compute edge. The secret value never
     * passes through Nextflow or the scheduler API.
     *
     * Returns {@code null} when there are no secret directives or no Platform workflow id
     * (bare-scheduler usage has no store, so a missing reference is a no-op).
     */
    protected Map<String, String> buildSecretRefs() {
        final names = task.config.getSecret()
        final workflowId = executor.getWorkflowId()
        if( !names || !workflowId )
            return null
        final result = new LinkedHashMap<String, String>()
        for( String name : names )
            result.put(name, "tower-${workflowId}/${name}".toString())
        return result
    }

    /**
     * Build the task environment by merging user-configured environment variables
     * with Fusion environment variables. Fusion variables take precedence.
     */
    protected Map<String, String> getTaskEnvironment() {
        final configEnv = executor.getSeqeraConfig()?.taskEnvironment
        final fusionEnv = fusionLauncher().fusionEnv()
        if( !configEnv )
            return fusionEnv
        final result = new LinkedHashMap<String, String>(configEnv)
        result.putAll(fusionEnv)
        return result
    }

    /**
     * Called by batch submitter after successful batch submission
     */
    void setBatchTaskId(String taskId) {
        final boolean killed
        synchronized (submitLock) {
            this.taskId = taskId
            this.status = TaskStatus.SUBMITTED
            killed = killPending
        }
        log.debug "[SEQERA] Process `${task.lazyName()}` submitted > taskId=$taskId; work-dir=${task.getWorkDirStr()}"
        if( killed ) {
            // the task was killed while its batch was being sent: cancel it now that it has an id
            log.debug "[SEQERA] Process `${task.lazyName()}` killed while being submitted > cancelling taskId=$taskId"
            killTask()
        }
    }

    /**
     * Called by batch submitter when batch submission fails
     */
    void onBatchSubmitFailure(Exception cause) {
        log.debug "[SEQERA] Batch submission failed for task ${task.lazyName()}: ${cause.message}"
        task.error = cause
        this.status = TaskStatus.COMPLETED
    }

    /**
     * The memory to request, in MiB, or {@code null} when the process declares none.
     * <p>
     * The {@code memory} directive is optional, and leaving it out is a legitimate way of saying
     * "I have no opinion". Substituting a figure here fabricated an opinion the user never
     * expressed: the scheduler received a concrete request indistinguishable from a declared one,
     * so it could neither apply its own default nor report that nothing had been asked for, and a
     * whole run of unspecified tasks looked deliberately sized. Omitting the field instead lets the
     * scheduler resolve and surface its default (seqeralabs/sched#1086).
     * <p>
     * A zero-valued directive is omitted for the same reason, and warned about once per process,
     * since unlike an absent directive it is a config accident rather than a choice. Exactly zero
     * is the only invalid figure reachable here: {@code MemoryUnit(long)} asserts a non-negative
     * value, and {@code TaskConfig.getMemory0} maps a falsy directive to null via
     * {@code MemoryUnit.asBoolean}, so what survives is the string form — {@code memory '0 GB'} —
     * whose string is truthy.
     * <p>
     * The conversion below can still yield zero for a <em>positive</em> sub-MiB directive: the
     * size-derived idiom nf-core uses for index builds, {@code memory { 6.B * fasta.size() }} in
     * {@code nf-core/bwa/index}, falls under 1 MiB for any reference below ~170 KB — which is what
     * a test or CI profile supplies, and is why {@code BWAMEM1_INDEX} submits a zero today. That
     * zero is forwarded deliberately rather than caught here. The scheduler already resolves any
     * non-positive request to its default and reports having done so; restating that rule
     * client-side would split one normalisation across two codebases that then have to be kept in
     * agreement, which is the failure this whole change is undoing.
     *
     * @return the requested memory in MiB, or null to leave the axis unspecified
     */
    protected Integer memoryMiB() {
        final memory = task.config.getMemory()
        if( memory == null )
            return null
        if( memory.toBytes() <= 0 ) {
            log.warn1("Process `${task.processor.name}` declares a zero `memory` directive -- ignoring it; the scheduler will apply its own default", firstOnly: true)
            return null
        }
        return (int) (memory.toBytes() / (1024 * 1024))
    }

    /**
     * The process {@code time} directive in whole seconds, rounded up so a sub-second value is not
     * sent as zero, which the scheduler rejects. The scheduler stops each attempt that runs past it
     * and fails the task with exit code 140.
     *
     * @return the limit in seconds, or null when the process declares none (or a non-positive one)
     */
    protected Integer maxDurationSecs() {
        final millis = task.config.getTime()?.toMillis()
        if( millis == null || millis <= 0 )
            return null
        return (int) Math.min(Integer.MAX_VALUE, ((millis + 999L).intdiv(1000L)))
    }

    /**
     * Build the accelerator from the process {@code accelerator} directive.
     * Returns {@code null} if no accelerator is defined.
     */
    protected AcceleratorV1b1 toAccelerator() {
        final accelerator = task.config.getAccelerator()
        if( !accelerator )
            return null
        return new AcceleratorV1b1()
            // number of accelerators requested, fallback to limit if request is not specified
            .count(accelerator.request ?: accelerator.limit)
            // accelerator type is GPU by default (most common in scientific computing)
            .type(AcceleratorTypeV1b1.GPU)
            // specific accelerator model name e.g. "nvidia-t4", "nvidia-a10g"
            .name(accelerator.type ?: null)
            // CUDA release the task image was built with e.g. "12.2"; the scheduler only picks
            // GPU models and drivers supporting it
            .cuda(accelerator.cuda ?: null)
    }

    /**
     * Build the resource limits from the process {@code resourceLimits} directive.
     * Returns {@code null} if no resource limits are defined.
     */
    protected ResourceLimitsV1b1 toResourceLimits() {
        final memoryLimit = task.config.getResourceLimit('memory') as MemoryUnit
        final cpusLimit = task.config.getResourceLimit('cpus') as Integer
        if( !memoryLimit && !cpusLimit )
            return null
        final result = new ResourceLimitsV1b1()
        if( memoryLimit )
            result.memoryMiB((int)(memoryLimit.toBytes() / (1024 * 1024)))
        if( cpusLimit )
            result.cpus(cpusLimit as Double)
        return result
    }

    protected SchedTaskStatus schedTaskStatus() {
        cachedTask = client.getTask(taskId).getTask()
        return cachedTask.getStatus()
    }

    @Override
    boolean checkIfRunning() {
        if (isSubmitted()) {
            final schedStatus = schedTaskStatus()
            log.debug "[SEQERA] checkIfRunning taskId=${taskId}; status=${schedStatus}"
            if (isRunningOrTerminated(schedStatus)) {
                status = TaskStatus.RUNNING
                return true
            }
        }
        return false
    }

    @Override
    boolean checkIfCompleted() {
        // Handle batch submission failure - task error was set but never reached RUNNING state
        if (task.error && isCompleted()) {
            return true
        }
        if (!isRunning())
            return false
        final schedStatus = schedTaskStatus()
        log.debug "[SEQERA] checkIfCompleted status=${schedStatus}"
        if (isTerminated(schedStatus)) {
            log.debug "[SEQERA] Process `${task.lazyName()}` - terminated taskId=$taskId; status=$schedStatus"
            // finalize the task
            // prefer the exit code reported by the scheduler API; fall back to the `.exitcode`
            // file only when the API does not report one. On error (e.g. OOM, spot reclaim,
            // timeout) the container may terminate before the wrapper's on_exit trap can write
            // the file, so the scheduler exit code is the more reliable source — consistent with
            // the K8s, AWS Batch and Azure Batch executors.
            final apiExitCode = cachedTask?.getExitCode()
            task.exitStatus = apiExitCode != null ? apiExitCode : readExitFile()
            if (isFailed(schedStatus)) {
                // the scheduler reports an infrastructure failure (e.g. a failed Fusion snapshot restore):
                // rerun the task in a new work dir, at most `maxRetries` times as any other failure.
                // note: unlike K8s, `task.aborted` is not set since `makeCopy` would carry it over to the rerun
                if (cachedTask?.getRetryable() && task.failCount < task.config.getMaxRetries()) {
                    final errorMessage = cachedTask?.getErrorMessage()
                    final msg = "Task failed with a retryable error (reason: ${cachedTask.getRetryReason()}; exit: ${task.exitStatus})" + (errorMessage ? " -- ${errorMessage}" : '')
                    log.info "[SEQERA] Process `${task.lazyName()}` - ${msg} -- taskId=${taskId}; work-dir=${task.getWorkDirStr()}"
                    task.error = new SeqeraRetryableException(msg)
                }
                // When no exit code available, get the error message from task state
                else if (task.exitStatus == Integer.MAX_VALUE) {
                    final errorMessage = cachedTask?.getErrorMessage() ?: "Task failed for unknown reason"
                    task.error = new ProcessException(errorMessage)
                }
                final logs = getTaskLogs(taskId)
                task.stdout = logs?.stdout ?: outputFile
                task.stderr = logs?.stderr ?: errorFile
            } else {
                task.stdout = outputFile
                task.stderr = errorFile
            }
            status = TaskStatus.COMPLETED
            return true
        }

        return false
    }

    protected boolean isRunningOrTerminated(SchedTaskStatus status) {
        return status == SchedTaskStatus.RUNNING || isTerminated(status)
    }

    protected boolean isTerminated(SchedTaskStatus status) {
        return status in [SchedTaskStatus.SUCCEEDED, SchedTaskStatus.FAILED, SchedTaskStatus.CANCELLED]
    }

    protected boolean isFailed(SchedTaskStatus status) {
        return status == SchedTaskStatus.FAILED
    }

    protected GetTaskLogsResponseV1b1 getTaskLogs(String taskId) {
        return client.getTaskLogs(taskId)
    }

    @Override
    protected void killTask() {
        synchronized (submitLock) {
            if( !taskId ) {
                // queued or being sent: a queued task is never sent on abort, and one being sent
                // is cancelled by setBatchTaskId once the scheduler returns its id
                log.trace "[SEQERA] Defer cancel - taskId not yet assigned"
                killPending = true
                return
            }
        }
        if( executor.terminateRunOnAbort() ) {
            log.trace "[SEQERA] Skip cancel taskId=${taskId} - run terminated"
            return
        }
        log.debug "[SEQERA] Cancel taskId=${taskId}"
        try {
            client.cancelTask(taskId)
        }
        catch (Throwable t) {
            log.warn "[SEQERA] Failed to cancel task ${taskId}", t
        }
    }

    @PackageScope
    Integer readExitFile() {
        try {
            final result = exitFile.text as Integer
            log.trace "[SEQERA] Read exit file for taskId $taskId; exit=${result}"
            return result
        }
        catch (Exception e) {
            log.debug "[SEQERA] Cannot read exit status for task: `${task.lazyName()}` - ${e.message}"
            // return MAX_VALUE to signal it was unable to retrieve the exit code
            return Integer.MAX_VALUE
        }
    }

    /**
     * Get machine info for the task execution from the last task attempt.
     * The machine info is cached after first retrieval.
     *
     * @return CloudMachineInfo containing instance type, zone, and price model, or null if not available
     */
    protected CloudMachineInfo getMachineInfo() {
        if (machineInfo)
            return machineInfo
        if (!cachedTask)
            return null

        try {
            final attempts = cachedTask.getAttempts()
            if (!attempts || attempts.isEmpty())
                return null

            final lastAttempt = attempts.get(attempts.size() - 1)
            final lastInfo = lastAttempt.getMachine()
            if (!lastInfo)
                return null

            // Convert Sched API MachineInfo to Nextflow CloudMachineInfo
            machineInfo = new CloudMachineInfo(
                type: lastInfo.getType(),
                zone: lastInfo.getZone(),
                priceModel: SchemaMapperUtil.toPriceModel(lastInfo.getPriceModel())
            )
            log.trace "[SEQERA] taskId=$taskId => machineInfo=$machineInfo"
            return machineInfo
        }
        catch (Exception e) {
            log.debug "[SEQERA] Unable to get machine info for taskId=$taskId - ${e.message}"
            return null
        }
    }

    /**
     * Get the number of spot interruptions for this task.
     * This is calculated server-side from task attempts with spot-related stop reasons.
     *
     * @return the count of spot interruptions, or null if not completed or not available
     */
    protected Integer getNumSpotInterruptions() {
        if (!taskId || !isCompleted())
            return null
        if (!cachedTask)
            return null
        return cachedTask.getSpotInterruptions()
    }

    /**
     * Get the log stream identifier for this task.
     *
     * @return the log stream ID, or null if not available
     */
    protected String getLogStreamId() {
        return cachedTask?.getLogStreamId()
    }

    /**
     * Get the native ID of this task, i.e. the scheduler task ID.
     *
     * @return the scheduler task ID, or null if not available
     */
    protected String getNativeId() {
        return cachedTask?.getId()
    }

    /**
     * Get the allocated resources for this task from the last task attempt.
     * Falls back to the resource requirement from the task state if no attempts exist.
     *
     * @return a map of allocated resource fields, or null if not available
     */
    protected Map<String,Object> getResourceAllocation() {
        if (!cachedTask)
            return null

        ResourcesV1b1 resources = null
        final attempts = cachedTask.getAttempts()
        if (attempts && !attempts.isEmpty()) {
            resources = attempts.get(attempts.size() - 1).getResources()
        }
        if (!resources) {
            resources = cachedTask.getAllocation()
        }
        if (!resources)
            return null

        // the keys are the ones Platform reads, unchanged since cpus were reported as cpu shares
        final result = new LinkedHashMap<String,Object>()
        if (resources.getCpus() != null)
            result.put('cpuShares', (int) Math.round(resources.getCpus() * 1024))
        if (resources.getMemoryMiB() != null)
            result.put('memoryMiB', resources.getMemoryMiB())
        final accelerator = resources.getAccelerator()
        if (accelerator?.getCount() != null)
            result.put('acceleratorCount', accelerator.getCount())
        if (accelerator?.getType() != null)
            result.put('acceleratorType', accelerator.getType().toString())
        if (accelerator?.getName() != null)
            result.put('acceleratorName', accelerator.getName())
        if (accelerator?.getCuda() != null)
            result.put('acceleratorCuda', accelerator.getCuda())
        if (resources.getMaxDurationSecs() != null)
            result.put('time', "${resources.getMaxDurationSecs()}s".toString())
        return result.isEmpty() ? null : result
    }

    protected Long getGrantedTime() {
        final Integer secs = cachedTask?.getAllocation()?.getMaxDurationSecs()
        return secs != null ? secs * 1000L : task.config.getTime()?.toMillis()
    }

    /**
     * Re-anchor the trace on the attempt that produced it. Sched retries a spot-reclaimed or
     * OOM-killed task internally, in the same work dir, so Nextflow's {@code start} is the first
     * attempt's while {@code realtime} (from {@code .command.trace}) is the last one's: every lost
     * attempt would otherwise land in the gap between them, read as staging (sched#1074).
     * Moves {@code start} to the last attempt's start and reports that lost time as {@code retryTime}.
     *
     * @param record the trace record to update in place
     */
    protected void applyAttemptTiming(TraceRecord record) {
        final attempts = cachedTask?.getAttempts()
        if( !attempts )
            return
        record.numAttempts = attempts.size()
        final lastStart = attempts.get(attempts.size() - 1).getStartedAt()?.toInstant()?.toEpochMilli()
        if( attempts.size() < 2 || lastStart == null || !startTimeMillis || lastStart <= startTimeMillis )
            return
        // clamp to completion: the attempt timestamps come from the scheduler's clock
        final newStart = completeTimeMillis ? Math.min(lastStart, completeTimeMillis) : lastStart
        record.retryTime = newStart - startTimeMillis
        record.put('start', newStart)
        // the fallback realtime (no trace file) was computed from the first attempt's start
        if( completeTimeMillis && (record.get('realtime') as Long) == completeTimeMillis - startTimeMillis )
            record.put('realtime', completeTimeMillis - newStart)
    }

    /**
     * Get the trace record for this task, including machine info and spot interruptions metadata.
     *
     * @return the trace record with additional metadata fields
     */
    @Override
    TraceRecord getTraceRecord() {
        final result = super.getTraceRecord()
        result.put('native_id', getNativeId())
        result.machineInfo = getMachineInfo()
        result.numSpotInterruptions = getNumSpotInterruptions()
        result.logStreamId = getLogStreamId()
        result.resourceAllocation = getResourceAllocation()
        applyAttemptTiming(result)
        // Override executor name to include the cloud provider for cost tracking. The scheduler
        // does not report the provider it picks, so use the configured one, defaulting to aws.
        // Normalise it so the name is consistent regardless of how the provider was written
        final provider = executor.getSeqeraConfig()?.backend?.type?.trim()?.toLowerCase() ?: 'aws'
        result.executorName = "${SeqeraExecutor.SEQERA}/${provider}".toString()
        return result
    }
}
