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

import groovy.transform.CompileStatic
import groovy.transform.PackageScope
import groovy.util.logging.Slf4j
import io.seqera.config.SeqeraConfig
import io.seqera.config.ExecutorOpts
import io.seqera.util.SchemaMapperUtil
import io.seqera.sched.api.schema.v1b1.AccessV1b1
import io.seqera.sched.api.schema.v1b1.BackendV1b1
import io.seqera.sched.api.schema.v1b1.CreateRunRequestV1b1
import io.seqera.sched.api.schema.v1b1.FusionV1b1
import io.seqera.sched.api.schema.v1b1.PipelineV1b1
import io.seqera.sched.api.schema.v1b1.TerminateRunRequestV1b1
import io.seqera.sched.client.SchedClient
import io.seqera.sched.client.SchedClientConfig
import nextflow.exception.AbortOperationException
import nextflow.fusion.FusionConfig
import nextflow.executor.Executor
import nextflow.fusion.FusionHelper
import nextflow.platform.PlatformHelper
import nextflow.processor.TaskHandler
import nextflow.processor.TaskMonitor
import nextflow.processor.TaskPollingMonitor
import nextflow.processor.TaskRun
import nextflow.SysEnv
import nextflow.util.Duration
import nextflow.util.ServiceName
import org.pf4j.ExtensionPoint

/**
 * Nextflow executor that delegates task execution to the Seqera scheduler API.
 *
 * <p>This executor creates a run on the Seqera scheduler, or joins the one its launcher
 * created when {@link #RUN_ID_ENV} is set, submits tasks in batches
 * via {@link SeqeraBatchSubmitter}, and monitors their lifecycle through the scheduler API.
 * It requires Fusion file system to be enabled and all processes to specify a container image.
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Slf4j
@ServiceName(SEQERA)
@CompileStatic
class SeqeraExecutor extends Executor implements ExtensionPoint {

    public static final String SEQERA = 'seqera'

    private static final String DEFAULT_FUSION_VERSION = '2.6'

    /**
     * Id of a scheduler run created by the launcher (e.g. Seqera Platform) for this pipeline.
     * When set, the executor submits its tasks to that run instead of creating one.
     */
    public static final String RUN_ID_ENV = 'NXF_SEQERA_RUN_ID'

    private ExecutorOpts seqeraConfig

    private SchedClient client

    private volatile String runId

    private volatile String workflowId

    /**
     * Whether the run was given through {@link #RUN_ID_ENV}: the launcher owns it and ends it
     */
    private volatile boolean givenRun

    /**
     * The prediction model the scheduler resolved for the run, which falls back to the
     * compute environment default when the config does not set one
     */
    private volatile String runPredictionModel

    /**
     * The complete set of resource labels attached to the run -- the labels derived from the
     * workflow metadata plus the config-level {@code process.resourceLabels}. See
     * {@link #computeRunResourceLabels()}.
     */
    private volatile Map<String,String> runResourceLabels = Collections.<String,String>emptyMap()

    private SeqeraBatchSubmitter batchSubmitter

    private volatile boolean runTerminated

    /**
     * Outcome of the run termination on abort: {@code null} until attempted. See {@link #terminateRunOnAbort()}
     */
    private Boolean abortTerminated

    @Override
    protected void register() {
        if( !isFusionEnabled() )
            throw new AbortOperationException("Seqera executor requires the use of Fusion file system")
        applyFusionDefaults()
        createClient()
    }

    /**
     * Force the default Fusion client version for the Seqera executor.
     *
     * @deprecated The default Fusion version is now {@code 2.6} (see
     * {@link nextflow.fusion.FusionConfig}), so pinning it here is redundant. To target a
     * specific Fusion version, set the {@code fusion.targetVersion} config option instead.
     * This method will be removed in a future release.
     */
    @Deprecated
    protected void applyFusionDefaults() {
        final fusionConfig = session.config.fusion as Map
        if( fusionConfig!=null && !fusionConfig.containerConfigUrl ) {
            fusionConfig.put('targetVersion', DEFAULT_FUSION_VERSION)
        }
    }

    @Override
    void shutdown() {
        // Flush any pending batch jobs before terminating run
        session.error
        // an aborted joined run stays active, so tasks still queued would start in it
        if( givenRun && session.isAborted() )
            batchSubmitter?.discardPending = true
        batchSubmitter?.shutdown()
        terminateRun()
    }

    protected void createClient() {
        final seqera = new SeqeraConfig(session.config.seqera as Map ?: Collections.<String,Object>emptyMap())
        this.seqeraConfig = seqera.executor
        if (!seqeraConfig)
            throw new IllegalArgumentException("Missing Seqera executor configuration - make sure to specify 'seqera.executor' settings")
        // Get access token and refresh token from tower config (shares authentication with Platform)
        final towerConfig = session.config.tower as Map ?: Collections.emptyMap()
        this.client = new SchedClient(clientConfig(seqeraConfig, towerConfig))
    }

    /**
     * Maps the executor config onto the scheduler client config. Kept separate from
     * {@link #createClient()} so it can be exercised without a session — a test that rebuilds
     * this chain instead would pass just as happily with the wiring deleted.
     *
     * @param opts the resolved {@code seqera.executor} settings
     * @param towerConfig the {@code tower} config scope, which carries the shared credentials
     * @return the client configuration
     */
    protected static SchedClientConfig clientConfig(ExecutorOpts opts, Map towerConfig) {
        final accessToken = PlatformHelper.getAccessToken(towerConfig, SysEnv.get())
        final refreshToken = PlatformHelper.getRefreshToken(towerConfig, SysEnv.get())
        final platformUrl = PlatformHelper.getEndpoint(towerConfig, SysEnv.get())
        return SchedClientConfig.builder()
                .endpoint(opts.endpoint)
                .platformUrl(platformUrl)
                .accessToken(accessToken)
                .refreshToken(refreshToken)
                .retryConfig(opts.retryOpts())
                .requestTimeout(opts.httpOpts().requestTimeout())
                .connectTimeout(opts.httpOpts().connectTimeout())
                .build()
    }

    /**
     * Create the run, or join the one given through {@link #RUN_ID_ENV}, then start submitting tasks to it.
     * A given run carries none of the labels this executor computes, so the run label baseline stays
     * empty and every task sends its full set.
     */
    protected void createRun() {
        this.workflowId = session.workflowMetadata?.platform?.workflowId
        final given = SysEnv.get(RUN_ID_ENV)
        this.givenRun = given as boolean
        this.runId = given ?: submitRun()
        // publish the scheduler run id so the Tower observer can propagate it to Platform
        session.workflowMetadata?.platform?.setSchedRunId(runId)
        log.debug "[SEQERA] ${givenRun ? 'Joined' : 'Created'} run id: ${runId}; workflowId: '${workflowId}'"
        this.runPredictionModel = fetchRunPredictionModel()
        // abort the session on a fatal submit error
        this.batchSubmitter = new SeqeraBatchSubmitter(
            client,
            runId,
            seqeraConfig.batchFlushInterval,
            SeqeraBatchSubmitter.KEEP_ALIVE_INTERVAL,
            { Throwable t -> session.abort(t) }
        )
        this.batchSubmitter.start()
    }

    /**
     * Create the run from the executor config.
     *
     * @return the id of the created run
     */
    protected String submitRun() {
        final towerConfig = session.config.tower as Map ?: Collections.emptyMap()
        final workflowUrl = session.workflowMetadata?.platform?.workflowUrl
        final workspaceId = PlatformHelper.getWorkspaceId(towerConfig, SysEnv.get()) as Long
        final computeEnvId = PlatformHelper.getComputeEnvId(towerConfig, SysEnv.get()) ?: seqeraConfig.backend.computeEnvId

        computeRunResourceLabels()
        final pipeline = new PipelineV1b1()
                .workflowId(workflowId)
                .workflowUrl(workflowUrl)
                .workDir(session.workDir?.toUriString())
        final backend = new BackendV1b1()
                .type(SchemaMapperUtil.toBackendType(seqeraConfig.backend.type))
                .computeEnvId(computeEnvId)
                .region(seqeraConfig.backend.region)
                .additionalRegions(SchemaMapperUtil.toAdditionalRegions(seqeraConfig.backend.additionalRegions))
                .config(seqeraConfig.backend.config)
        final fusionMode = SchemaMapperUtil.toFusionMode(seqeraConfig.fusion.mode)
        // send the snapshot setting explicitly, true or false: when omitted the scheduler
        // falls back to the compute environment default, which can differ from `fusion.snapshots`
        final snapshot = isFusionEnabled() && FusionConfig.getConfig(session).snapshotsEnabled()
        final request = new CreateRunRequestV1b1()
                .name(session.runName)
                .workspaceId(workspaceId)
                .labels(runResourceLabels)
                .pipeline(pipeline)
                .backend(backend)
                .machine(SchemaMapperUtil.toMachine(seqeraConfig.machine))
                .scheduling(SchemaMapperUtil.toScheduling(seqeraConfig.scheduling))
                .fusion(new FusionV1b1().mode(fusionMode).snapshot(snapshot))
                .access(seqeraConfig.access.shell ? new AccessV1b1().shell(true) : null)
        log.debug "[SEQERA] Creating run: ${request}"
        return client.createRun(request).getId()
    }

    /**
     * Fetch the prediction model of the run as resolved by the scheduler. The run request
     * carries only the model set in the Nextflow config, while the scheduler fills a missing
     * one from the compute environment e.g. on Platform runs, therefore the configured value
     * alone does not tell whether the task resources may be adjusted.
     *
     * @return the run prediction model, or the configured one when the run cannot be fetched
     */
    protected String fetchRunPredictionModel() {
        try {
            final run = client.getRun(runId)?.getRun()
            if( run != null ) {
                final result = run.getScheduling()?.getPredictionModel()?.getValue()
                log.debug "[SEQERA] Run ${runId} prediction model: ${result}"
                return result
            }
        }
        catch( Exception e ) {
            log.warn "[SEQERA] Unable to fetch the prediction model of run ${runId} -- cause: ${e.message}", e
        }
        return seqeraConfig.scheduling?.predictionModel
    }

    protected synchronized void terminateRun() {
        if (!runId || runTerminated) {
            return
        }
        if( givenRun ) {
            // the launcher ends a run it created; ending it here would also stop this pipeline's own job
            log.debug "[SEQERA] Leaving run ${runId} to its launcher"
            return
        }
        final stopReason = truncate(session.fault?.report, 10_000)
        log.debug "[SEQERA] Terminating run: ${runId}; stopReason: ${stopReason}"
        client.terminateRun(runId, new TerminateRunRequestV1b1().stopReason(stopReason))
        runTerminated = true
        if( batchSubmitter ) batchSubmitter.runTerminated = true
        log.debug "[SEQERA] Run terminated"
    }

    /**
     * Terminate the run when the session is aborted, so that the scheduler cancels all its
     * tasks with a single request.
     *
     * On abort Nextflow kills the running tasks one at a time, and cancelling each with its own
     * request can take longer than the process has before it is killed (e.g. a Platform cancel),
     * leaving the tasks not reached yet running. Terminating the run cancels them all at once.
     * Only the first call sends the request; when it fails the tasks are cancelled one by one.
     *
     * @return {@code true} when the run is terminated, so a task needs no cancel request of its own
     */
    synchronized boolean terminateRunOnAbort() {
        if( !session.isAborted() )
            return false
        if( givenRun ) {
            // the run is not this executor's to end: cancel each task and send none still queued
            batchSubmitter?.discardPending = true
            return false
        }
        if( abortTerminated == null ) {
            try {
                terminateRun()
                abortTerminated = true
            }
            catch (Throwable t) {
                log.warn "[SEQERA] Failed to terminate run ${runId} -- tasks are cancelled one by one", t
                abortTerminated = false
            }
        }
        return abortTerminated
    }

    @Override
    protected TaskMonitor createTaskMonitor() {
        TaskPollingMonitor.create(session, config, name, 1000, Duration.of('10 sec'))
    }

    @Override
    TaskHandler createTaskHandler(TaskRun task) {
        return new SeqeraTaskHandler(task, this)
    }

    /**
     * @return {@code true} whenever the containerization is managed by the executor itself
     */
    boolean isContainerNative() {
        return true
    }

    @Override
    boolean isFusionEnabled() {
        return FusionHelper.isFusionEnabled(session)
    }

    /**
     * Lazily creates the run on first access, ensuring workflowId and labels
     * are available (they are set by TowerClient.onFlowCreate before tasks are submitted).
     */
    void ensureRunCreated() {
        if (runId) return
        synchronized (this) {
            if (runId) return
            createRun()
        }
    }

    SchedClient getClient() {
        return client
    }

    String getRunId() {
        return runId
    }

    String getRunPredictionModel() {
        return runPredictionModel
    }

    /**
     * The Platform workflow id for this run, used to build pipeline secret store references
     * ({@code tower-<workflowId>/<name>}). {@code null} when running without a Platform workflow
     * (bare scheduler), in which case secret references are not built.
     */
    String getWorkflowId() {
        return workflowId
    }

    /**
     * The Seqera executor is secret-native: pipeline secret values are resolved at the compute
     * edge (the scheduler backend), so Nextflow must not emit the local-store {@code source}
     * snippet. The task carries only the secret <em>reference</em>, never the value.
     */
    @Override
    boolean isSecretNative() {
        return true
    }

    Map<String,String> getRunResourceLabels() {
        return Collections.unmodifiableMap(runResourceLabels)
    }

    /**
     * Compute the run-level resource labels: the labels derived from the workflow metadata --
     * see {@link nextflow.Session#getAutoResourceLabels()} -- overlaid by the config-level
     * {@code process.resourceLabels}, which win on a key collision.
     *
     * This is the baseline {@link SeqeraTaskHandler} deltas the task labels against, therefore
     * it must hold *every* label the runtime merges into a task config: the auto labels are
     * injected into each {@link nextflow.processor.TaskConfig}, so a config-only baseline would
     * re-send all of them with every single task.
     */
    @PackageScope
    void computeRunResourceLabels() {
        this.runResourceLabels = Labels.merge(session.getAutoResourceLabels(), configResourceLabels())
    }

    /**
     * @return
     *      The config-level {@code process.resourceLabels}, coerced to strings. A dynamic
     *      (closure) value is skipped because it can only be resolved per-task
     */
    protected Map<String,String> configResourceLabels() {
        final processMap = session.config.process as Map
        final value = processMap?.get('resourceLabels')
        if( value instanceof Closure ) {
            log.debug "Skipping run-level process.resourceLabels: dynamic (closure) values are only resolved per-task"
            return Collections.<String,String>emptyMap()
        }
        return Labels.toStringMap(value)
    }

    SeqeraBatchSubmitter getBatchSubmitter() {
        return batchSubmitter
    }

    ExecutorOpts getSeqeraConfig() {
        return seqeraConfig
    }

    protected static String truncate(String value, int maxLen) {
        if (!value || value.length() <= maxLen)
            return value
        return value.take(maxLen) + '\n.. [TRUNCATED]'
    }
}
