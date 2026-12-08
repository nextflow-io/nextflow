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
import io.seqera.sched.api.schema.v1a1.CreateRunRequest
import io.seqera.sched.api.schema.v1a1.FusionMode
import io.seqera.sched.api.schema.v1a1.PipelineSpec
import io.seqera.sched.api.schema.v1a1.PredictionModel
import io.seqera.sched.client.SchedClient
import io.seqera.sched.api.schema.v1a1.TerminateRunRequest
import io.seqera.sched.client.SchedClientConfig
import nextflow.exception.AbortOperationException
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
     * The complete set of resource labels attached to the run -- the labels derived from the
     * workflow metadata plus the config-level {@code process.resourceLabels}. See
     * {@link #computeRunResourceLabels()}.
     */
    private volatile Map<String,String> runResourceLabels = Collections.<String,String>emptyMap()

    private SeqeraBatchSubmitter batchSubmitter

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

    protected void createRun() {
        final given = SysEnv.get(RUN_ID_ENV)
        if( given ) {
            joinRun(given)
            return
        }
        final towerConfig = session.config.tower as Map ?: Collections.emptyMap()
        final workflowId = session.workflowMetadata?.platform?.workflowId
        this.workflowId = workflowId
        final workflowUrl = session.workflowMetadata?.platform?.workflowUrl
        final workspaceId = PlatformHelper.getWorkspaceId(towerConfig, SysEnv.get()) as Long
        final computeEnvId = PlatformHelper.getComputeEnvId(towerConfig, SysEnv.get()) ?: seqeraConfig.computeEnvId

        computeRunResourceLabels()
        final predictionModel = seqeraConfig.predictionModel ? PredictionModel.fromValue(seqeraConfig.predictionModel) : null
        final fusionMode = seqeraConfig.fusionMode ? FusionMode.fromValue(seqeraConfig.fusionMode) : null
        final pipeline = new PipelineSpec()
                .workflowId(workflowId)
                .workflowUrl(workflowUrl)
                .workDir(session.workDir?.toUriString())
        final request = new CreateRunRequest()
                .provider(seqeraConfig.provider)
                .strategy(seqeraConfig.strategy)
                .region(seqeraConfig.region)
                .additionalRegions(SchemaMapperUtil.toAdditionalRegions(seqeraConfig.additionalRegions))
                .providerConfig(seqeraConfig.providerConfig)
                .name(session.runName)
                .machineRequirement(SchemaMapperUtil.toMachineRequirement(seqeraConfig.machineRequirement))
                .labels(runResourceLabels)
                .workspaceId(workspaceId)
                .pipeline(pipeline)
                .predictionModel(predictionModel)
                .schedulingRequirement(SchemaMapperUtil.toSchedulingRequirement(seqeraConfig.schedulingRequirement))
                .computeEnvId(computeEnvId)
                .shellEnabled(seqeraConfig.shellEnabled)
                .fusionMode(fusionMode)
        log.debug "[SEQERA] Creating run: ${request}"
        final response = client.createRun(request)
        this.runId = response.getRunId()
        // publish the scheduler run id so the Tower observer can propagate it to Platform
        session.workflowMetadata?.platform?.setSchedRunId(runId)
        log.debug "[SEQERA] Run created id: ${runId}; workflowId: '${workflowId}'; workflowUrl: '${workflowUrl}'"
        startBatchSubmitter()
    }

    /**
     * Submit the tasks to a run the launcher created. The run carries none of the labels this
     * executor computes, so the run label baseline stays empty and every task sends its full set.
     *
     * @param runId the id of the run to join
     */
    protected void joinRun(String runId) {
        this.workflowId = session.workflowMetadata?.platform?.workflowId
        this.runId = runId
        this.givenRun = true
        session.workflowMetadata?.platform?.setSchedRunId(runId)
        log.debug "[SEQERA] Joining run id: ${runId}; workflowId: '${workflowId}'"
        startBatchSubmitter()
    }

    private void startBatchSubmitter() {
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

    protected void terminateRun() {
        if (!runId) {
            return
        }
        if( givenRun ) {
            // the launcher ends a run it created; ending it here would also stop this pipeline's own job
            log.debug "[SEQERA] Leaving run ${runId} to its launcher"
            return
        }
        final stopReason = truncate(session.fault?.report, 10_000)
        log.debug "[SEQERA] Terminating run: ${runId}; stopReason: ${stopReason}"
        client.terminateRun(runId, new TerminateRunRequest().stopReason(stopReason))
        log.debug "[SEQERA] Run terminated"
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
