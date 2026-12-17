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

import java.math.RoundingMode
import java.nio.ByteBuffer
import java.nio.charset.StandardCharsets
import java.nio.file.Path
import java.time.Duration
import java.time.Instant
import java.time.temporal.ChronoUnit
import java.util.concurrent.ConcurrentHashMap
import java.util.concurrent.TimeoutException
import dev.failsafe.function.CheckedPredicate

import com.azure.compute.batch.BatchClient
import com.azure.compute.batch.BatchClientBuilder
import com.azure.compute.batch.models.AllocationState
import com.azure.compute.batch.models.AutoScaleRun
import com.azure.compute.batch.models.AutoUserScope
import com.azure.compute.batch.models.AutoUserSpecification
import com.azure.compute.batch.models.AzureFileShareConfiguration
import com.azure.compute.batch.models.BatchJobCreateParameters
import com.azure.compute.batch.models.BatchJobConstraints
import com.azure.compute.batch.models.BatchJobUpdateParameters
import com.azure.compute.batch.models.BatchNodeFillType
import com.azure.compute.batch.models.BatchPool
import com.azure.compute.batch.models.BatchPoolCreateParameters
import com.azure.compute.batch.models.BatchPoolInfo
import com.azure.compute.batch.models.BatchPoolState
import com.azure.compute.batch.models.BatchStartTask
import com.azure.compute.batch.models.BatchSupportedImage
import com.azure.compute.batch.models.BatchTask
import com.azure.compute.batch.models.BatchTaskConstraints
import com.azure.compute.batch.models.BatchTaskContainerSettings
import com.azure.compute.batch.models.BatchTaskCreateParameters
import com.azure.compute.batch.models.BatchTaskSchedulingPolicy
import com.azure.compute.batch.models.BatchContainerConfiguration
import com.azure.compute.batch.models.ContainerRegistryReference
import com.azure.compute.batch.models.ContainerType
import com.azure.compute.batch.models.ElevationLevel
import com.azure.compute.batch.models.ImageVerificationType
import com.azure.compute.batch.models.BatchVmImageReference
import com.azure.compute.batch.models.BatchMetadataItem
import com.azure.compute.batch.models.MountConfiguration
import com.azure.compute.batch.models.NetworkConfiguration
import com.azure.compute.batch.models.BatchAllTasksCompleteMode
import com.azure.compute.batch.models.OutputFile
import com.azure.compute.batch.models.OutputFileBlobContainerDestination
import com.azure.compute.batch.models.OutputFileDestination
import com.azure.compute.batch.models.OutputFileUploadCondition
import com.azure.compute.batch.models.OutputFileUploadConfig
import com.azure.compute.batch.models.ResourceFile
import com.azure.compute.batch.models.UserIdentity
import com.azure.compute.batch.models.VirtualMachineConfiguration
import com.azure.core.credential.AzureNamedKeyCredential
import com.azure.core.credential.TokenCredential
import com.azure.core.exception.ClientAuthenticationException
import com.azure.core.exception.HttpResponseException
import com.azure.core.http.rest.PagedIterable
import com.azure.identity.ClientSecretCredentialBuilder
import com.azure.identity.ManagedIdentityCredentialBuilder
import dev.failsafe.Failsafe
import dev.failsafe.RetryPolicy
import dev.failsafe.event.EventListener
import dev.failsafe.event.ExecutionAttemptedEvent
import dev.failsafe.function.CheckedSupplier
import groovy.json.JsonSlurper
import groovy.transform.CompileStatic
import groovy.transform.Memoized
import groovy.util.logging.Slf4j
import nextflow.Global
import nextflow.Session
import nextflow.cloud.azure.config.AzBatchOpts
import nextflow.cloud.azure.config.AzConfig
import nextflow.cloud.azure.config.AzFileShareOpts
import nextflow.cloud.azure.config.AzPoolOpts
import nextflow.cloud.azure.config.AzStartTaskOpts
import nextflow.cloud.azure.config.CopyToolInstallMode
import nextflow.cloud.azure.nio.AzPath
import nextflow.cloud.types.CloudMachineInfo
import nextflow.cloud.types.PriceModel
import nextflow.file.FileHelper
import nextflow.fusion.FusionHelper
import nextflow.fusion.FusionScriptLauncher
import nextflow.platform.ResourceLabelPolicy
import nextflow.processor.TaskRun
import nextflow.util.CacheHelper
import nextflow.util.MemoryUnit
import nextflow.util.MustacheTemplateEngine
import nextflow.util.Rnd
import reactor.core.publisher.Flux

/**
 * Implements Azure Batch operations for Nextflow executor
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Slf4j
@CompileStatic
class AzBatchService implements Closeable {

    static private final String AZCOPY_URL = 'https://github.com/nextflow-io/azcopy-tool/raw/linux_amd64_10.34.1/azcopy'

    static private final long _1GB = 1 << 30

    static final private Map<String,AzVmPoolSpec> allPools = new HashMap<>(50)

    AzConfig config

    Map<AzJobKey,String> allJobIds = new HashMap<>(50)

    private final Map<String,String> jobPoolIds = new ConcurrentHashMap<>()

    private final Map<String,Optional<String>> poolAllocationErrors = new ConcurrentHashMap<>()

    private final Map<String,Long> poolAllocationChecks = new ConcurrentHashMap<>()

    /**
     * Autoscale pools created by this run with the default formula, which can drop to
     * zero nodes when the first resize fails and no task samples are collected
     */
    private final Map<String,AutoScaleHistory> defaultFormulaPools = new ConcurrentHashMap<>()

    private static class AutoScaleHistory {
        Duration interval
        Instant lastEvaluation
        boolean stalled

        boolean repeatedFailure(AutoScaleRun run, boolean failed) {
            final time = run?.timestamp?.toInstant()
            if( time && lastEvaluation && time.isBefore(lastEvaluation) )
                return false
            final failure = failed && time && !run.error && noTaskSamples(run.results)
            // A fresh pool observation can show recovery even before the next evaluation.
            if( !time || time == lastEvaluation ) {
                if( !failure )
                    stalled = false
                return false
            }
            // Round to the nearest evaluation interval to allow for jitter without bridging a missed run.
            final repeated = failure && stalled && Duration.between(lastEvaluation, time).minus(interval).abs() < interval.dividedBy(2)
            lastEvaluation = time
            stalled = failure
            return repeated
        }

        private static boolean noTaskSamples(String results) {
            if( !results )
                return false
            final values = new HashMap<String,String>()
            for( String field : results.tokenize(';') ) {
                final pair = field.split('=', 2)
                if( pair.length != 2 || !pair[0] || !pair[1] || values.put(pair[0], pair[1]) != null )
                    return false
            }
            return values.get('$samples') == '0' && values.get('$tasks') == '0' && values.get('bootstrap') == '0'
        }
    }

    AzBatchService(AzBatchExecutor executor) {
        assert executor
        this.config = executor.azConfig
    }

    protected AzVmPoolSpec getPoolSpec(String poolId) {
        return allPools.get(poolId)
    }

    @Memoized
    protected BatchClient getClient() {
        createBatchClient()
    }

    /**
     * @return The available location codes
     */
    @Memoized
    List<String> listLocationNames() {
        // this has been generated with `az account list-locations` cli tool
        // it needs to be replaced by a proper API call
        final json = AzBatchService.class.getResourceAsStream('/nextflow/cloud/azure/az-locations.json')
        if( !json )
            throw new IllegalArgumentException("Unable to fetch Azure locations")
        final locs = (new JsonSlurper().parse(json) as List<Map>)
        return locs.collect {  (String)it.name }
    }

    @Memoized
    private List<Map> listAllVms(String location) {
        if( !location )
            throw new IllegalArgumentException("Missing Azure location parameter")
        final locationNames = listLocationNames()
        if( !locationNames.contains(location) )
            log.warn("No Azure location called '${location}' found")
        final json = AzBatchService.class.getResourceAsStream("/nextflow/cloud/azure/vm-list-size-${location}.json")
        if( !json ) {
            log.warn "Unable to find Azure VM names for location: $location"
            return Collections.emptyList()
        }

        final vmList = new JsonSlurper().parse(json) as List<Map>
        if ( vmList.isEmpty() )
            log.warn("No VM sizes found for Azure location: $location")
        return vmList
    }

    @Memoized
    List<String> listVmNames(String location) {
        return listAllVms(location).collect { it.name as String }
    }

    AzVmType guessBestVm(String location, int cpus, MemoryUnit mem, MemoryUnit disk, String family) {
        log.debug "[AZURE BATCH] guessing best VM given location=$location; cpus=$cpus; mem=$mem; family=$family"
        if( !family.contains('*') && !family.contains('?') )
            return findBestVm(location, cpus, mem, disk, family)

        // well this is a quite heuristic tentative to find a bigger instance to accommodate more tasks
        AzVmType result=null
        if( cpus<=4 ) {
            result = findBestVm(location, cpus*4, mem!=null ? mem*4 : null, disk!=null ? disk*4 : null, family)
            if( !result )
                result = findBestVm(location, cpus*2, mem!=null ? mem*2 : null, disk!=null ? disk*2 : null, family)
        }
        else if( cpus <=8 ) {
            result = findBestVm(location, cpus*2, mem!=null ? mem*2 : null, disk!=null ? disk*2 : null, family)
        }
        if( !result )
            result = findBestVm(location, cpus, mem, disk, family)
        return result
    }

    /**
     * Find the best VM matching the specified criteria
     *
     * @param location The azure location
     * @param cpus The requested number of cpus
     * @param mem The requested amount of memory. Can be null if no mem has been specified
     * @param allFamilies Comma separate list of Azure VM machine types, each value can also contain wildcard characters ie. `*` and `?`
     * @return The `AzVmType` instance that best accommodate the resource requirement
     */
    AzVmType findBestVm(String location, int cpus, MemoryUnit mem, MemoryUnit disk, String allFamilies) {
        def all = listAllVms(location)
        List<Tuple2<Double,String>> scores = []
        def list = allFamilies ? allFamilies.tokenize(',') : ['']
        for( String family : list ) {
            for( Map entry : all ) {
                if( !matchType(family, entry.name as String) )
                    continue
                def score = computeScore(cpus, mem, disk, entry)
                if( score > 0 ) {
                    scores << new Tuple2(score, entry.name as String)
                }
            }
        }
        def sortedScores = scores.sort { it[0] }
        log.debug "[AZURE BATCH] sortedScores: $sortedScores"
        return sortedScores ? getVmType(location, sortedScores.first()[1] as String) : null
    }

    protected boolean matchType(String family, String vmType) {
        if( !family )
            return true
        if( family.contains('*') )
            family = family.toLowerCase().replaceAll(/\*/,'.*')
        else if( family.contains('?') )
            family = family.toLowerCase().replaceAll(/\?/,'.{1}')

        return vmType =~ /(?i)^${family}$/
    }

    protected Double computeScore(int cpus, MemoryUnit mem, MemoryUnit disk, Map entry) {
        def vmCores = entry.numberOfCores as int
        double vmMemGb = (entry.memoryInMB as int) /1024
        double vmDiskGb = entry.resourceDiskSizeInMB ? (entry.resourceDiskSizeInMB as int) / 1024 : 0.0

        // If requested CPUs exceed available, disqualify
        if( cpus > vmCores )
            return null

        // If disk is requested but VM has no resource disk, disqualify
        if( disk && vmDiskGb == 0.0 )
            return null

        // Calculate weighted scores
        double score = 0.0

        // CPU score - heavily weight exact matches
        double cpuScore = Math.abs(cpus - vmCores)
        score += cpuScore * 10  // Give more weight to CPU match

        // Memory score if specified
        if( mem ) {
            double memGb = mem.toMega()/1024
            if( memGb > vmMemGb )
                return null
            double memScore = Math.abs(memGb - vmMemGb)
            score += memScore
        }

        // Disk score if specified
        if( disk ) {
            double diskGb = disk.toGiga()
            if( diskGb > vmDiskGb )
                return null
            double diskScore = Math.abs(diskGb - vmDiskGb) / 100  // Reduce disk impact
            score += diskScore
        }

        // Add a small fraction based on name length to uniqueify names
        // and  sort scores by VM name from smallest to largest
        // VM sizes with shorter names have fewer features and are less expensive
        score += 1-(1.0/entry.name.toString().length())

        // Round to 3 decimal places and return
        return new BigDecimal(score).setScale(3, RoundingMode.HALF_UP).doubleValue()
    }

    @Memoized
    AzVmType getVmType(String location, String vmName) {
        def vm = listAllVms(location).find { vmName.equalsIgnoreCase(it.name?.toString()) }
        if( !vm )
            throw new IllegalArgumentException("Unable to find size for VM name '$vmName' and location '$location'")

        new AzVmType(vm)
    }

    protected int computeSlots(int cpus, MemoryUnit mem, MemoryUnit disk, int vmCpus, MemoryUnit vmMem, MemoryUnit vmDisk) {
        // cpus requested should not exceed max cpus avail
        // Max slots is 256
        final cpuSlots = Collections.min([cpus, vmCpus, 256]) as int
        if( !mem || !vmMem )
            return cpuSlots

        //  mem requested should not exceed max mem avail
        final vmMemGb = vmMem.toGiga() as float
        final memGb = mem.toGiga() as float
        final mem0 = Math.min(memGb, vmMemGb)
        final nMemSlots = memSlots(mem0, vmMemGb, vmCpus)

        // If disk and vmDisk are not supplied, grab the max of cpuSlots and nMemSlots
        if ( !disk || !vmDisk)
            return Math.max(cpuSlots, nMemSlots)

        // Get slots based on disk usage
        final vmDiskGb = vmDisk.toGiga()
        final diskGb = disk.toGiga()
        final disk0 = Math.min(diskGb, vmDiskGb)
        final nDiskSlots = diskSlots(disk0, vmDiskGb, vmCpus)

        // Get maximum slots per VM based on CPU, memory, and disk
        return Collections.max([cpuSlots, nMemSlots, nDiskSlots])
    }

    protected int computeSlots(TaskRun task, AzVmPoolSpec pool) {
        computeSlots(
                task.config.getCpus(),
                task.config.getMemory(),
                task.config.getDisk(),
                pool.vmType.numberOfCores,
                pool.vmType.memory,
                pool.vmType.resourceDiskSize )
    }


    protected int memSlots(float memGb, float vmMemGb, int vmCpus) {
        BigDecimal result = memGb / (vmMemGb / vmCpus)
        log.debug("[AZURE BATCH] memSlots: memGb=${memGb}, vmMemGb=${vmMemGb}, vmCpus=${vmCpus}, result=${result}")
        result.setScale(0, RoundingMode.UP).intValue()
    }

    protected int diskSlots(float disk, float vmDisk, int vmCpus) {
        BigDecimal result = disk / (vmDisk / vmCpus)
        log.debug("[AZURE BATCH] diskSlots: disk=${disk}, vmDisk=${vmDisk}, vmCpus=${vmCpus}, result=${result}")
        result.setScale(0, RoundingMode.UP).intValue()
    }

    protected AzureNamedKeyCredential createBatchCredentialsWithKey() {
        log.debug "[AZURE BATCH] Creating Azure Batch client using shared key creddentials"

        if( !config.batch().endpoint )
            throw new IllegalArgumentException("Missing Azure Batch endpoint -- Specify it in the nextflow.config file using the setting 'azure.batch.endpoint'")
        if( !config.batch().accountName )
            throw new IllegalArgumentException("Missing Azure Batch account name -- Specify it in the nextflow.config file using the setting 'azure.batch.accountName'")
        if( !config.batch().accountKey )
            throw new IllegalArgumentException("Missing Azure Batch account key -- Specify it in the nextflow.config file using the setting 'azure.batch.accountKey'")

        return new AzureNamedKeyCredential(config.batch().accountName, config.batch().accountKey)
    }

    protected TokenCredential createBatchCredentialsWithServicePrincipal() {
        log.debug "[AZURE BATCH] Creating Azure Batch client using Service Principal credentials"

        return new ClientSecretCredentialBuilder()
                .tenantId(config.activeDirectory().tenantId)
                .clientId(config.activeDirectory().servicePrincipalId)
                .clientSecret(config.activeDirectory().servicePrincipalSecret)
                .build()
    }

    protected TokenCredential createBatchCredentialsWithManagedIdentity() {
        final clientId = config.managedIdentity().clientId
        final credential = new ManagedIdentityCredentialBuilder()
        if (clientId) {
            log.debug "[AZURE BATCH] Creating Azure Batch client using Managed Identity credentials - clientId: ${clientId}"
            credential.clientId(clientId)
        }
        else {
            log.debug '[AZURE BATCH] Creating Azure Batch client using Managed Identity credentials - not clientId provided'
        }
        return credential.build()
    }

    protected BatchClient createBatchClient() {
        log.debug "[AZURE BATCH] Executor options=${config.batch()}"

        final builder = new BatchClientBuilder()
        if( config.managedIdentity().isConfigured() )
            builder.credential( createBatchCredentialsWithManagedIdentity() )
        else if( config.activeDirectory().isConfigured() )
            builder.credential( createBatchCredentialsWithServicePrincipal() )
        else if( config.batch().endpoint || config.batch().accountKey || config.batch().accountName )
            builder.credential( createBatchCredentialsWithKey() )

        if( config.batch().endpoint )
            builder.endpoint(config.batch().endpoint)

        return builder.buildClient()
    }

    AzTaskKey submitTask(TaskRun task) {
        final poolId = getOrCreatePool(task)
        final jobId = getOrCreateJob(poolId, task)
        runTask(poolId, jobId, task)
    }

    BatchTask getTask(AzTaskKey key) {
        apply(() -> client.getTask(key.jobId, key.taskId))
    }

    void terminate(AzTaskKey key) {
        apply(() -> client.terminateTask(key.jobId, key.taskId))
    }

    CloudMachineInfo machineInfo(AzTaskKey key) {
        if( !key || !key.jobId )
            throw new IllegalArgumentException("Missing Azure Batch job id")
        final job = apply(() -> client.getJob(key.jobId))
        final poolId = job.poolInfo.poolId
        final AzVmPoolSpec spec = allPools.get(poolId)
        if( !spec )
            throw new IllegalStateException("Missing VM pool spec for pool id: $poolId")
        final type = spec.vmType.name
        if( !type )
            throw new IllegalStateException("Missing VM type for pool id: $poolId")
        new CloudMachineInfo(type: type, priceModel: PriceModel.standard, zone: config.batch().location)
    }

    synchronized String getOrCreateJob(String poolId, TaskRun task) {
        // Use the same job Id for the same Process,PoolId pair
        // The Pool is added to allow using different queue names (corresponding
        // a pool id) for the same process. See also
        // https://github.com/nextflow-io/nextflow/pull/5766
        final mapKey = new AzJobKey(task.processor, poolId)
        if( allJobIds.containsKey(mapKey)) {
            return allJobIds[mapKey]
        }
        final jobId = createJob0(poolId,task)
        // add to the map
        allJobIds[mapKey] = jobId
        jobPoolIds[jobId] = poolId
        return jobId
    }

    protected BatchJobConstraints createJobConstraints(nextflow.util.Duration time) {
        final constraints = new BatchJobConstraints()
        if (time && time.toMillis() > 0) {
            final long millis = time.toMillis()
            final java.time.Duration maxWallTime = java.time.Duration.ofMillis(millis)
            constraints.setMaxWallClockTime(maxWallTime)
        }
        return constraints
    }

    protected String createJob0(String poolId, TaskRun task) {
        log.debug "[AZURE BATCH] created job for ${task.processor.name} with pool ${poolId}"
        // create a batch job
        final jobId = makeJobId(task)
        final content = new BatchJobCreateParameters(jobId, new BatchPoolInfo(poolId: poolId))

        if (config.batch().jobMaxWallClockTime) {
            content.setConstraints(createJobConstraints(config.batch().jobMaxWallClockTime))
        }

        applyCreateJob(content)
        return jobId
    }

    protected void applyCreateJob(BatchJobCreateParameters content) {
        final maxRetries = config.batch().maxJobQuotaRetries
        final retryDelay = config.batch().jobQuotaRetryDelay

        // define retry condition for job quota errors
        final cond = new CheckedPredicate<? extends Throwable>() {
            @Override
            boolean test(Throwable t) {
                return t instanceof HttpResponseException && isJobQuotaError((HttpResponseException) t)
            }
        }

        final listener = new EventListener<ExecutionAttemptedEvent<Object>>() {
            @Override
            void accept(ExecutionAttemptedEvent<Object> event) throws Throwable {
                log.warn "Azure Batch active job quota reached - waiting ${retryDelay} before retry (attempt ${event.attemptCount} of ${maxRetries})"
            }
        }

        // create a retry policy with fixed delay for quota errors
        final policy = RetryPolicy.builder()
                .handleIf(cond)
                .withDelay(Duration.ofMillis(retryDelay.toMillis()))
                .withMaxAttempts(maxRetries + 1)
                .onRetry(listener)
                .build()

        try {
            Failsafe.with(policy).get(() -> { createJobRequest(content); return null })
        }
        catch (HttpResponseException e) {
            if (isJobQuotaError(e))
                throw new IllegalStateException("Azure Batch active job quota reached - exceeded maximum number of retries ($maxRetries). Consider increasing 'azure.batch.maxJobQuotaRetries' or reducing the number of concurrent jobs", e)
            throw e
        }
    }

    protected void createJobRequest(BatchJobCreateParameters content) {
        apply(() -> client.createJob(content))
    }

    protected boolean isJobQuotaError(HttpResponseException e) {
        if (e.response.statusCode != 409)
            return false
        if (e.message?.contains('ActiveJobAndScheduleQuotaReached'))
            return true
        return toString(e.response.body)?.contains('ActiveJobAndScheduleQuotaReached')
    }

    String makeJobId(TaskRun task) {
        final name = task
                .processor
                .name
                .trim()
                .replaceAll(/[^a-zA-Z0-9-_]+/,'_')

        final String key = "job-${Rnd.hex()}-${name}"
        // Azure batch job max len is 64 characters, however we keep it a bit shorter
        // because the jobId + taskId composition must be less then 100
        final MAX_LEN = 62i
        return key.size()>MAX_LEN ? key.substring(0,MAX_LEN) : key
    }

    protected BatchTaskCreateParameters createTask(String poolId, String jobId, TaskRun task) {
        assert poolId, 'Missing Azure Batch poolId argument'
        assert jobId, 'Missing Azure Batch jobId argument'
        assert task, 'Missing Azure Batch task argument'

        // Fusion with a node managed identity reads and writes the work dir itself, so no SAS is needed
        final sasless = useNodeIdentity()
        final sas = config.storage().sasToken
        if( !sas && !sasless )
            throw new IllegalArgumentException("Missing Azure Blob storage SAS token")

        final container = task.getContainer()
        if( !container )
            throw new IllegalArgumentException("Missing container image for process: $task.name")
        // every attempt of a task shares its hash: the work dir's attempt suffix (`-N`) keeps their ids
        // apart, since a failed task is kept in the job by default
        final attempt = FileHelper.getAttemptFromPath(task.workDir)
        final taskId = "nf-${task.hash.toString()}${attempt > 1 ? "-${attempt}" : ''}"
        // get the pool config
        final pool = getPoolSpec(poolId)
        if( !pool )
            throw new IllegalStateException("Missing Azure Batch pool spec with id: $poolId")

        // container settings
        String opts = ""
        // Add CPU and memory constraints if specified
        if( task.config.getCpus() )
            opts += "--cpu-shares ${task.config.getCpus() * 1024} "
        if( task.config.getMemory() )
            opts += "--memory ${task.config.getMemory().toMega()}m "

        // Mount host certificates for azcopy
        opts += "-v /etc/ssl/certs:/etc/ssl/certs:ro -v /etc/pki:/etc/pki:ro "

        // Add any shared volume mounts
        final shares = getShareVolumeMounts(pool)
        if( shares )
            opts += shares.join(' ') + ' '

        // Add custom container options
        if( task.config.getContainerOptions() )
            opts += task.config.getContainerOptions() + ' '

        // Handle Fusion settings
        final fusionEnabled = FusionHelper.isFusionEnabled((Session)Global.session)
        String fusionCmd = null
        if( fusionEnabled ) {
            // Create the FusionScriptLauncher from the TaskBean
            final taskBean = task.toTaskBean()
            final launcher = FusionScriptLauncher.create(taskBean, 'az')

            // Add container options
            opts += "--privileged "

            // Add all environment variables from the launcher
            final fusionEnv = launcher.fusionEnv()
            if( fusionEnv ) {
                for( Map.Entry<String,String> it : fusionEnv ) {
                    opts += "-e $it.key=$it.value "
                }
            }

            // Get the fusion submit command
            final List<String> cmdList = launcher.fusionSubmitCli(task)
            fusionCmd = cmdList ? String.join(' ', cmdList) : null
        }

        // Create container settings
        final containerOpts = new BatchTaskContainerSettings(container)
                .setContainerRunOptions(opts)

        // submit command line
        final String cmd = fusionEnabled && fusionCmd
                    ? fusionCmd
                    : "bash -o pipefail -c 'bash ${TaskRun.CMD_RUN} 2>&1 | tee ${TaskRun.CMD_LOG}'"
        // cpus and memory
        final slots = computeSlots(task, pool)
        // max wall time
        final constraints = taskConstraints(task)

        log.trace "[AZURE BATCH] Submitting task: $taskId, cpus=${task.config.getCpus()}, mem=${task.config.getMemory()?:'-'}, slots: $slots"
        return new BatchTaskCreateParameters(taskId, cmd)
                .setUserIdentity(userIdentity(pool.opts.privileged, pool.opts.runAs, AutoUserScope.TASK))
                .setContainerSettings(containerOpts)
                .setResourceFiles(sasless ? List.<ResourceFile>of() : resourceFileUrls(task, sas))
                .setOutputFiles(sasless ? List.<OutputFile>of() : outputFileUrls(task, sas))
                .setRequiredSlots(slots)
                .setConstraints(constraints)
    }

    /**
     * Create task constraints based on the task configuration
     *
     * @param task The task run to create constraints for
     * @return The BatchTaskConstraints object
     */
    protected BatchTaskConstraints taskConstraints(TaskRun task) {
        final constraints = new BatchTaskConstraints()
        if( task.config.getTime() )
            constraints.setMaxWallClockTime( Duration.of(task.config.getTime().toMillis(), ChronoUnit.MILLIS) )
        return constraints
    }

    AzTaskKey runTask(String poolId, String jobId, TaskRun task) {
        final taskToAdd = createTask(poolId, jobId, task)
        apply(() -> client.createTask(jobId, taskToAdd))
        return new AzTaskKey(jobId, taskToAdd.getId())
    }

    protected List<String> getShareVolumeMounts(AzVmPoolSpec spec) {
        assert spec!=null
        final shares = config.storage().getFileShares()
        if( !shares )
            return Collections.<String>emptyList()

        // get the file share root
        final mountPath = spec.opts?.getFileShareRootPath()
        if ( !mountPath )
            throw new IllegalArgumentException("Missing FileShareRootPath for pool: ${spec.poolId}")

        final result = new ArrayList(shares.size())
        for( Map.Entry<String, AzFileShareOpts> it : shares ) {
            result.add("-v ${mountPath}/${it.key}:${it.value.mountPath}:rw")
        }
        return result
    }

    /**
     * Whether Fusion runs with a node managed identity, so tasks need no SAS token
     */
    protected boolean useNodeIdentity() {
        return FusionHelper.isFusionEnabled((Session)Global.session)
            && (config.storage().nodeIdentity || config.batch().poolIdentityClientId)
    }

    protected List<ResourceFile> resourceFileUrls(TaskRun task, String sas) {
        final cmdRun = (AzPath) task.workDir.resolve(TaskRun.CMD_RUN)
        final cmdScript = (AzPath) task.workDir.resolve(TaskRun.CMD_SCRIPT)
        final cmdInfile = (AzPath) task.workDir.resolve(TaskRun.CMD_INFILE)

        final resFiles = new ArrayList(10)

        if( config.batch().copyToolInstallMode == CopyToolInstallMode.task ) {
            log.trace "[AZURE BATCH] installing azcopy as task resource"
            resFiles << new ResourceFile()
                    .setHttpUrl(AZCOPY_URL)
                    .setFilePath('.nextflow-bin/azcopy')
        }

        resFiles << new ResourceFile()
                .setHttpUrl(AzHelper.toHttpUrl(cmdRun, sas))
                .setFilePath(TaskRun.CMD_RUN)

        resFiles << new ResourceFile()
                .setHttpUrl(AzHelper.toHttpUrl(cmdScript, sas))
                .setFilePath(TaskRun.CMD_SCRIPT)

        if( task.stdin ) {
            resFiles << new ResourceFile()
                    .setHttpUrl(AzHelper.toHttpUrl(cmdInfile, sas))
                    .setFilePath(TaskRun.CMD_INFILE)
        }

        return resFiles
    }

    protected List<OutputFile> outputFileUrls(TaskRun task, String sas) {
        List<OutputFile> result = new ArrayList<>(20)
        result << destFile(TaskRun.CMD_EXIT, task.workDir, sas)
        result << destFile(TaskRun.CMD_LOG, task.workDir, sas)
        result << destFile(TaskRun.CMD_OUTFILE, task.workDir, sas)
        result << destFile(TaskRun.CMD_ERRFILE, task.workDir, sas)
        result << destFile(TaskRun.CMD_SCRIPT, task.workDir, sas)
        result << destFile(TaskRun.CMD_RUN, task.workDir, sas)
        result << destFile(TaskRun.CMD_STAGE, task.workDir, sas)
        result << destFile(TaskRun.CMD_TRACE, task.workDir, sas)
        result << destFile(TaskRun.CMD_ENV, task.workDir, sas)
        return result
    }

    protected OutputFile destFile(String localPath, Path targetDir, String sas) {
        log.debug "Task output path: $localPath -> ${targetDir.toUriString()}"
        def target = targetDir.resolve(localPath)
        final dest = new OutputFileBlobContainerDestination(AzHelper.toContainerUrl(targetDir,sas))
                .setPath(target.subpath(1,target.nameCount).toString())

        return new OutputFile(localPath, new OutputFileDestination().setContainer(dest), new OutputFileUploadConfig(OutputFileUploadCondition.TASK_COMPLETION))
    }

    protected BatchSupportedImage getImage(AzPoolOpts opts) {
        PagedIterable<BatchSupportedImage> images = apply(() -> client.listSupportedImages())

        final available = new ArrayList<String>()
        for (BatchSupportedImage it : images) {
            available.add("${it.imageReference.publisher}:${it.imageReference.offer}:${it.nodeAgentSkuId}:${it.osType}:${it.verificationType}".toString())
            if( !it.nodeAgentSkuId.equalsIgnoreCase(opts.sku) )
                continue
            if( it.osType != opts.osType )
                continue
            if( !opts.allowUnverifiedImages && it.verificationType != ImageVerificationType.VERIFIED )
                continue
            if( !it.imageReference.publisher.equalsIgnoreCase(opts.publisher) )
                continue
            if( it.imageReference.offer.equalsIgnoreCase(opts.offer) )
                return it
        }

        log.debug "[AZURE BATCH] No VM image matching sku=$opts.sku; publisher=$opts.publisher; offer=$opts.offer; OS type=$opts.osType; allow unverified images=${opts.allowUnverifiedImages} - supported images: $available"
        throw new IllegalStateException("Cannot find a matching VM image with publisher=$opts.publisher; offer=$opts.offer; OS type=$opts.osType; allow unverified images=${opts.allowUnverifiedImages}")
    }

    protected BatchVmImageReference customImageReference(AzPoolOpts opts) {
        return new BatchVmImageReference().setVirtualMachineImageId(opts.virtualMachineImageId)
    }

    protected AzVmPoolSpec specFromPoolConfig(String poolId) {

        def opts = config.batch().pool(poolId)
        def name = opts ? opts.vmType : getPool(poolId)?.vmSize
        if( !name )
            throw new IllegalArgumentException("Cannot find Azure Batch config for pool: $poolId")
        if( !opts )
            opts = new AzPoolOpts(vmType: name)

        def type = getVmType(config.batch().location, name)
        if( !type )
            throw new IllegalArgumentException("Cannot find Azure Batch VM type '$poolId' - Check pool definition $poolId in the Nextflow config file")

        return new AzVmPoolSpec(poolId: poolId, vmType: type, opts: opts)
    }

    protected AzVmPoolSpec specFromAutoPool(TaskRun task) {
        // define a stable pool name
        final loc = config.batch().location
        if( !loc )
            throw new IllegalArgumentException("Missing Azure Batch location")

        final opts = config.batch().autoPoolOpts()
        final mem = task.config.getMemory()
        final cpus = task.config.getCpus()
        final disk = task.config.getDisk()
        final type = task.config.getMachineType() ?: opts.vmType
        if( !type )
            throw new IllegalArgumentException("Missing Azure Batch VM type for task '${task.name}'")

        final vmType = guessBestVm(loc, cpus, mem, disk, type)
        if( !vmType ) {
            def msg = "Cannot find a VM for task '${task.name}' matching these requirements: type=$type, cpus=${cpus}, mem=${mem?:'-'}, location=${loc}"
            throw new IllegalArgumentException(msg)
        }

        // normalise the auto-derived labels for the Azure Batch metadata syntax; the labels
        // declared by the process are applied verbatim. Note: the pool id is derived from this
        // map, therefore a label changing at each run implies a new auto-pool at each run
        final metadata = task.config.getResourceLabels(ResourceLabelPolicy.AZURE)
        final key = CacheHelper.hasher([vmType.name, opts, metadata]).hash().toString()
        final poolId = "nf-pool-$key-$vmType.name"
        return new AzVmPoolSpec(poolId: poolId, vmType: vmType, opts: opts, metadata: metadata)
    }

    /**
     * Resize error codes that are transient/retryable. A pool carrying only these
     * errors can recover on the next resize, so submission should not be blocked.
     * Compared case-insensitively.
     */
    private static final List<String> TRANSIENT_RESIZE_ERROR_CODES = ['AllocationTimedout', 'AllocationFailed']

    private static final Duration POOL_ALLOCATION_CHECK_INTERVAL = Duration.ofMinutes(1)

    protected void checkPool(BatchPool pool, AzVmPoolSpec spec) {
        if( pool.state != BatchPoolState.ACTIVE ) {
            throw new IllegalStateException("Azure Batch pool '${pool.id}' not in active state")
        }
        final resizeError = resizeError(pool)
        if( resizeError ) {
            throw new IllegalStateException(resizeError)
        }
        if( pool.taskSlotsPerNode != spec.vmType.numberOfCores ) {
            throw new IllegalStateException("Azure Batch pool '${pool.id}' slots per node does not match the VM num cores (slots: ${pool.taskSlotsPerNode}, cores: ${spec.vmType.numberOfCores})")
        }
    }

    /**
     * @return A message describing the pool resize errors when they leave the pool without
     *      any node and cannot be recovered, or {@code null} otherwise
     */
    protected String resizeError(BatchPool pool, boolean repeatedFailure = false) {
        if( !pool.resizeErrors || pool.currentDedicatedNodes!=0 || pool.currentLowPriorityNodes!=0 )
            return null
        // Azure Batch persists the last resize error on the pool and only clears it on the next resize.
        // For a steady autoscale pool carrying only transient errors, a pending task is what triggers
        // a fresh resize (which clears the stale error), so do not block recovery.
        if( !repeatedFailure && isRecoverableResizeError(pool) ) {
            log.warn "Azure Batch pool '${pool.id}' has recoverable resize errors and no agents; waiting for a fresh resize - ${pool.resizeErrors*.code}"
            return null
        }
        final errors = pool.resizeErrors.collect { it.message ? "${it.code}: ${it.message}".toString() : it.code }
        return "Azure Batch pool '${pool.id}' has resize errors and no agents are available - ${errors.join('; ')}"
    }

    /**
     * Check whether the pool of a queued task failed to allocate any node.
     *
     * Fixed-size pools are checked because they never retry a failed resize. Autoscale pools can
     * still grow once quota or capacity frees up, so they are skipped, except a pool created by
     * this run with the default formula that never allocated a node and settled at a zero target.
     * The pool is looked up at most once per {@link #POOL_ALLOCATION_CHECK_INTERVAL} until the
     * outcome is known, then it is kept for the rest of the run and shared by all tasks on that pool.
     *
     * @return The pool resize error message, or {@code null} when the task can keep waiting
     */
    String poolAllocationError(AzTaskKey key) {
        final poolId = jobPoolIds.get(key.jobId)
        if( !poolId )
            return null
        final known = poolAllocationErrors.get(poolId)
        if( known != null )
            return known.orElse(null)
        final now = System.currentTimeMillis()
        final last = poolAllocationChecks.get(poolId)
        if( last!=null && now - last < getPoolAllocationCheckInterval().toMillis() )
            return null
        poolAllocationChecks.put(poolId, now)
        final pool = fetchPoolQuietly(poolId)
        final history = defaultFormulaPools.get(poolId)
        if( !pool || (history && pool.isEnableAutoScale() == null) ) {
            if( history )
                history.stalled = false
            return null
        }
        boolean repeatedFailure = false
        if( pool.isEnableAutoScale() ) {
            if( !history || pool.currentDedicatedNodes!=0 || pool.currentLowPriorityNodes!=0 ) {
                poolAllocationErrors.put(poolId, Optional.empty())
                return null
            }
            // the default formula retries one node during the first intervals, so wait for a zero target
            final zeroTarget = pool.targetDedicatedNodes==0 && pool.targetLowPriorityNodes==0
            repeatedFailure = history.repeatedFailure(pool.autoScaleRun, zeroTarget && pool.resizeErrors && isRecoverableResizeError(pool))
            if( !zeroTarget )
                return null
        }
        // a pool just created is still resizing, check it again later
        if( pool.allocationState != AllocationState.STEADY )
            return null
        final error = resizeError(pool, repeatedFailure)
        // an autoscale pool with only transient errors may still resize, check it again later
        if( error || !pool.isEnableAutoScale() )
            poolAllocationErrors.put(poolId, Optional.ofNullable(error))
        return error
    }

    protected Duration getPoolAllocationCheckInterval() {
        return POOL_ALLOCATION_CHECK_INTERVAL
    }

    protected BatchPool fetchPoolQuietly(String poolId) {
        try {
            return getPool(poolId)
        }
        catch( Exception e ) {
            log.debug "[AZURE BATCH] Unable to fetch pool '$poolId' - ${e.message}"
            return null
        }
    }

    /**
     * A resize error is recoverable when the pool can clear it on its own: it is autoscale-enabled
     * (so a new task will trigger a fresh resize), it is steady (not currently resizing/stopping),
     * and every recorded resize error is a transient/retryable code.
     */
    protected boolean isRecoverableResizeError(BatchPool pool) {
        return pool.isEnableAutoScale() &&
                pool.allocationState == AllocationState.STEADY &&
                pool.resizeErrors?.every { err -> TRANSIENT_RESIZE_ERROR_CODES.any { it.equalsIgnoreCase(err.code) } }
    }

    protected void checkPoolId(String poolId) {
        if( !poolId.matches(/^[\w\-]+$/) )
            throw new IllegalArgumentException("Invalid Azure Batch pool Id '$poolId' - It can only contain alphanumeric, hyphen and underscore characters")
    }

    protected AzVmPoolSpec specForTask(TaskRun task) {
        String poolId = null
        if( !config.batch().autoPoolMode ) {
            // the process queue is used as poolId
            poolId = task.config.queue as String
            if( !poolId ) {
                throw new IllegalArgumentException("No Azure Batch pool was specified for task '${task.name}' - Either specify the pool name using the 'queue' directive or enable the 'autoPoolMode' option")
            }
            // sanity check
            checkPoolId(poolId)
            // check if cached
            if( allPools.containsKey(poolId) ) {
                return allPools.get(poolId)
            }
        }

        return poolId
                ? specFromPoolConfig(poolId)
                : specFromAutoPool(task)

    }

    synchronized String getOrCreatePool(TaskRun task) {

        final spec = specForTask(task)
        if( spec && allPools.containsKey(spec.poolId) )
            return spec.poolId

        // check existence and create if needed
        log.debug "[AZURE BATCH] Checking VM pool id=$spec.poolId; size=$spec.vmType"
        def pool = getPool(spec.poolId)
        if( !pool ) {
            if( config.batch().canCreatePool() ) {
                safeCreatePool(spec)
            }
            else {
                throw new IllegalArgumentException("Can't find Azure Batch pool '$spec.poolId' - Make sure it exists or set `allowPoolCreation=true` in the nextflow config file")
            }
        }
        else {
            checkPool(pool, spec)
        }

        // add to the list of pool ids
        allPools[spec.poolId] = spec

        return spec.poolId
    }


    protected BatchPool getPool(String poolId) {
        try {
            return apply(() -> client.getPool(poolId))
        }
        catch (IllegalArgumentException | ClientAuthenticationException e) {
            throw e
        }
        catch (HttpResponseException e) {
            if( e.response?.statusCode == 404 )
                return null
            throw e
        }
    }

    protected VirtualMachineConfiguration poolVmConfig(AzPoolOpts opts) {
        /**
         * A container configuration must be provided for a task to run in a specific container.
         * Such container can be pre-fetched on VM creation or when running the task
         *
         * https://github.com/MicrosoftDocs/azure-docs/blob/master/articles/batch/batch-docker-container-workloads.md#:~:text=Run%20container%20applications%20on%20Azure,compatible%20containers%20on%20the%20nodes.
         */
        final containerConfig = new BatchContainerConfiguration(ContainerType.DOCKER_COMPATIBLE)
        final registryOpts = config.registry()

        if( registryOpts && registryOpts.isConfigured() ) {
            final containerRegistries = new ArrayList<ContainerRegistryReference>(1)
            containerRegistries << new ContainerRegistryReference()
                    .setRegistryServer(registryOpts.server)
                    .setUsername(registryOpts.userName)
                    .setPassword(registryOpts.password)
            containerConfig.setContainerRegistries(containerRegistries)
            log.debug "[AZURE BATCH] Connecting Azure Batch pool to Container Registry '$registryOpts.server'"
        }

        final BatchVmImageReference imageRef
        final String nodeAgentSkuId
        if( opts.virtualMachineImageId ) {
            imageRef = customImageReference(opts)
            nodeAgentSkuId = opts.sku
            log.debug "[AZURE BATCH] Using custom VM image from Compute Gallery: $opts.virtualMachineImageId (node agent SKU: $nodeAgentSkuId)"
        }
        else {
            final image = getImage(opts)
            imageRef = image.imageReference
            nodeAgentSkuId = image.nodeAgentSkuId
        }

        new VirtualMachineConfiguration(imageRef, nodeAgentSkuId)
                .setContainerConfiguration(containerConfig)
    }


    protected BatchStartTask createStartTask(AzStartTaskOpts opts) {
        log.trace "AzStartTaskOpts: ${opts}"
        final resourceFiles = new ArrayList<ResourceFile>()
        String script = opts.script

        // If enabled, prepend the azcopy installer to the start task command
        if( config.batch().getCopyToolInstallMode() == CopyToolInstallMode.node ) {
            final install = 'chmod +x azcopy && mkdir -p \$AZ_BATCH_NODE_SHARED_DIR/bin/ && cp azcopy \$AZ_BATCH_NODE_SHARED_DIR/bin/'
            // Group the user script so a failed install skips all of it, not just its first line.
            // The newline before } keeps trailing comments and heredocs in the user script safe.
            script = script ? "${install} && {\n${script}\n}".toString() : install
            resourceFiles << new ResourceFile()
                .setHttpUrl(AZCOPY_URL)
                .setFilePath('azcopy')
        }

        // If there is no start task contents we return a null to indicate no start task
        if( !script ) {
            return null
        }

        // Batch doesn't run the command line in a shell, so wrap everything in a single bash -c
        final combinedScript = script.replace(/'/, /'\''/)
        return new BatchStartTask("bash -c '${combinedScript}'".toString())
            .setResourceFiles(resourceFiles)
            .setUserIdentity(userIdentity(opts.privileged, null, AutoUserScope.POOL))
    }

    protected void createPool(AzVmPoolSpec spec) {

        final poolParams = new BatchPoolCreateParameters(spec.poolId, spec.vmType.name)
                .setVirtualMachineConfiguration(poolVmConfig(spec.opts))
                // same as the number of cores
                // maximum of 256, which is the limit on Azure Batch
                // https://docs.microsoft.com/en-us/azure/batch/batch-parallel-node-tasks
                .setTaskSlotsPerNode(Math.min(256, spec.vmType.numberOfCores))

        final startTask = createStartTask(spec.opts.startTask)
        if( startTask ) {
            poolParams .setStartTask(startTask)
        }

        // resource labels
        if( spec.metadata ) {
            final metadata = spec.metadata.collect { name, value ->
                new BatchMetadataItem(name, value)
            }
            poolParams.setMetadata(metadata)
        }

        // virtual network
        if( spec.opts.virtualNetwork )
            poolParams.setNetworkConfiguration( new NetworkConfiguration().setSubnetId(spec.opts.virtualNetwork) )

        // scheduling policy
        if( spec.opts.schedulePolicy ) {
            final pol = BatchNodeFillType.fromString(spec.opts.schedulePolicy)
            if( !pol ) throw new IllegalArgumentException("Unknown Azure Batch scheduling policy: ${spec.opts.schedulePolicy}")
            poolParams.setTaskSchedulingPolicy( new BatchTaskSchedulingPolicy(pol) )
        }

        // mount points
        if ( config.storage().fileShares ) {
            List<MountConfiguration> mountConfigs = new ArrayList(config.storage().fileShares.size())
            config.storage().fileShares.each {
                if (it.key) {
                    final String accountName = config.storage().accountName
                    final endpoint = "https://${config.storage().accountName}.file.core.windows.net/${it.key}" as String
                    final accountKey = config.storage().accountKey
                    final shareConfig = new AzureFileShareConfiguration( accountName, accountKey, endpoint, it.key )
                            .setMountOptions(it.value.mountOptions)

                    mountConfigs << new MountConfiguration().setAzureFileShareConfiguration(shareConfig)
                } else {
                    throw new IllegalArgumentException("Cannot mount a null File Share")
                }
            }
            poolParams.setMountConfiguration(mountConfigs)
        }

        // autoscale
        if( spec.opts.autoScale ) {
            log.debug "Creating autoscale pool with id: ${spec.poolId}; vmCount=${spec.opts.vmCount}; maxVmCount=${spec.opts.maxVmCount}; interval=${spec.opts.scaleInterval}"
            final interval = spec.opts.scaleInterval.seconds as int
            poolParams
                    .setEnableAutoScale(true)
                    .setAutoScaleEvaluationInterval( Duration.of(interval, ChronoUnit.SECONDS) )
                    .setAutoScaleFormula(scaleFormula(spec.opts))
        }
        else if( spec.opts.lowPriority ) {
            log.debug "Creating low-priority pool with id: ${spec.poolId}; vmCount=${spec.opts.vmCount};"
            poolParams
                    .setTargetLowPriorityNodes(spec.opts.vmCount)
        }
        else  {
            log.debug "Creating fixed pool with id: ${spec.poolId}; vmCount=${spec.opts.vmCount};"
            poolParams
                    .setTargetDedicatedNodes(spec.opts.vmCount)
        }

        apply(() -> client.createPool(poolParams))
    }

    protected void safeCreatePool(AzVmPoolSpec spec) {
        try {
            createPool(spec)
            if( spec.opts?.autoScale && !spec.opts.scaleFormula )
                defaultFormulaPools.put(spec.poolId, new AutoScaleHistory(interval: Duration.ofSeconds(spec.opts.scaleInterval.seconds)))
        }
        catch (HttpResponseException e) {
            if (e.response.statusCode == 409 && toString(e.response.body)?.contains("PoolExists")) {
                log.debug "[AZURE BATCH] Pool '${spec.poolId}' already exists (ignoring creation request)"
                return
            }
            throw e
        }
    }

    protected String toString(Flux<ByteBuffer> body) {
        body
            .map(byteBuffer -> StandardCharsets.UTF_8.decode(byteBuffer).toString())
            .collectList()  // Collects all strings into a List<String>
            .map(list -> String.join("", list)) // Joins the list into a single string
            .block()
    }

    protected String scaleFormula(AzPoolOpts opts) {
        final target = opts.lowPriority ? 'TargetLowPriorityNodes' : 'TargetDedicatedNodes'
        // https://docs.microsoft.com/en-us/azure/batch/batch-automatic-scaling
        final DEFAULT_FORMULA = """
            // Get pool lifetime since creation.
            lifespan = time() - time("{{poolCreationTime}}");
            interval = TimeInterval_Minute * {{scaleInterval}};

            // Compute the target nodes based on pending tasks.
            // \$PendingTasks == The sum of \$ActiveTasks and \$RunningTasks
            \$samples = \$PendingTasks.GetSamplePercent(interval);
            \$tasks = \$samples < 70 ? max(0, \$PendingTasks.GetSample(1)) : max( \$PendingTasks.GetSample(1), avg(\$PendingTasks.GetSample(interval)));
            \$targetVMs = \$tasks > 0 ? \$tasks : max(0, \$TargetDedicatedNodes/2);
            targetPoolSize = max(0, min(\$targetVMs, {{maxVmCount}}));

            // For first interval deploy 1 node, for other intervals scale up/down as per tasks.
            // A failed first resize leaves no task samples, so retry one node for two more intervals.
            bootstrap = \$PendingTasks.Count() == 0 && \$CurrentDedicatedNodes == 0 && \$CurrentLowPriorityNodes == 0 && lifespan < interval * 3;
            \$${target} = lifespan < interval ? {{vmCount}} : (bootstrap ? 1 : targetPoolSize);
            \$NodeDeallocationOption = taskcompletion;
            """.stripIndent(true)

        final scaleFormula = opts.scaleFormula ?: DEFAULT_FORMULA
        final vars = poolCreationBindings(opts, Instant.now())
        final result = new MustacheTemplateEngine().render(scaleFormula, vars)
        log.debug "Pool autoscale formula:\n$result"
        return result
    }

    protected Map poolCreationBindings(AzPoolOpts opts, Instant time) {
        final vars = new HashMap<String, String>()
        vars.scaleInterval = opts.scaleInterval.minutes
        vars.vmCount = opts.vmCount
        vars.maxVmCount = opts.maxVmCount
        vars.poolCreationTime = time.truncatedTo(ChronoUnit.MICROS).toString()
        return vars
    }

    void deleteTask(AzTaskKey key) {
        apply(() -> client.deleteTask(key.jobId, key.taskId))
    }

    /**
     * Set all jobs to terminate on completion.
     */
    protected void terminateJobs() {
        for( String jobId : allJobIds.values() ) {
            try {
                log.trace "Setting Azure job ${jobId} to terminate on completion"

                final job = apply(() -> client.getJob(jobId))
                final poolInfo = job.poolInfo

                final jobParameter = new BatchJobUpdateParameters()
                        .setAllTasksCompleteMode(BatchAllTasksCompleteMode.TERMINATE_JOB)
                        .setPoolInfo(poolInfo)

                apply(() -> client.updateJob(jobId, jobParameter))
            }
            catch (HttpResponseException e) {
                if (e.response.statusCode == 409) {
                    log.debug "Azure Batch job ${jobId} already terminated, skipping termination"
                } else {
                    log.warn "Unable to terminate Azure Batch job ${jobId} - Status: ${e.response.statusCode}, Reason: ${e.message ?: e}"
                }
            }
        }
    }

    protected void cleanupJobs() {
        for( String jobId : allJobIds.values() ) {
            try {
                log.trace "Deleting Azure job ${jobId}"
                apply(() -> client.beginDeleteJob(jobId).waitForCompletion())
            }
            catch (Exception e) {
                log.warn "Unable to delete Azure Batch job ${jobId} - Reason: ${e.message ?: e}"
            }
        }
    }

    protected void cleanupPools() {
        for( String poolId : allPools.keySet() ) {
            try {
                apply(() -> client.beginDeletePool(poolId).waitForCompletion())
            }
            catch (Exception e) {
                log.warn "Unable to delete Azure Batch pool ${poolId} - Reason: ${e.message ?: e}"
            }
        }
    }

    protected UserIdentity userIdentity(boolean  privileged, String runAs, AutoUserScope scope) {
        UserIdentity identity = new UserIdentity()
        if (runAs) {
            identity.setUsername(runAs)
        } else  {
            identity.setAutoUser(new AutoUserSpecification()
                    .setElevationLevel(privileged ? ElevationLevel.ADMIN : ElevationLevel.NON_ADMIN)
                    .setScope(scope))
        }
        return identity
    }

    @Override
    void close() {
        // terminate all jobs to prevent them from occupying quota
        if( config.batch().terminateJobsOnCompletion ) {
            terminateJobs()
        }

        // delete all jobs
        if( config.batch().deleteJobsOnCompletion ) {
            cleanupJobs()
        }

        // delete all autopools
        if( config.batch().canCreatePool() && config.batch().deletePoolsOnCompletion ) {
            cleanupPools()
        }
    }

    /**
     * Creates a retry policy using the configuration specified by {@link nextflow.cloud.azure.config.AzRetryConfig}
     *
     * @param cond A predicate that determines when a retry should be triggered
     * @return The {@link RetryPolicy} instance
     */
    protected <T> RetryPolicy<T> retryPolicy(CheckedPredicate<? extends Throwable> cond) {
        final cfg = config.retryConfig()
        final listener = new EventListener<ExecutionAttemptedEvent<T>>() {
            @Override
            void accept(ExecutionAttemptedEvent<T> event) throws Throwable {
                log.debug("Azure TooManyRequests response error - attempt: ${event.attemptCount}; reason: ${event.lastException.message}")
            }
        }
        return RetryPolicy.<T>builder()
                .handleIf(cond)
                .withBackoff(cfg.delay.toMillis(), cfg.maxDelay.toMillis(), ChronoUnit.MILLIS)
                .withMaxAttempts(cfg.maxAttempts)
                .withJitter(cfg.jitter)
                .onRetry(listener)
                .build()
    }

    final private static List<Integer> RETRY_CODES = List.of(408, 429, 500, 502, 503, 504)

    /**
     * Carry out the invocation of the specified action using a retry policy
     * when {@code TooManyRequests} Azure Batch error is returned
     *
     * @param action A {@link CheckedSupplier} instance modeling the action to be performed in a safe manner
     * @return The result of the supplied action
     */
    protected <T> T apply(CheckedSupplier<T> action) {
        // define the retry condition
        final cond = new CheckedPredicate<? extends Throwable>() {
            @Override
            boolean test(Throwable t) {
                if( t instanceof HttpResponseException && t.response.statusCode in RETRY_CODES )
                    return true
                if( t instanceof IOException || t.cause instanceof IOException )
                    return true
                if( t instanceof TimeoutException || t.cause instanceof TimeoutException )
                    return true
                return false
            }
        }
        // create the retry policy object
        final policy = retryPolicy(cond)
        // apply the action with
        return Failsafe.with(policy).get(action)
    }
}
