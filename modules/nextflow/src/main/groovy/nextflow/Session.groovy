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

package nextflow

import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.Paths
import java.util.concurrent.ConcurrentLinkedQueue
import java.util.concurrent.CountDownLatch
import java.util.concurrent.ExecutorService
import java.util.concurrent.Executors
import java.util.concurrent.LinkedBlockingQueue
import java.util.concurrent.RejectedExecutionException
import java.util.concurrent.ThreadPoolExecutor
import java.util.concurrent.TimeUnit
import java.util.concurrent.atomic.AtomicBoolean
import java.util.function.Consumer

import com.google.common.hash.HashCode
import groovy.transform.CompileDynamic
import groovy.transform.CompileStatic
import groovy.transform.Memoized
import groovy.transform.PackageScope
import groovy.util.logging.Slf4j
import groovyx.gpars.dataflow.operator.DataflowProcessor
import groovyx.gpars.scheduler.Scheduler
import nextflow.cache.CacheDB
import nextflow.cache.CacheFactory
import nextflow.conda.CondaConfig
import nextflow.config.Manifest
import nextflow.container.AppleContainerConfig
import nextflow.container.ApptainerConfig
import nextflow.container.CharliecloudConfig
import nextflow.container.ContainerConfig
import nextflow.container.DockerConfig
import nextflow.container.PodmanConfig
import nextflow.container.SarusConfig
import nextflow.container.ShifterConfig
import nextflow.container.SingularityConfig
import nextflow.container.SmolVmConfig
import nextflow.dag.DAG
import nextflow.dataflow.engine.Backpressure
import nextflow.exception.AbortOperationException
import nextflow.exception.AbortRunException
import nextflow.exception.AbortSignalException
import nextflow.exception.IllegalConfigException
import nextflow.exception.MissingLibraryException
import nextflow.exception.ScriptCompilationException
import nextflow.executor.ExecutorFactory
import nextflow.extension.CH
import nextflow.extension.FilesEx
import nextflow.file.FileHelper
import nextflow.file.FilePorter
import nextflow.platform.AutoLabels
import nextflow.plugin.Plugins
import nextflow.processor.ErrorStrategy
import nextflow.processor.TaskFault
import nextflow.processor.TaskHandler
import nextflow.processor.TaskProcessor
import nextflow.script.BaseScript
import nextflow.script.ProcessFactory
import nextflow.script.ScriptBinding
import nextflow.script.ScriptFile
import nextflow.script.ScriptMeta
import nextflow.script.ScriptRunner
import nextflow.script.WorkflowMetadata
import nextflow.script.dsl.ProcessConfigBuilder
import nextflow.spack.SpackConfig
import nextflow.trace.LogObserver
import nextflow.trace.TraceObserver
import nextflow.trace.TraceObserverFactory
import nextflow.trace.TraceObserverFactoryV2
import nextflow.trace.TraceObserverV2
import nextflow.trace.TraceRecord
import nextflow.trace.WorkflowStatsObserver
import nextflow.trace.event.FilePublishEvent
import nextflow.trace.event.TaskEvent
import nextflow.trace.event.WorkflowOutputEvent
import nextflow.util.Barrier
import nextflow.util.ClassLoaderFactory
import nextflow.util.CustomThreadFactory
import nextflow.util.Duration
import nextflow.util.HistoryFile
import nextflow.util.LoggerHelper
import nextflow.util.NameGenerator
import nextflow.util.SysHelper
import nextflow.util.ThreadPoolManager
import nextflow.util.Threads
import org.apache.commons.lang3.exception.ExceptionUtils
import sun.misc.Signal
import sun.misc.SignalHandler
/**
 * Holds the information on the current execution
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Slf4j
@CompileStatic
class Session implements ISession {

    /**
     * Keep a list of all processor created
     */
    final Collection<DataflowProcessor> allOperators = new ConcurrentLinkedQueue<>()

    final List<Closure> igniters = new ArrayList<>(20)

    /**
     * True once the initial dataflow graph has been released. Components created
     * afterwards (for example request-scoped tool invocations) must start
     * immediately instead of being appended to an ignition list that has already
     * been consumed.
     */
    private volatile boolean dataflowNetworkFired

    /**
     * Creates process executors
     */
    ExecutorFactory executorFactory

    /**
     * Script binding
     */
    ScriptBinding binding

    /**
     * Params that were specified on the command line.
     */
    Map cliParams

    /**
     * Params that were specified in the configuration.
     */
    Map configParams

    /**
     * Holds the configuration object
     */
    Map config

    /**
     * Enable / disable tasks result caching
     */
    boolean cacheable

    /**
     * whenever it has been launched in resume mode
     */
    boolean resumeMode

    /**
     * The folder where workflow outputs are stored
     */
    Path outputDir

    /**
     * Output format for workflow outputs
     */
    String outputFormat

    /**
     * The folder where tasks temporary files are stored
     */
    Path workDir

    /**
     * Bucket work directory for cloud based executors
     */
    Path bucketDir

    /**
     * The folder where the main script is contained
     */
    Path baseDir

    /**
     * The pipeline script name (without parent path)
     */
    String scriptName

    /**
     * The main script object
     */
    BaseScript script

    /**
     * Mnemonic name of this run instance
     */
    String runName

    /**
     * Enable stub run mode
     */
    boolean stubRun

    /**
     * Enable preview mode
     */
    boolean preview

    /**
     * Folder(s) containing libs and classes to be added to the classpath
     */
    List<Path> libDir

    /**
     * List files that concurrent on the session configuration
     */
    List<Path> configFiles

    String profile

    String commandLine

    /*
     * Project repository commit ID
     */
    String commitId

    /*
     * Disable the upload of project 'bin' directory when using cloud executor
     */
    boolean disableRemoteBinDir

    /**
     * Suppress all output from pipeline script
     */
    boolean quiet

    /**
     * Enable debugging mode
     */
    boolean debug

    /**
     * Defines the cloud path where store cache meta-data.
     *
     * Resolved in the constructor rather than in {@link #init}, because {@code CloudCacheFactory}
     * reads it while the cache is being built. It therefore derives from the CONFIGURED work dir and
     * does not follow a factory that writes a different one back into the session -- consistent,
     * since such a factory is itself the cloud cache and does not read this.
     */
    Path cloudCachePath

    /**
     * Local path where script generated classes are saved
     */
    private Path classesDir

    private Path binDir

    private Map<String,Path> binEntries = [:]

    /**
     * The unique identifier of this session
     */
    private UUID uniqueId

    private DAG dag

    private Backpressure backpressure

    private CacheDB cache

    private Barrier processesBarrier = new Barrier()

    private Barrier monitorsBarrier = new Barrier()

    private volatile boolean failOnIgnore

    private volatile boolean cancelled

    private volatile boolean aborted

    private volatile boolean terminated

    private volatile ExecutorService execService

    /** Orchestration pool for agent tasks; lazily created -- see {@link #getAgentExecService}. */
    private volatile ExecutorService agentExecService

    private volatile ExecutorService prepareExecService

    /** Pool for operator closures that call processes; lazily created -- see {@link #getClosureExecService}. */
    private volatile ExecutorService closureExecService

    private final Object prepareLock = new Object()

    private boolean prepareShutdown

    private volatile TaskFault fault

    private volatile Throwable error

    private final AtomicBoolean shutdownInitiated = new AtomicBoolean(false)

    /**
     * Released by the thread running the shutdown once it has completed, including the error
     * notification when the shutdown is triggered by {@link #abort(java.lang.Throwable)}
     */
    private final CountDownLatch shutdownCompleted = new CountDownLatch(1)

    /**
     * The thread running the shutdown i.e. the one that won the {@link #shutdownInitiated} race
     */
    private volatile Thread shutdownThread

    /**
     * Max time the main thread waits for a shutdown running on another thread before letting the
     * JVM exit. The default covers the Seqera Platform completion request, which is retried with
     * backoff and can take minutes on a slow network, while still bounding the wait when an
     * observer is stuck. Configurable via {@code NXF_SHUTDOWN_TIMEOUT}
     */
    @PackageScope
    Duration shutdownTimeout = shutdownTimeout0()

    private Queue<Runnable> shutdownCallbacks = new ConcurrentLinkedQueue<>()

    private int poolSize

    @Deprecated
    private List<TraceObserver> observersV1 = Collections.emptyList()

    private List<TraceObserverV2> observersV2 = Collections.emptyList()

    private Closure errorAction

    private boolean statsEnabled

    private WorkflowMetadata workflowMetadata

    private WorkflowStatsObserver statsObserver

    private FilePorter filePorter

    boolean getStatsEnabled() { statsEnabled }

    private String dumpHashes

    private List<String> dumpChannels

    String getDumpHashes() { dumpHashes }

    List<String> getDumpChannels() { dumpChannels }

    TaskFault getFault() { fault }

    Throwable getError() { error }

    WorkflowStatsObserver getStatsObserver() { statsObserver }

    WorkflowMetadata getWorkflowMetadata() { workflowMetadata }

    Path getClassesDir() { classesDir }

    ScriptBinding.ParamsMap getParams() { binding.getParams() }

    String resolvedConfig

    boolean ansiLog

    boolean agentLog

    boolean disableJobsCancellation

    LogObserver logObserver

    FilePorter getFilePorter() { filePorter }

    /**
     * Creates a new session with an 'empty' (default) configuration
     */
    Session() {
        create(new LinkedHashMap(10))
    }


    /**
     * Create a new session given the configuration specified
     *
     * @param config
     */
    Session(Map obj) {
        final config = obj instanceof ConfigObject ? obj.toMap() : obj
        create(config)
    }

    /**
     * @return The current session {@link UUID}
     */
    UUID getUniqueId() { uniqueId }

    /**
     * @return The session max number of thread allowed
     */
    int getPoolSize() { poolSize }

    /**
     * @return The dataflow backpressure, or {@code null} when not enabled
     */
    Backpressure getBackpressure() { backpressure }

    CacheDB getCache() { cache }

    /**
     * Open this run's cache. A separate method so a test can substitute a factory that writes back
     * into the session the way a real one may — see {@link CacheFactory#newInstance}.
     */
    protected CacheDB createCache() {
        return CacheFactory.create(uniqueId, runName).open()
    }

    /**
     * Creates a new session using the configuration properties provided
     *
     * @param binding
     */
    private void create( Map config ) {
        assert config != null

        this.config = config
        this.dumpHashes = config.dumpHashes
        this.dumpChannels = (List<String>)config.dumpChannels
        this.binding = new ScriptBinding()

        // -- poor man session object dependency injection
        Global.setSession(this)
        Global.setConfig(config)
        // -- init static structs
        NF.init()

        // -- cacheable flag
        cacheable = config.cacheable == null || config.cacheable.toString()=='true'

        // -- sets resumeMode and uniqueId
        if( config.resume ) {
            resumeMode = true
            uniqueId = UUID.fromString(config.resume as String)
        }
        else {
           uniqueId = systemEnv.get('NXF_UUID') ? UUID.fromString(systemEnv.get('NXF_UUID')) : UUID.randomUUID()
        }
        log.debug "Session UUID: $uniqueId"

        // -- set the run name
        this.runName = config.runName ?: NameGenerator.next()
        log.debug "Run name: $runName"

        // -- dry run
        this.stubRun = config.stubRun

        // -- preview
        this.preview = config.preview

        // -- normalize taskConfig object
        if( config.process == null ) config.process = [:]
        if( config.env == null ) config.env = [:]

        if( !config.poolSize ) {
            final cpus = Runtime.getRuntime().availableProcessors()
            config.poolSize = cpus==1 ? 2 : cpus
        }

        // -- set the thread pool size
        this.poolSize = config.poolSize as int
        log.debug "Executor pool size: ${poolSize}"
        log.debug "Dataflow pool size: ${Scheduler.getPoolSize() ?: 'default'}"

        // -- DAG object
        this.dag = new DAG()

        // -- dataflow backpressure
        final highWater = Backpressure.highWater(poolSize)
        if( highWater > 0 ) {
            this.backpressure = new Backpressure(this, highWater)
            onShutdown { backpressure.shutdown() }
        }
        else
            log.debug "Dataflow backpressure disabled"

        // -- init output dir
        this.outputDir = FileHelper.toCanonicalPath(config.outputDir ?: 'results')
        this.outputFormat = config.outputFormat

        // -- init work dir
        this.workDir = FileHelper.toCanonicalPath(config.workDir ?: 'work')
        this.setLibDir( config.libDir as String )

        // -- init cloud cache path
        this.cloudCachePath = cloudCachePath(config.cloudcache as Map, workDir)

        // -- file porter config
        this.filePorter = new FilePorter(this)

    }

    protected Path cloudCachePath(Map cloudcache, Path workDir) {
        if( !cloudcache?.enabled )
            return null
        final String path = cloudcache.path
        final result = path ? FileHelper.asPath(path) : workDir
        if( result.scheme !in ['s3','az','gs'] ) {
            throw new IllegalArgumentException("Storage path not supported by Cloud-cache - offending value: '${result}'")
        }
        return result
    }

    /**
     * Initialize the session workDir, libDir, baseDir and scriptName variables
     */
    Session init( ScriptFile scriptFile, List<String> args=null, Map<String,?> cliParams=null, Map<String,?> configParams=null ) {

        // -- create the cache FIRST: a factory may resolve a work dir of its own and write it back
        //    here (see CacheFactory.newInstance), so whatever is derived from `workDir` has to be
        //    derived BELOW this line -- the work dir creation, the observers, the WorkflowMetadata
        //    snapshot -- or `workflow.workDir` reports a directory the tasks never use. The one
        //    deliberate exception is `cloudCachePath`, which the constructor resolves from the
        //    CONFIGURED work dir because CloudCacheFactory reads it while the cache is being built;
        //    see its field. SessionTest locks this ordering.
        cache = createCache()
        try {
            return init0(scriptFile, args, cliParams, configParams)
        }
        catch( Throwable t ) {
            // Everything below createCache() can throw -- the work dir may be unwritable, an observer
            // factory may abort -- and ScriptRunner calls init() OUTSIDE the try that later closes the
            // session, so an abort here would leave the cache open. For the default cache that means a
            // LevelDB index already truncated by open() and never closed; for a plugin cache it means
            // whatever that cache holds. Close it and let the original failure propagate.
            try { cache?.close() }
            catch( Exception e ) { log.debug "Unable to close the cache after a failed session init -- ${e.message}" }
            cache = null
            throw t
        }
    }

    private Session init0( ScriptFile scriptFile, List<String> args, Map<String,?> cliParams, Map<String,?> configParams ) {

        if(!workDir.mkdirs())
            throw new AbortOperationException("Cannot create work-dir '${FilesEx.toUriString(workDir)}' -- Make sure you have write permissions or specify a different directory by using the `-w` command line option")
        log.debug "Work-dir: ${workDir.toUriString()} [${FileHelper.getPathFsType(workDir)}]"

        if( config.bucketDir ) {
            this.bucketDir = config.bucketDir as Path
            log.debug "Bucket-dir: ${bucketDir.toUriString()}"
        }

        if( scriptFile ) {
            // the folder that contains the main script
            this.setBaseDir(scriptFile.main.parent)
            // set the script name attribute
            this.setScriptName(scriptFile.main.name)
        }

        // set the byte-code target directory
        this.disableRemoteBinDir = (config.executor as Map)?.disableRemoteBinDir as boolean
        this.classesDir = FileHelper.createLocalDir()
        this.executorFactory = new ExecutorFactory(Plugins.manager)
        this.observersV2 = createObserversV2()
        this.observersV1 = createObserversV1()
        this.statsEnabled = observersV1.any { ob -> ob.enableMetrics() } || observersV2.any { ob -> ob.enableMetrics() }
        this.workflowMetadata = new WorkflowMetadata(this, scriptFile)

        // configure script params
        this.cliParams = cliParams
        this.configParams = configParams
        binding.setParams( (Map)config.params )
        binding.setArgs( new ScriptRunner.ArgsList(args) )


        return this
    }

    Session setBinding(ScriptBinding binding ) {
        this.binding = binding
        return this
    }

    ProcessFactory newProcessFactory(BaseScript script) {
        new ProcessFactory(script, this)
    }

    /**
     * Create the required trace observers based on the given CLI and config options.
     */
    @PackageScope
    List<TraceObserver> createObserversV1() {
        final result = new ArrayList<TraceObserver>(10)
        for( TraceObserverFactory f : Plugins.getExtensions(TraceObserverFactory) ) {
            log.debug "Observer factory: ${f.class.simpleName}"
            result.addAll(f.create(this))
        }
        return result
    }

    @PackageScope
    List<TraceObserverV2> createObserversV2() {
        final result = new ArrayList<TraceObserverV2>(10)
        this.statsObserver = new WorkflowStatsObserver(this)
        result.add(statsObserver)
        for( TraceObserverFactoryV2 f : Plugins.getExtensions(TraceObserverFactoryV2) ) {
            log.debug "Observer factory (v2): ${f.class.simpleName}"
            result.addAll(f.create(this))
        }
        return result
    }

    /*
     * intercepts interruption signal i.e. CTRL+C
     * - on the first invoke session#abort
     * - on third force termination with System#exit
     */
    private void registerSignalHandlers() {

        int c = 0
        final ctrl_c = { Signal sig ->
            switch( ++c ) {
                case 1: abort(new AbortSignalException(sig)); println ''; break
                case 2: println "One more CTRL+C to force exit"; break
                default: log.info 'Adieu'; System.exit(1)
            }

        } as SignalHandler

        // -- abort session handler
        final abort_h = { Signal sig -> abort(new AbortSignalException(sig)) } as SignalHandler

        // -- register handlers
        Signal.handle( new Signal("INT"), ctrl_c)
        Signal.handle( new Signal("TERM"), abort_h)
        Signal.handle( new Signal("HUP"), abort_h)
    }

    void addIgniter( Closure action )  {
        igniters.add(action)
    }

    /**
     * Schedule a dataflow processor during graph construction, or start it
     * immediately when it was created after network ignition.
     */
    void addProcessorIgniter( Closure action ) {
        synchronized( igniters ) {
            if( !dataflowNetworkFired ) {
                igniters.add(action)
                return
            }
        }
        action.call()
    }

    void fireDataflowNetwork(boolean preview=false) {
        checkConfig()
        notifyFlowBegin()

        // bridge any dataflow queue into a broadcast channel
        CH.broadcast()

        // compute the processes fed by each source
        backpressure?.connect(dag)

        if( preview ) {
            terminated = true
        }
        else {
            callIgniters()
        }
    }

    private void callIgniters() {
        synchronized( igniters ) {
            dataflowNetworkFired = true
        }
        log.debug "Igniting dataflow network (${igniters.size()})"
        for( Closure action : igniters ) {
            try {
                action.call()
            }
            catch( Exception e ) {
                log.error(e.message ?: "Failed to ignite dataflow network", e)
                abort(e)
                break
            }
        }
    }

    /**
     * Dump the current dataflow network listing
     * the status of active processes and operators
     * for debugging purpose
     */
    String dumpNetworkStatus() {
        try {
            def msg = dag.dumpActiveNodes()
            msg ? "The following nodes are still active:\n" + msg : null
        }
        catch( Exception e ) {
            log.debug "Unexpected error while dumping DAG status", e
            return null
        }
    }

    Session start() {
        log.debug "Session start"

        // register shut-down cleanup hooks
        registerSignalHandlers()

        // create tasks executor
        execService = Threads.useVirtual()
                ? Executors.newVirtualThreadPerTaskExecutor()
                : Executors.newFixedThreadPool(poolSize)

        // signal start to trace observers
        notifyFlowCreate()

        return this
    }

    /**
     * The ORCHESTRATION pool, distinct from {@link #execService}.
     *
     * <p>{@code execService} is the local executor's RUN pool, and every population that draws from
     * it is already bounded by {@link nextflow.processor.LocalPollingMonitor}'s cpu gate -- which is
     * why sizing it to the core count has always been correct.
     *
     * <p>An agent breaks that invariant by construction. It is not compute but an ORCHESTRATOR: its
     * body blocks waiting on the tool sub-tasks it dispatches, and it is admitted by
     * {@link nextflow.processor.AgentPollingMonitor}, which deliberately applies no cpu or capacity
     * throttle. Sharing one pool therefore creates a dependency edge from a pool member to another
     * member of the SAME pool -- the textbook deadlock: enough blocked orchestrators and no thread
     * is left to run the sub-tasks that would release them. No size fixes it, because the number of
     * concurrent agents is unbounded.
     *
     * <p>So orchestration gets its own pool, and the invariant that makes this deadlock-free at ANY
     * size is directional:
     *
     * <blockquote>an orchestration thread may block on the execution pool;
     * an execution thread must never block on the orchestration pool.</blockquote>
     *
     * <p>The dependency crosses a pool boundary in one direction only, so there is no cycle to
     * close.
     *
     * <p>A CACHED pool, deliberately: threads are created on demand, reused while warm and reaped
     * after 60s, with no ceiling. The JDK recommends exactly this shape here -- direct handoff
     * "avoids lockups when handling sets of requests that might have internal dependencies", and
     * "generally require unbounded maximumPoolSizes to avoid rejection". A ceiling would not make
     * the pool safer: at the ceiling the excess QUEUES, and a queued task that a blocked thread is
     * waiting for is the same deadlock in a different costume. What bounds agent concurrency is
     * {@code maxForks} on the agent itself (see {@link nextflow.agent.AgentConfig#DEFAULT_MAX_FORKS}),
     * which caps admission BEFORE any thread is demanded -- the right layer, and a knob that also
     * answers the provider's rate limit.
     *
     * <p>Created lazily: a run with no agents allocates nothing.
     */
    synchronized ExecutorService getAgentExecService() {
        if( agentExecService == null ) {
            log.debug "Creating agent orchestration pool"
            agentExecService = Threads.useVirtual()
                    ? Executors.newVirtualThreadPerTaskExecutor()
                    : Executors.newCachedThreadPool(new CustomThreadFactory('nf-agent'))
        }
        return agentExecService
    }

    /**
     * The maximum number of closures that can be in progress when using platform threads
     */
    static private final int MAX_CLOSURE_THREADS = 1_000

    /**
     * The pool that executes the operator closures that call processes, see
     * {@link nextflow.dataflow.ops.ProcessMapOp}.
     *
     * A closure holds its thread while it waits for a task, so it must not use a dataflow
     * thread or a thread of {@link #execService}, which are needed to complete the task.
     * The tasks never wait for a closure, so any number of threads is safe from deadlock:
     * when all threads are in use, the remaining closures wait in the queue.
     */
    synchronized ExecutorService getClosureExecService() {
        if( closureExecService == null ) {
            log.debug "Creating operator closure pool"
            if( Threads.useVirtual() ) {
                closureExecService = Executors.newVirtualThreadPerTaskExecutor()
            }
            else {
                final pool = new ThreadPoolExecutor(
                        MAX_CLOSURE_THREADS, MAX_CLOSURE_THREADS,
                        60, TimeUnit.SECONDS,
                        new LinkedBlockingQueue<Runnable>(),
                        new CustomThreadFactory('nf-closure') )
                pool.allowCoreThreadTimeOut(true)
                closureExecService = pool
            }
        }
        return closureExecService
    }

    /**
     * The pool that prepares the tasks of the processes off the dataflow threads, see
     * {@link nextflow.processor.TaskProcessor#invokeTask}. The concurrency is bounded by
     * the forks of the process operators. Created lazily, and never again once shut down.
     */
    ExecutorService getPrepareExecService() {
        final result = prepareExecService
        if( result != null )
            return result
        synchronized (prepareLock) {
            if( prepareExecService == null ) {
                if( prepareShutdown )
                    throw new RejectedExecutionException("Task preparation pool is shut down")
                log.debug "Creating task preparation pool"
                prepareExecService = Threads.useVirtual()
                        ? Executors.newVirtualThreadPerTaskExecutor()
                        : Executors.newCachedThreadPool(new CustomThreadFactory('nf-prepare'))
            }
            return prepareExecService
        }
    }

    ScriptBinding getBinding() { binding }

    @Memoized
    ClassLoader getClassLoader() {
        ClassLoaderFactory.create(getLibDir())
    }

    Barrier getBarrier() { monitorsBarrier }

    /**
     * The folder where script binaries file are located, by default the folder 'bin'
     * in the script base directory
     */
    Path getBinDir() { binDir }

    Map<String,Path> getBinEntries() { binEntries ?: Collections.<String,Path>emptyMap() }

    void setBaseDir( Path baseDir ) {
        this.baseDir = baseDir

        def path = baseDir.resolve('bin')
        if( path.exists() && path.isDirectory() ) {
            this.binDir = path
            this.binEntries = findBinEntries(path)
        }
        else {
            log.debug "Script base path does not exist or is not a directory: ${path}"
        }
    }

    protected Map<String,Path> findBinEntries(Path path) {
        Map<String,Path> result = new LinkedHashMap(10)
        path
                .listFiles { file -> Files.isExecutable(file) }
                .each { Path file -> result.put(file.name,file)  }
        return result
    }

    void setLibDir( String str ) {

        if( !str ) return

        def files = str.split( File.pathSeparator ).collect { String it -> Paths.get(it) }
        if( !files ) return

        libDir = []
        for( Path file : files ) {
            if( !file.exists() )
                throw new MissingLibraryException("Cannot find specified library: ${file.complete()}")

            libDir << file
        }
    }

    List<Path> getLibDir() {
        if( libDir )
            return libDir

        libDir = []
        def localLib = baseDir ? baseDir.resolve('lib') : Paths.get('lib')
        if( localLib.exists() ) {
            log.debug "Using default localLib path: $localLib"
            libDir << localLib
        }
        return libDir
    }

    Map getConfigEnv() {
        if( !config.env )
            return Collections.emptyMap()
        if( config.env instanceof Map )
            return new LinkedHashMap((Map)config.env)
        throw new IllegalStateException("Not a valid config env object: $config.env")
    }

    Manifest getManifest() {
        if( !config.manifest )
            return new Manifest()
        if( config.manifest instanceof Map )
            return new Manifest(config.manifest as Map)
        else {
            log.warn "Invalid config manifest definition [${this.getClass().getName()}]"
            return new Manifest()
        }
    }

    /**
     * Await the termination of all processors
     */
    void await() {
        log.debug "Session await"
        processesBarrier.awaitCompletion()
        log.debug "Session await > all processes finished"
        terminated = true
        monitorsBarrier.awaitCompletion()
        log.debug "Session await > all barriers passed"
        if( !aborted ) {
            joinAllOperators()
            log.trace "Session > all operators finished"
        }
    }

    void destroy() {
        boolean interrupted = false
        try {
            log.trace "Session > destroying"
            // wait for a shutdown started by another thread (e.g. an abort) to complete before
            // shutting down the thread pools: when the session is aborted they are shut down hard,
            // which interrupts their threads, and the abort may be running on one of them
            awaitShutdown()
            // clear the interrupt flag, if any, so the cleanup below does not fail with
            // ClosedByInterruptException - it is restored once the session is destroyed
            interrupted = Thread.interrupted()
            // shutdown thread pools
            finalizePoolManager?.shutdownOrAbort(aborted,this)
            publishPoolManager?.shutdownOrAbort(aborted,this)
            // invoke shutdown callbacks
            try {
                shutdown0()
            }
            finally {
                releaseShutdown()
            }
            // wait for a shutdown started by another thread in the meantime, unless interrupted already
            if( !interrupted ) {
                awaitShutdown()
                interrupted = Thread.interrupted()
            }
            log.trace "Session > after cleanup"
            // shutdown executors
            executorFactory?.shutdown()
            executorFactory = null
            // shutdown executor service
            execService?.shutdown()
            execService = null
            agentExecService?.shutdown()
            agentExecService = null
            // a closure can still be waiting for a task when the run was aborted
            closureExecService?.shutdownNow()
            synchronized (prepareLock) {
                prepareShutdown = true
                prepareExecService?.shutdown()
            }
            log.trace "Session > executor shutdown"

            // -- close db
            cache?.close()

            // -- cleanup script classes dir
            classesDir?.deleteDir()
        }
        finally {
            // -- update the history file
            if( !HistoryFile.disabled() && HistoryFile.DEFAULT.exists() ) {
                HistoryFile.DEFAULT.update(runName,isSuccess())
            }
            log.trace "Session destroyed"
            if( interrupted )
                Thread.currentThread().interrupt()
        }
    }

    final protected void joinAllOperators() {
        int attempts=0

        while( allOperators.size() ) {
            if( attempts++>0 )
                log.debug "This looks weird, attempt number $attempts to join pending operators"

            final itr = allOperators.iterator()
            while( itr.hasNext() ) {
                final op = itr.next()
                op.join()
                itr.remove()
            }
        }
    }

    final protected void shutdown0() {
        // guard against adding shutdown hooks after shutdown, or calling shutdown more than once
        if( !shutdownInitiated.compareAndSet(false, true) )
            return
        shutdownThread = Thread.currentThread()
        log.trace "Invoking ${shutdownCallbacks.size()} shutdown callbacks"
        while( shutdownCallbacks.size() ) {
            final hook = shutdownCallbacks.poll()
            try {
                hook.run()
            }
            catch( Exception e ) {
                log.debug "Failed to execute shutdown hook: ${hook.class.name}", e
            }
        }

        // -- invoke observers completion handlers
        notifyFlowComplete()
    }

    /**
     * Release the threads waiting in {@link #awaitShutdown()}. Only the thread that ran the
     * shutdown can release it
     */
    private void releaseShutdown() {
        if( Thread.currentThread() == shutdownThread )
            shutdownCompleted.countDown()
    }

    /**
     * Wait for a shutdown started by another thread to complete. The session can be aborted
     * on any thread (e.g. by an operator, a task finalizer or an observer error), which then
     * runs the shutdown callbacks and the observers completion handlers. The main thread must
     * call this before letting the JVM exit, otherwise those handlers are cut off.
     * <p>
     * Only the main thread should wait: other threads gain nothing by blocking, and an observer
     * completion handler may be joining the very thread that calls {@link #abort(java.lang.Throwable)}.
     * <p>
     * The wait is bounded by {@link #shutdownTimeout}. When the thread is interrupted, the
     * interrupt flag is restored and the method returns without waiting further.
     */
    void awaitShutdown() {
        // nothing to wait for, or this thread is the one running the shutdown (e.g. re-entrant call).
        // An abort sets `aborted` before initiating the shutdown, and always gets to release it
        if( !(aborted || shutdownInitiated.get()) || Thread.currentThread() == shutdownThread )
            return
        try {
            if( !shutdownCompleted.await(shutdownTimeout.millis, TimeUnit.MILLISECONDS) )
                log.warn "Timed out after ${shutdownTimeout} waiting for the session shutdown to complete -- increase it setting the variable NXF_SHUTDOWN_TIMEOUT"
        }
        catch( InterruptedException e ) {
            log.debug "Interrupted while waiting for the session shutdown to complete"
            Thread.currentThread().interrupt()
        }
    }

    static private Duration shutdownTimeout0() {
        final value = SysEnv.get('NXF_SHUTDOWN_TIMEOUT')
        if( value ) {
            try {
                return Duration.of(value)
            }
            catch( IllegalArgumentException e ) {
                log.warn "Invalid value for NXF_SHUTDOWN_TIMEOUT variable: '$value' -- using default: 5m"
            }
        }
        return Duration.of('5m')
    }

    /**
     * Halt the pipeline execution choosing exiting immediately or completing current
     * pending task depending the chosen {@link ErrorStrategy}
     *
     * @param fault A {@link TaskFault} instance representing the error that caused the pipeline to stop
     */
    void fault(TaskFault fault, TaskHandler handler=null) {
        if( this.fault ) { return }
        this.fault = fault

        if( fault.task && fault.task.errorAction == ErrorStrategy.FINISH ) {
            cancel(handler)
        }
        else {
            abort(fault.error)
        }
    }

    /**
     * Cancel the pipeline execution waiting for the current running tasks to complete
     */
    @PackageScope
    void cancel(TaskHandler handler) {
        log.info "Execution cancelled -- Finishing pending tasks before exit"
        cancelled = true
        backpressure?.release()
        notifyError(handler)
        executorFactory.signalExecutors()
        processesBarrier.forceTermination()
        allOperators *. terminate()
    }

    /**
     * Terminate the pipeline execution killing all running tasks
     *
     * @param cause A {@link Throwable} instance representing the execution that caused the pipeline execution to abort
     */
    void abort(Throwable cause = null) {
        if( aborted ) return
        if( cause !instanceof ScriptCompilationException )
            log.debug "Session aborted -- Cause: ${cause?.message ?: cause ?: '-'}"
        aborted = true
        error = cause
        LoggerHelper.aborted = true
        backpressure?.release()
        try {
            // log the dataflow network status and dump the threads status. These are only
            // diagnostics: an error must not skip the shutdown, which awaitShutdown() waits for
            try {
                def status = dumpNetworkStatus()
                if( status )
                    log.debug(status)
                if( log.isTraceEnabled() )
                    log.trace(SysHelper.dumpThreads())
            }
            catch( Throwable e ) {
                log.debug "Unable to dump the execution status", e
            }
            // invoke shutdown callbacks and notify the error, then release the main thread
            // waiting in awaitShutdown() - see #7780
            try {
                shutdown0()
                notifyError(null)
            }
            finally {
                releaseShutdown()
            }
            // force termination
            logObserver?.forceTermination()
            executorFactory?.signalExecutors()
            processesBarrier.forceTermination()
            monitorsBarrier.forceTermination()
            operatorsForceTermination()
        }
        catch( Throwable e ) {
            log.debug "Unexpected error while aborting execution", e
        }
    }

    private void operatorsForceTermination() {
        def operators = allOperators.toArray() as DataflowProcessor[]
        for( int i=0; i<operators.size(); i++ ) {
            operators[i].terminate()
        }
    }

    protected void forceTermination() {
        terminated = true
        backpressure?.release()
        processesBarrier.forceTermination()
        monitorsBarrier.forceTermination()
        allOperators *. terminate()

        execService?.shutdownNow()
        agentExecService?.shutdownNow()
        closureExecService?.shutdownNow()
        prepareExecService?.shutdownNow()
    }

    boolean isTerminated() { terminated }

    boolean isAborted() { aborted }

    boolean isCancelled() { cancelled }

    boolean isSuccess() { !aborted && !cancelled && !failOnIgnore }

    boolean canSubmitTasks() {
        // tasks should be submitted even when 'failOnIgnore' is set to true
        // https://github.com/nextflow-io/nextflow/issues/5291
        return !aborted && !cancelled
    }

    void processRegister(TaskProcessor process) {
        log.trace ">>> barrier register (process: ${process.name})"
        processesBarrier.register(process)
    }

    void processDeregister(TaskProcessor process) {
        log.trace "<<< barrier arrive (process: ${process.name})"
        processesBarrier.arrive(process)
    }

    DAG getDag() { this.dag }

    ExecutorService getExecService() { execService }

    @PackageScope void checkConfig() {
        // validate the auto-labels option up-front, so an invalid value aborts the run here
        // -- before any task is created -- instead of lazily during task creation
        resolveAutoResourceLabelNames()
        final enabled = config.navigate('nextflow.enable.configProcessNamesValidation', true) as boolean
        if( enabled ) {
            final names = ScriptMeta.allProcessNames()
            final agents = ScriptMeta.allAgentNames()
            log.debug "Process names: ${names.join(', ')}"
            if( agents )
                log.debug "Agent names: ${agents.join(', ')}"
            validateConfig(names, agents)
        }
        else {
            log.debug "Config process names validation disabled as requested"
        }
    }

    boolean enableModuleBinaries() {
        NF.isModuleBinariesEnabled()
    }

    /**
     * Whether the entry script was launched directly as a module via
     * `nextflow module run`.
     */
    private volatile boolean moduleRun

    boolean isModuleRun() {
        return moduleRun
    }

    void setModuleRun(boolean value) {
        this.moduleRun = value
    }

    boolean failOnIgnore() {
        config.navigate('workflow.failOnIgnore', false) as boolean
    }

    /**
     * Validate the config file
     *
     * @param processNames The list of process names defined in the pipeline script
     * @param agentNames The list of agent names defined in the pipeline script
     */
    void validateConfig(Collection<String> processNames, Collection<String> agentNames=[]) {
        def warns = validateConfig0(processNames, agentNames)
        for( String str : warns )
            log.warn str
    }

    protected List<String> validateConfig0(Collection<String> processNames, Collection<String> agentNames=[]) {
        List<String> result = []

        if( config.process instanceof Map ) {
            // verifies that all process config names have a match with a defined process
            def keys = (config.process as Map).keySet()
            for(String key : keys) {
                if( key.startsWith('withName:') )
                    checkValidProcessName(processNames, key.substring('withName:'.length()), result)
            }
        }

        // same check for the `agent` scope -- an agent is never matched by a `process`
        // selector, so the two name sets are validated independently
        if( config.agent instanceof Map ) {
            for( String key : (config.agent as Map).keySet() ) {
                if( key.startsWith('withName:') )
                    checkValidProcessName(agentNames, key.substring('withName:'.length()), result, 'agent')
            }
        }

        return result
    }

    /**
     * Check that the specified name belongs to the list of existing process names
     *
     * @param selector The process name to check
     * @param processNames The list of processes declared in the workflow script
     * @param errorMessage A list of strings used to return the error message to the caller
     * @param kind The noun used in the warning message ({@code process} or {@code agent})
     * @return {@code true} if the name specified belongs to the list of process names or {@code false} otherwise
     */
    protected boolean checkValidProcessName(Collection<String> processNames, String selector, List<String> errorMessage, String kind='process')  {
        final matches = processNames.any { name -> ProcessConfigBuilder.matchesSelector(name, selector) }
        if( matches )
            return true

        def suggestion = processNames.closest(selector)
        def message = "There's no $kind matching config selector: $selector"
        if( suggestion )
            message += " -- Did you mean: ${suggestion.first()}?"
        errorMessage << message.toString()
        return false
    }

    /**
     * Register a shutdown hook to close services when the session terminates
     * @param Closure
     */
    void onShutdown( Runnable hook ) {
        if( !hook ) {
            log.warn "Shutdown hook cannot be null\n${ExceptionUtils.getStackTrace(new Exception())}"
            return
        }
        if( shutdownInitiated.get() )
            throw new IllegalStateException("Session shutdown already initiated -- Hook cannot be added: ${hook.class.name}")
        shutdownCallbacks.add(hook)
    }

    void notifyProcessCreate(TaskProcessor process) {
        notifyEvent(observersV1, ob -> ob.onProcessCreate(process))
        notifyEvent(observersV2, ob -> ob.onProcessCreate(process))
    }

    void notifyProcessTerminate(TaskProcessor process) {
        notifyEvent(observersV1, ob -> ob.onProcessTerminate(process))
        notifyEvent(observersV2, ob -> ob.onProcessTerminate(process))
    }

    void notifyTaskPending( TaskHandler handler ) {
        final trace = handler.getTraceRecord()
        notifyEvent(observersV1, ob -> ob.onProcessPending(handler, trace))
        notifyEvent(observersV2, ob -> ob.onTaskPending(new TaskEvent(handler, trace)))
    }

    /**
     * Notifies that a task has been submitted
     */
    void notifyTaskSubmit( TaskHandler handler ) {
        final task = handler.task
        log.info "[${task.hashLog}] ${task.runType.message} > ${task.name}"
        // -- save a record in the cache index
        cache.putIndexAsync(handler)

        final trace = handler.getTraceRecord()
        notifyEvent(observersV1, ob -> ob.onProcessSubmit(handler, trace))
        notifyEvent(observersV2, ob -> ob.onTaskSubmit(new TaskEvent(handler, trace)))
    }

    /**
     * Notifies task start event
     */
    void notifyTaskStart( TaskHandler handler ) {
        final trace = handler.getTraceRecord()
        notifyEvent(observersV1, ob -> ob.onProcessStart(handler, trace))
        notifyEvent(observersV2, ob -> ob.onTaskStart(new TaskEvent(handler, trace)))
    }

    /**
     * Notifies task termination event
     *
     * @param handler
     */
    void notifyTaskComplete( TaskHandler handler ) {
        // save the completed task in the cache DB
        final trace = handler.safeTraceRecord()
        cache.putTaskAsync(handler, trace)

        // set the pipeline to return non-exit code if specified
        if( handler.task.errorAction == ErrorStrategy.IGNORE && failOnIgnore() ) {
            log.debug "Setting fail-on-ignore flag due to ignored task '${handler.task.lazyName()}'"
            failOnIgnore = true
        }

        notifyEvent(observersV1, ob -> ob.onProcessComplete(handler, trace))
        notifyEvent(observersV2, ob -> ob.onTaskComplete(new TaskEvent(handler, trace)))
    }

    void notifyTaskCached( TaskHandler handler ) {
        final trace = handler.getTraceRecord()
        // save a record in the cache index only the when the trace record is available
        // otherwise it means that the event is trigger by a `stored dir` driven task
        if( trace ) {
            cache.cacheTaskAsync(handler)
        }

        notifyEvent(observersV1, ob -> ob.onProcessCached(handler, trace))
        notifyEvent(observersV2, ob -> ob.onTaskCached(new TaskEvent(handler, trace)))
    }

    void notifyBeforeWorkflowExecution() {
    }

    void notifyAfterWorkflowExecution() {
    }

    void notifyFlowBegin() {
        notifyEvent(observersV1, ob -> ob.onFlowBegin())
        notifyEvent(observersV2, ob -> ob.onFlowBegin())
    }

    void notifyFlowCreate() {
        notifyEvent(observersV1, ob -> ob.onFlowCreate(this))
        notifyEvent(observersV2, ob -> ob.onFlowCreate(this))
    }

    void notifyWorkflowOutput(WorkflowOutputEvent event) {
        notifyEvent(observersV2, ob -> ob.onWorkflowOutput(event))
    }

    void notifyFilePublish(FilePublishEvent event) {
        notifyEvent(observersV1, ob -> ob.onFilePublish(event.target, event.source))
        notifyEvent(observersV2, ob -> ob.onFilePublish(event))
    }

    void notifyFlowComplete() {
        notifyEvent(observersV1, ob -> ob.onFlowComplete())
        notifyEvent(observersV2, ob -> ob.onFlowComplete())
    }

    /**
     * Notify a task failure
     *
     * @param handler
     * @param e
     */
    void notifyError( TaskHandler handler ) {

        final trace = handler?.safeTraceRecord()
        notifyEvent(observersV1, ob -> ob.onFlowError(handler, trace))
        notifyEvent(observersV2, ob -> ob.onFlowError(new TaskEvent(handler, trace)))

        if( !errorAction )
            return

        try {
            errorAction.call(trace)
        }
        catch( Throwable e ) {
            log.debug(e.getMessage(), e)
        }
    }

    private static <T> void notifyEvent(List<T> observers, Consumer<T> action) {
        for ( int i=0; i<observers.size(); i++) {
            final observer = observers.get(i)
            try {
                action.accept(observer)
            }
            catch (AbortRunException e) {
                // AbortRunException are forwarded to produce an error in the execution
                log.error("Abort exception produced when notifying an event - $e.message")
                throw e
            }
            catch ( Throwable e ) {
                log.debug(e.getMessage(), e)
            }
        }
    }

    /**
     * Define the error event handler
     * @param action
     */
    void onError( Closure action ) {
        errorAction = action
    }

    /**
     * Delete the workflow work directory from tasks temporary files
     */
    void cleanup() {
        if( !workDir || !config.cleanup )
            return

        if( aborted || cancelled || error )
            return

        if( workDir.scheme != 'file' ) {
            log.warn "The `cleanup` option is not supported for remote work directory: ${workDir.toUriString()}"
            return
        }

        log.trace "Cleaning-up workdir"
        int skipped = 0
        try (CacheDB db = CacheFactory.create(uniqueId, runName).openForRead()) {
            db.eachRecord { HashCode hash, TraceRecord record ->
                final taskDir = record.workDir as String
                final scheme = FileHelper.getUrlProtocol(taskDir)
                if( scheme && scheme != 'file' ) {
                    log.trace "Skipping cleanup of remote task dir: $taskDir"
                    skipped++
                    return
                }
                def deleted = db.removeTaskEntry(hash)
                if( deleted ) {
                    // delete folder
                    FileHelper.deletePath(FileHelper.asPath(taskDir))
                }
            }
            if( skipped )
                log.warn "The `cleanup` option is not supported for remote work directories -- $skipped task director${skipped==1 ? 'y was' : 'ies were'} not deleted"
            log.trace "Clean workdir complete"
        }
        catch( Exception e ) {
            log.warn("Failed to cleanup work dir: ${workDir.toUriString()}", e)
        }
    }

    @Memoized
    CondaConfig getCondaConfig() {
        final opts = config.conda as Map ?: Collections.emptyMap()
        return new CondaConfig(opts, getSystemEnv())
    }

    @Memoized
    SpackConfig getSpackConfig() {
        final opts = config.spack as Map ?: Collections.emptyMap()
        return new SpackConfig(opts, getSystemEnv())
    }

    /**
     * The resource labels derived from the workflow metadata, as selected by the
     * {@code tower.autoLabels} option, or by the deprecated {@code seqera.executor.autoLabels}
     * when the latter is given in the configuration.
     *
     * Note the labels are computed on first access instead of at initialisation, because the
     * Platform metadata is only filled in when the {@code onFlowCreate} event is fired i.e.
     * after the session is created and before the script is parsed.
     *
     * @return The auto-derived labels, or an empty map when the option is not enabled
     */
    @Memoized
    Map<String,String> getAutoResourceLabels() {
        final names = resolveAutoResourceLabelNames()
        if( !names )
            return Collections.<String,String>emptyMap()
        return AutoLabels.labelsFor(workflowMetadata, names)
    }

    /**
     * Resolve and validate the auto-labels option, returning the selected workflow metadata
     * short names. Unlike {@link #getAutoResourceLabels()} this does not read the Platform
     * metadata, so it can be invoked at config-check time (see {@link #checkConfig()}) to fail
     * fast on an invalid value, before the pipeline starts creating tasks.
     *
     * @return The selected short names, empty when the feature is disabled
     */
    protected Set<String> resolveAutoResourceLabelNames() {
        final legacy = config.navigate('seqera.executor') as Map
        // the deprecated Seqera executor option wins when explicitly given, even as `false`
        final legacyGiven = legacy != null && legacy.containsKey('autoLabels')
        final optionName = legacyGiven ? 'seqera.executor.autoLabels' : 'tower.autoLabels'
        final value = legacyGiven ? legacy.get('autoLabels') : config.navigate('tower.autoLabels')
        return AutoLabels.parse(value, optionName)
    }

    /**
     * Get the container engine configuration for the specified engine. If no engine is specified
     * if returns the one enabled in the configuration file. If no configuration is found
     * defaults to {@code docker} engine.
     *
     * @param engine
     *      The container engine name for which
     * @return
     *      A {@link ContainerConfig} object representing the container engine configuration defined in config object
     */
    @Memoized
    ContainerConfig getContainerConfig(String engine) {

        final allConfigs = [
            new DockerConfig(config.docker as Map ?: Collections.emptyMap()),
            new PodmanConfig(config.podman as Map ?: Collections.emptyMap()),
            new SarusConfig(config.sarus as Map ?: Collections.emptyMap()),
            new ShifterConfig(config.shifter as Map ?: Collections.emptyMap()),
            new SingularityConfig(config.singularity as Map ?: Collections.emptyMap()),
            new ApptainerConfig(config.apptainer as Map ?: Collections.emptyMap()),
            new CharliecloudConfig(config.charliecloud as Map ?: Collections.emptyMap()),
            new AppleContainerConfig(config.appleContainer as Map ?: Collections.emptyMap()),
            new SmolVmConfig(config.smolvm as Map ?: Collections.emptyMap()),
        ] as List<ContainerConfig>

        if( engine ) {
            return allConfigs.find { it -> it.engine == engine }
        }

        final allEnabled = allConfigs.findAll { it -> it.enabled }
        if( allEnabled.size() > 1 ) {
            final names = allEnabled.collect { it -> it.engine }
            throw new IllegalConfigException("Cannot enable more than one container engine -- Choose either one of: ${names.join(', ')}")
        }
        if( allEnabled ) {
            return allEnabled.first()
        }
        if( allConfigs ) {
            return allConfigs.first()
        }
        return new DockerConfig([:])
    }

    ContainerConfig getContainerConfig() {
        return getContainerConfig(null)
    }

    @Memoized
    protected Map<String,String> getSystemEnv() {
        new HashMap<String, String>(System.getenv())
    }

    @CompileDynamic
    def fetchContainers() {

        def result = [:]
        if( config.process instanceof Map<String,?> ) {

            /*
             * look for `container` definition at process level
             */
            config.process.each { String name, value ->
                if( name.startsWith('withName:') ) {
                    name = name.substring('withName:'.length())
                }

                if( value instanceof Map && value.container ) {
                    result[name] = resolveClosure(value.container)
                }
            }

            /*
             * default container definition
             */
            def container = config.process.container
            if( container ) {
                if( result ) {
                    result['default'] = resolveClosure(container)
                }
                else {
                    result = resolveClosure(container)
                }
            }

        }

        return result
    }

    /**
     * Resolve dynamically defined attributes to the actual value
     *
     * @param val A process container definition either a plain string or a closure
     * @return The actual container value
     */
    protected String resolveClosure( val ) {
        if( val instanceof Closure ) {
            try {
                return val.cloneWith(binding).call()
            }
            catch( Exception e ) {
                log.debug "Unable to resolve dynamic `container` directive -- cause: ${e.message ?: e}"
                return "(dynamic resolved)"
            }
        }

        return String.valueOf(val)
    }

    void printConsole(String str, boolean newLine=false) {
        if( logObserver )
            logObserver.appendInfo(str)
        else if( newLine )
            System.out.println(str)
        else
            System.out.print(str)
    }

    void printConsole(Path file) {
        logObserver ? logObserver.appendInfo(file.text) : Files.copy(file, System.out)
    }

    private volatile ThreadPoolManager finalizePoolManager

    @Memoized
    synchronized ExecutorService taskFinalizerExecutorService() {
        finalizePoolManager = new ThreadPoolManager('TaskFinalizer')
        return finalizePoolManager
                .withConfig(config)
                .withShutdownMessage(
                    "Waiting for remaining tasks to complete (%d tasks)",
                    "Exiting before some tasks were completed"
                )
                .create()
    }

    private volatile ThreadPoolManager publishPoolManager

    @Memoized
    synchronized ExecutorService publishDirExecutorService() {
        publishPoolManager = new ThreadPoolManager('PublishDir')
        return publishPoolManager
                .withConfig(config)
                .create()
    }

}
