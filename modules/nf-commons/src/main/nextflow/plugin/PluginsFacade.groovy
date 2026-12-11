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

package nextflow.plugin

import java.nio.file.Path
import java.nio.file.Paths
import java.util.concurrent.ConcurrentHashMap

import groovy.transform.CompileStatic
import groovy.transform.Memoized
import groovy.util.logging.Slf4j
import nextflow.Const
import nextflow.SysEnv
import nextflow.config.RegistryConfig
import nextflow.exception.AbortOperationException
import nextflow.extension.Bolts
import nextflow.extension.FilesEx
import org.pf4j.DefaultPluginManager
import org.pf4j.PluginManager
import org.pf4j.PluginState
import org.pf4j.PluginStateEvent
import org.pf4j.PluginStateListener
import org.pf4j.PluginWrapper
/**
 * Manage plugins installation and configuration
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Slf4j
@CompileStatic
class PluginsFacade implements PluginStateListener {

    final static String NEXTFLOW_PLUGINS_REPO = 'https://registry.nextflow.io/api'


    private static final String DEV_MODE = 'dev'
    private static final String PROD_MODE = 'prod'
    private Map<String,String> env = SysEnv.get()

    private String mode
    private Path root
    private boolean offline
    private PluginUpdater updater
    private CustomPluginManager manager
    private DefaultPlugins defaultPlugins = DefaultPlugins.INSTANCE
    private String indexUrl
    private boolean embedded

    private final Set<String> movedNotice = ConcurrentHashMap.newKeySet()

    PluginsFacade() {
        mode = getPluginsMode()
        root = getPluginsDir()
        indexUrl = getPluginsRegistryUrl()
        offline = env.get('NXF_OFFLINE') == 'true'
        if( mode==DEV_MODE && root.toString()=='plugins' ) {
            // In dev mode with default 'plugins' path, try to detect the actual plugins directory
            // by looking for the nextflow project root. This is needed when running tests via Gradle
            // where classes are loaded from JARs but the plugins are in the project directory.
            final detected = detectPluginsDevRoot0()
            if( detected )
                root = detected
        }
        System.setProperty('pf4j.mode', mode)
    }

    PluginsFacade(Path root, String mode=PROD_MODE, boolean offline=false,
                  String indexUrl=NEXTFLOW_PLUGINS_REPO) {
        this.mode = mode
        this.root = root
        this.offline = offline
        this.indexUrl = indexUrl
        System.setProperty('pf4j.mode', mode)
    }

    /**
     * Determine if it's running from a JAR archive
     * @return {@code true} if the code is running from a JAR artifact, {@code false} otherwise
     */
    protected String isRunningFromDistArchive() {
        final className = this.class.name.replace('.', '/');
        final classJar = this.class.getResource("/" + className + ".class").toString();
        return classJar.startsWith("jar:")
    }

    protected Path getPluginsDir() {
        final dir = env.get('NXF_PLUGINS_DIR')
        if( dir ) {
            log.trace "Detected NXF_PLUGINS_DIR=$dir"
            return Paths.get(dir)
        }
        else if( env.containsKey('NXF_HOME') ) {
            log.trace "Detected NXF_HOME - Using ${env.NXF_HOME}/plugins"
            return Paths.get(env.NXF_HOME, 'plugins')
        }
        else {
            log.trace "Using local plugins directory"
            return Paths.get('plugins')
        }
    }

    static protected boolean isSupportedIndex(String url) {
        if( !url ) {
            throw new IllegalArgumentException("Missing plugins registry URL")
        }
        if( !url.startsWith('https://') && !url.startsWith('http://') ) {
            throw new IllegalArgumentException("Plugins registry URL must start with 'http://' or 'https://': $url")
        }
        final hostname = URI.create(url).authority
        return hostname.endsWith('.nextflow.io')
            || hostname.endsWith('.nextflow.com')
            || hostname.endsWith('.seqera.io')
    }

    static protected boolean isPublicLegacyIndex(String url) {
        final uri = URI.create(url)
        return uri.host == 'raw.githubusercontent.com'
            && uri.path?.startsWith('/nextflow-io/plugins/')
            && uri.path.endsWith('.json')
    }

    protected String getPluginsRegistryUrl() {
        final url = env.get('NXF_PLUGINS_REGISTRY_URL')?.trim()
        if( !url ) {
            log.trace "Using default plugins url: ${NEXTFLOW_PLUGINS_REPO}"
            return NEXTFLOW_PLUGINS_REPO
        }
        log.debug "Detected NXF_PLUGINS_REGISTRY_URL=$url"
        // the registry mirrors the public legacy index, so fall back to it
        if( isPublicLegacyIndex(url) ) {
            log.warn "NXF_PLUGINS_REGISTRY_URL points to the legacy plugin index, which is no longer supported -- using the default plugin registry instead (${NEXTFLOW_PLUGINS_REPO})"
            return NEXTFLOW_PLUGINS_REPO
        }
        if( !isSupportedIndex(url) && !PluginUpdater.isLegacyIndex(url) ) {
            // warn that this is experimental behaviour
            log.warn """\
                =======================================================================
                =                                WARNING                                    =
                = This workflow run us using an unofficial plugins registry.                =
                =                                                                           =
                = ${url}
                =                                                                           =
                = Its usage is unsupported and not recommended for production workloads.    =
                =============================================================================
                """.stripIndent(true)
        }
        return url
    }

    private boolean isNextflowDevRoot(File file) {
        file.name=='nextflow' && file.isDirectory() && new File(file, 'settings.gradle').isFile()
    }

    private Path pluginsDevRoot(File path) {
        // main project root
        if( isNextflowDevRoot(path) )
            return path.toPath().resolve('plugins')
        // when nextflow is included into another build, check the sibling directory
        if( new File(path,'settings.gradle').exists() && isNextflowDevRoot(path=new File(path,'../nextflow')) )
            return path.toPath().resolve('plugins')
        else
            return null
    }

    /**
     * Try to detect the development plugin root without throwing an exception.
     *
     * @return The nextflow plugins project path, or null if not found
     */
    protected Path detectPluginsDevRoot0() {
        def file = new File('.').canonicalFile
        while( file!=null ) {
            final root = pluginsDevRoot(file)
            if( root ) {
                log.debug "Detected dev plugins root: $root"
                return root
            }
            file = file.parentFile
        }
        return null
    }

    /**
     * Determine the development plugin root. This is required to
     * allow running unit tests for plugin projects importing the
     * nextflow core runtime.
     *
     * The nextflow main project is expected to be cloned into
     * a sibling directory respect to the plugin project
     *
     * @return The nextflow plugins project path in the local file system
     * @throws IllegalStateException if the plugins root cannot be detected
     */
    protected Path detectPluginsDevRoot() {
        final root = detectPluginsDevRoot0()
        if( root )
            return root
        throw new IllegalStateException("Unable to detect local plugins root")
    }

    protected String getPluginsMode() {
        final mode = env.get('NXF_PLUGINS_MODE')
        if( mode ) {
            log.trace "Detected NXF_PLUGINS_MODE=$mode"
            return mode
        }
        else if( env.containsKey('NXF_HOME') ) {
            log.trace "Detected NXF_HOME - Using plugins mode=prod"
            return PROD_MODE
        }
        else {
            log.debug "Using dev plugins mode"
            return DEV_MODE
        }
    }

    protected boolean getPluginsDefault() {
        if( env.containsKey('NXF_PLUGINS_DEFAULT')) {
            log.trace "Detected NXF_PLUGINS_DEFAULT=$env.NXF_PLUGINS_DEFAULT"
            return env.NXF_PLUGINS_DEFAULT!='false'
        }
        else if( env.containsKey('NXF_HOME') ) {
            log.trace "Detected NXF_HOME - Using plugin defaults"
            return true
        }
        else {
            log.trace "Disabling plugin defaults"
            return false
        }
    }

    private CustomPluginManager newPluginManager(Path root, boolean embedded) {
        if( mode==DEV_MODE ) {
            // plugin manage for dev purposes
            return new DevPluginManager(root)
        }
        if( embedded ) {
            // use the custom plugin manager to bypass the creation of a local plugin repository
            return new EmbeddedPluginManager(root)
        }
        return new LocalPluginManager(root)
    }

    protected CustomPluginManager createManager(Path root, boolean embedded) {
        final result = newPluginManager(root, embedded)
        result.addPluginStateListener(this)
        return result
    }

    protected PluginUpdater createUpdater(Path root, CustomPluginManager manager) {
        if( !offline && PluginUpdater.isLegacyIndex(indexUrl) )
            throw new AbortOperationException("NXF_PLUGINS_REGISTRY_URL points to a legacy plugin index, which is no longer supported: ${indexUrl} -- unset it to use the default plugin registry, or set it to a plugin registry URL")
        // in dev mode, plugins that are not built locally (e.g. third-party plugins)
        // are downloaded into the user plugins store instead of the dev plugins root
        final store = mode==DEV_MODE ? devPluginsStore() : root
        return new PluginUpdater(manager, store, new URL(indexUrl), offline)
    }

    private static Path devPluginsStore() {
        final result = Const.APP_HOME_DIR.resolve('plugins')
        if( !FilesEx.exists(result) && !FilesEx.mkdirs(result) )
            throw new IOException("Unable to create plugins dir: $result")
        return result
    }

    @Override
    void pluginStateChanged(PluginStateEvent ev) {
        final err = ev.plugin.failedException
        final dsc = ev.plugin.descriptor
        if( err ) {
            throw new IllegalStateException("Unable to start plugin id=${dsc.pluginId} version=${dsc.version} -- cause: ${err.message ?: err}", err)
        }
    }

    PluginManager getManager() { manager }

    void init(boolean embedded=false) {
        if( manager )
            throw new IllegalArgumentException("Plugin system already setup")

        log.debug "Setting up plugin manager > mode=${mode}; embedded=$embedded; plugins-dir=$root; core-plugins: ${defaultPlugins.toSortedString()}"
        // make sure plugins dir exists
        if( mode!=DEV_MODE && !FilesEx.exists(root) && !FilesEx.mkdirs(root) )
            throw new IOException("Unable to create plugins dir: $root")

        this.manager = createManager(root, embedded)
        this.updater = createUpdater(root, manager)
        manager.loadPlugins()
        if( embedded ) {
            manager.startPlugins()
            this.embedded = embedded
            aliasEmbedded()
        }
    }

    void init(Path root, String mode, CustomPluginManager pluginManager) {
        if( manager )
            throw new IllegalArgumentException("Plugin system already setup")
        this.root = root
        this.mode = mode
        // setup plugin manager
        this.manager = pluginManager
        this.manager.addPluginStateListener(this)
        // setup the updater
        this.updater = createUpdater(root, manager)
        // load plugins
        manager.loadPlugins()
        if( embedded ) {
            manager.startPlugins()
            this.embedded = embedded
            aliasEmbedded()
        }
    }

    // embedded plugins that declare `Plugin-Namespace` can still be found by their plain name
    private void aliasEmbedded() {
        for( PluginWrapper it : manager.plugins ) {
            if( it.pluginId.contains('/') )
                updater.aliases.put(PluginRef.name(it.pluginId), it.pluginId)
        }
    }

    void load(Map config) {
        if( !manager )
            throw new IllegalArgumentException("Plugin system has not been initialized")
        applyRegistryConfig(config)
        start(pluginsRequirement(config))
        // `start` fetched the canonicalIds
        if( !isEmbedded() )
            parseConf(config).each(it -> noticeMoved(it.id))
    }

    private void noticeMoved(String pluginId) {
        final id = canonical(pluginId)
        if( id != pluginId && movedNotice.add(pluginId) )
            log.warn "Plugin `$pluginId` has moved to `$id` -- update your config"
    }

    protected void applyRegistryConfig(Map config) {
        final registryMap = Bolts.navigate(config, 'registry') as Map
        // only override the plugin repositories when one or more registry URLs are explicitly
        // configured; the configured registries are authoritative and replace the default one.
        // An empty or unset `registry.url` counts as "not configured" and leaves the default
        // registry in place (consistent with module resolution in RegistryClientFactory).
        if( !registryMap?.url )
            return
        // the updater owns the repositories and guards against re-applying the registry config,
        // so re-entrant calls are safe by construction
        updater?.addRegistryRepos(new RegistryConfig(registryMap))
    }

    synchronized void stop() {
        if( manager ) {
            manager.stopPlugins()
            manager = null
        }
    }

    /**
     * Return a list of extension matching the requested interface type
     *
     * @param type
     *      The request extension interface
     * @return
     *      The list of extensions matching the requested interface.
     */
    def <T> List<T> getExtensions(Class<T> type) {
        if( manager ) {
            return manager.getExtensions(type)
        }
        else {
            // this should only be used to load system extensions
            // i.e. included in the app class path not provided by
            // a plugin extension
            log.debug "Using Default plugin manager"
            return defaultManager().getExtensions(type)
        }
    }

    /**
     * Return a list of extension matching the requested interface type in a plugin
     *
     * @param type
     *      The request extension interface
     * @return
     *      The list of extensions matching the requested interface.
     */
    def <T> List<T> getExtensions(Class<T> type, String pluginId) {
        if( manager ) {
            return manager.getExtensions(type, canonical(pluginId))
        }
        else {
            return List.of()
        }
    }

    /**
     * Return a list of extension matching the requested type
     * ordered by a priority value. The element at the beginning
     * of the list (index 0) has higher priority
     *
     * @param type
     *      The request extension interface
     * @return
     *      The list of extensions matching the requested interface.
     *      The extension with higher priority appears first (lower index)
     */
    def <T> List<T> getPriorityExtensions(Class<T> type,String group=null) {
        def extensions = getExtensions(type)
        if( group )
            extensions = extensions.findAll(it -> group0(it)==group )
        final result = extensions.sort( it -> priority0(it) )
        if( log.isTraceEnabled() )
            log.trace "Discovered extensions for type ${type.getName()}: ${extensions.join(',')}"
        return result
    }

    protected int priority0(Object it) {
        final annot = it.getClass().getAnnotation(Priority)
        return annot ? annot.value() : 0
    }

    protected String group0(Object it) {
        final annot = it.getClass().getAnnotation(Priority)
        return annot && annot.group() ? annot.group() : null
    }

    @Memoized
    private PluginManager defaultManager() {
        new DefaultPluginManager()
    }

    void start(String pluginId) {
        start(List.of(PluginRef.parse(pluginId, defaultPlugins)))
    }

    void start(List<PluginRef> specs) {
        // when running in embedded mode, default plugins should not be started
        // the following split partition the "specs" collection in to list
        // - the first holding the plugins for which "start" is not required
        // - the second all remaining plugins that requires a start invocation
        final split = specs.split(plugin -> isEmbedded() && defaultPlugins.hasPlugin(plugin.id))
        final skippable = split[0]
        def startable = split[1]
        // just report a debug line for the skipped ones
        if( skippable ) {
            final skippedIds = skippable.collect{ plugin -> plugin.id }
            log.debug "Plugin 'start' is not required in embedded mode -- ignoring for plugins: $skippedIds"
        }
        // prefetch the plugins meta - skipped in offline mode to make the no-network guarantee
        // explicit (in offline mode no remote repo is wired in, so this is also a no-op transitively)
        if( !offline )
            updater.prefetchMetadata(startable)
        // the prefetch brings the canonicalIds: a moved plugin may now be listed twice
        final mapped = startable.collect(it -> new PluginRef(canonical(it.id), it.version))
        if( mapped != startable )
            startable = mergePluginSpecs([], mapped)
        // check if the plugins are allowed to start
        final disallow = (skippable + startable).find(it-> !isAllowed(it))
        if( disallow ) {
            throw new AbortOperationException("Refuse to use plugin '${disallow.id}' - allowed plugins are: ${allowedPluginsString()}")
        }
        // finally start the plugins
        for( PluginRef plugin : startable ) {
            updater.prepareAndStart(plugin.id, plugin.version)
        }
    }

    boolean isStarted(String pluginId) {
        getPlugin(pluginId)?.pluginState == PluginState.STARTED
    }

    PluginWrapper getPlugin(String pluginId) {
        manager.getPlugin(canonical(pluginId))
    }

    // no updater before init
    private String canonical(String pluginId) {
        return updater ? updater.canonical(pluginId) : pluginId
    }

    /**
     * @return {@code true} when running in embedded mode ie. the nextflow distribution
     * include also plugin libraries. When running is this mode, plugins should not be started
     * and cannot be updated.
     */
    protected boolean isEmbedded() {
        return embedded
    }

    protected List<PluginRef> pluginsRequirement(Map config) {
        def specs = parseConf(config)
        if( isEmbedded() && specs ) {
            // custom plugins are not allowed for nextflow self-contained package
            log.warn "Nextflow embedded mode only core plugins -- User config plugins will be ignored: ${specs.join(',')}"
            return Collections.emptyList()
        }
        if( specs ) {
            log.debug "Plugins declared=$specs"
        }
        if( getPluginsDefault() ){
            final defSpecs = defaultPluginsConf(config)
            specs = mergePluginSpecs(specs, defSpecs)
            log.debug "Plugins default=$defSpecs"
        }

        // add tower plugin when config contains tower options
        if( (Bolts.navigate(config,'tower.enabled') || Bolts.navigate(config,'fusion.enabled') || env.TOWER_ACCESS_TOKEN ) && !specs.find {it.id == 'nf-tower' } ) {
            specs << defaultPlugins.getPlugin('nf-tower')
        }
        if( (Bolts.navigate(config,'wave.enabled') || Bolts.navigate(config,'fusion.enabled')) && !specs.find {it.id == 'nf-wave' } ) {
            specs << defaultPlugins.getPlugin('nf-wave')
        }
        if( 'seqera' in configuredExecutors(config) ) {
            specs << defaultPlugins.getPlugin('nf-seqera')
        }

        // the `agent` scope names the RUNNER; the plugin providing it is loaded automatically, as an
        // executor or a work-dir scheme is above. Skipped when the user declared an agent plugin
        // themselves: adding a second one would make the runner ambiguous
        // (see nextflow.agent.AgentRunnerProvider#get) instead of resolving it.
        // Keyed on the scope being present, not merely on the runner name: `agentRunnerPlugin(null)`
        // answers "the default runner", which must not pull nf-agent into every pipeline that
        // never mentions an agent.
        final agentScope = Bolts.navigate(config,'agent')
        final agentPlugin = agentScope
                ? agentRunnerPlugin(Bolts.navigate(config,'agent.runner') as String)
                : null
        if( agentPlugin && !specs.find { it.id in AGENT_RUNNER_PLUGINS.values() } ) {
            specs << defaultPlugins.getPlugin(agentPlugin)
        }

        // add cloudcache plugin when cloudcache is enabled in the config
        if( Bolts.navigate(config, 'cloudcache.enabled')==true ) {
            specs << defaultPlugins.getPlugin('nf-cloudcache')
        }

        log.debug "Plugins resolved requirement=$specs"
        return specs
    }

    /**
     * Maps an {@code agent.runner} name to the plugin that contributes it. The runner name is the
     * user-facing selector, so the plugin id is an implementation detail they should not have to
     * repeat in the {@code plugins} scope -- exactly as {@code process.executor = 'k8s'} does not
     * require declaring {@code nf-k8s}.
     */
    private static final Map<String,String> AGENT_RUNNER_PLUGINS = Collections.unmodifiableMap(
            [ 'pi': 'nf-agent-pi', 'langchain4j': 'nf-agent' ] as Map<String,String> )

    /**
     * The plugin to load for the configured agent runner: the mapped one when the name is known,
     * and the in-JVM {@code langchain4j} runner when {@code agent.runner} is unset -- it needs
     * neither a container nor a reachable broker address, so it is the safe default for a bare
     * {@code agent} scope.
     *
     * <p>{@code null} for an unrecognised name: it may come from a third-party plugin the user
     * declared themselves, and guessing a plugin id from it would replace a clear
     * "Unknown agent runner" error with a confusing download failure.
     */
    protected static String agentRunnerPlugin(String runner) {
        return runner ? AGENT_RUNNER_PLUGINS.get(runner) : 'nf-agent'
    }

    /**
     * Every executor name a run may need a plugin for. An AGENT resolves its executor from the
     * {@code agent} scope independently of {@code process} -- it defaults to `local` and never
     * inherits the global executor -- so an agent offloaded to Kubernetes pulls nf-k8s even when
     * every process stays local, and the two placements may need different plugins.
     */
    private static List<String> configuredExecutors(Map config) {
        return [ Bolts.navigate(config, 'process.executor')?.toString(),
                 Bolts.navigate(config, 'agent.executor')?.toString() ]
    }

    protected List<PluginRef> defaultPluginsConf(Map config) {
        // retrieve the list from the env var
        final commaSepList = env.get('NXF_PLUGINS_DEFAULT')
        if( commaSepList && commaSepList !in ['true','false'] ) {
            // if the plugin id in the list does *not* contain the @version suffix, it picks the version
            // specified in the defaults list. Otherwise parse the provider id@version string to the corresponding spec
            return commaSepList
                    .tokenize(',')
                    .collect( it-> defaultPlugins.hasPlugin(it) ? defaultPlugins.getPlugin(it) : PluginRef.parse(it) )
        }

        // infer from app config
        final plugins = new ArrayList<PluginRef>()
        final workDir = config.workDir as String
        final bucketDir = config.bucketDir as String
        final executors = configuredExecutors(config)

        if( 'awsbatch' in executors || workDir?.startsWith('s3://') || bucketDir?.startsWith('s3://') || env.containsKey('NXF_ENABLE_AWS_SES') )
            plugins << defaultPlugins.getPlugin('nf-amazon')

        if( 'google-lifesciences' in executors || 'google-batch' in executors || workDir?.startsWith('gs://') || bucketDir?.startsWith('gs://')  )
            plugins << defaultPlugins.getPlugin('nf-google')

        if( 'azurebatch' in executors || workDir?.startsWith('az://') || bucketDir?.startsWith('az://') )
            plugins << defaultPlugins.getPlugin('nf-azure')

        if( 'k8s' in executors )
            plugins << defaultPlugins.getPlugin('nf-k8s')

        return plugins
    }

    /**
     * Lookup for plugins declared in the nextflow.config using the `plugins` scope
     *
     * @param config The nextflow config as a Map object
     * @return The list of declared plugins
     */
    protected List<PluginRef> parseConf(Map config) {
        final pluginsConf = config.plugins as List<String>
        final result = new ArrayList( pluginsConf?.size() ?: 0 )
        if(pluginsConf) for( String it : pluginsConf ) {
            result.add( PluginRef.parse(it, defaultPlugins) )
        }
        return result
    }

    synchronized void pullPlugins(List<String> ids) {
        updater.pullPlugins(ids)
    }

    boolean startIfMissing(String pluginId) {
        if( env.NXF_PLUGINS_DEFAULT == 'false' )
            return false
        if( isEmbedded() && defaultPlugins.hasPlugin(pluginId) )
            return false

        if( isStarted(pluginId) )
            return false

        synchronized (this) {
            if( isStarted(pluginId) )
                return false
            start(pluginId)
            return true
        }
    }

    /**
     * Merge two lists of plugin requirements
     *
     * @param configPlugins
     *      The list of plugins specified via the configuration file. This has higher priority
     * @param defaultPlugins
     *      The list of plugins specified via the environment
     * @return
     *      The list of plugins resulting from merging the two lists
     */
    protected List<PluginRef> mergePluginSpecs(List<PluginRef> configPlugins, List<PluginRef> defaultPlugins) {
        final map = new LinkedHashMap<String,PluginRef>(10)
        // add all plugins in the 'configPlugins' argument
        for( PluginRef plugin : configPlugins ) {
            map.put(plugin.id, plugin)
        }
        // add the plugin in the 'defaultPlugins' argument
        // if the map already contains the plugin,
        // override it only if it does not specify a version
        for( PluginRef plugin : defaultPlugins ) {
            if( !map[plugin.id] || !map[plugin.id].version ) {
                map.put(plugin.id, plugin)
            }
        }
        return new ArrayList<PluginRef>(map.values())
    }

    protected List<PluginRef> parseAllowedPlugins(Map<String,String> env) {
        final list = env.get('NXF_PLUGINS_ALLOWED')
        // note: empty string means no plugins is allowed
        return list!=null
            ? list.tokenize(',').collect(it-> PluginRef.parse(it))
            : null
    }

    /**
     * The list of allowed plugins to be used defined by the variable NXF_PLUGINS_ALLOWED
     *
     * @return
     *      The list of allowed plugins. {@code null} mean all. Empty list means none
     */
    @Memoized
    protected List<PluginRef> getAllowedPlugins() {
        return parseAllowedPlugins(env)
    }

    protected boolean isAllowed(String pluginId) {
        final list = getAllowedPlugins()
        return list != null
            ? list.any(it -> canonical(it.id) == canonical(pluginId))
            : true
    }

    protected isAllowed(PluginRef plugin) {
        return isAllowed(plugin.id)
    }

    private String allowedPluginsString() {
        final list = getAllowedPlugins()
        if( list == null )
            return '(all)'
        if( list.isEmpty() )
            return '(none)'
        return list.collect(it->it.id).join('')
    }

    /** Must not render the environment */
    @Override
    String toString() { getClass().getSimpleName() }

}
