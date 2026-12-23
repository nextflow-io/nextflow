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

package io.seqera.wave.plugin

import static nextflow.util.SysHelper.*

import java.net.http.HttpClient
import java.net.http.HttpRequest
import java.net.http.HttpResponse
import java.net.http.HttpTimeoutException
import java.nio.file.Path
import java.nio.file.Paths
import java.time.Duration
import java.time.Instant
import java.time.OffsetDateTime
import java.time.ZoneId
import java.util.concurrent.ConcurrentHashMap
import java.util.concurrent.Executors
import java.util.concurrent.TimeUnit
import java.util.function.Predicate

import com.google.common.cache.Cache
import com.google.common.cache.CacheBuilder
import com.google.common.util.concurrent.RateLimiter
import com.google.common.util.concurrent.UncheckedExecutionException
import com.google.gson.Gson
import com.google.gson.GsonBuilder
import com.google.gson.reflect.TypeToken
import groovy.json.JsonOutput
import groovy.json.JsonSlurper
import groovy.transform.Canonical
import groovy.transform.CompileStatic
import groovy.transform.Memoized
import io.seqera.http.HxClient
import io.seqera.http.HxConfig
import io.seqera.util.trace.TraceUtils
import io.seqera.wave.api.BuildStatusResponse
import io.seqera.wave.api.ContainerConfig
import io.seqera.wave.api.ContainerLayer
import io.seqera.wave.api.ContainerStatus
import io.seqera.wave.api.ContainerStatusResponse
import io.seqera.wave.api.PackagesSpec
import io.seqera.wave.api.SubmitContainerTokenRequest
import io.seqera.wave.api.SubmitContainerTokenResponse
import io.seqera.wave.plugin.adapter.InstantAdapter
import io.seqera.wave.plugin.config.TowerConfig
import io.seqera.wave.plugin.config.WaveConfig
import io.seqera.wave.plugin.exception.BadResponseException
import io.seqera.wave.util.DockerHelper
import io.seqera.wave.util.Packer
import nextflow.Session
import nextflow.SysEnv
import nextflow.container.inspect.ContainerInspectMode
import nextflow.container.resolver.ContainerInfo
import nextflow.container.resolver.ContainerMeta
import nextflow.exception.ProcessUnrecoverableException
import nextflow.file.FileHelper
import nextflow.fusion.FusionConfig
import nextflow.processor.Architecture
import nextflow.processor.TaskRun
import nextflow.script.bundle.ResourcesBundle
import nextflow.util.ProxyConfig
import nextflow.util.SysHelper
import nextflow.util.Threads
import org.slf4j.Logger
import org.slf4j.LoggerFactory
/**
 * Wave client service
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@CompileStatic
class WaveClient {

    @Canonical
    static class Handle {
        final SubmitContainerTokenResponse response
        final Instant createdAt
        int iteration
        /** the container was found ready, therefore its status is not checked anymore */
        volatile boolean ready
    }

    final static public String DEFAULT_S5CMD_AMD64_URL = 'https://nf-xpack.seqera.io/s5cmd/linux_amd64_2.2.2.json'
    final static public String DEFAULT_S5CMD_ARM64_URL = 'https://nf-xpack.seqera.io/s5cmd/linux_arm64_2.2.2.json'

    private static Logger log = LoggerFactory.getLogger(WaveClient)

    public static final List<String> DEFAULT_CONDA_CHANNELS = ['conda-forge','bioconda']

    final private HxClient httpClient

    final private WaveConfig config

    final private FusionConfig fusion

    final private TowerConfig tower

    // plain Gson cannot read the Instant 'expiration' field; the adapter must use the plugin's own Gson classes
    private static final Gson RESPONSE_GSON = new GsonBuilder().registerTypeAdapter(Instant, new InstantAdapter()).create()

    final private Packer packer

    final private String endpoint

    private Cache<String, SubmitContainerTokenResponse> cache

    private Map<String,Handle> responses = new ConcurrentHashMap<>()

    private Session session

    private List<String> condaChannels

    final private String waveRegistry

    final private boolean awsFargate

    /**
     * Whether Wave adds the Fusion layer: not in the Seqera executor native Fusion mode, where the compute
     * hosts provide the Fusion client. Decided once per session (see {@link WaveFactory#isFusionNative}),
     * since native Fusion mode requires all processes to use the {@code seqera} executor
     */
    final private boolean fusionLayer

    /** The Seqera executor process hint that turns Fusion snapshots on or off for one process */
    static final private String SNAPSHOT_HINT = 'seqera/fusion.snapshot'

    final private URL s5cmdConfigUrl

    final private RateLimiter limiter

    /** limits the requests ahead to half the rate, so that they do not slow down the task requests */
    final private RateLimiter prefetchLimiter

    WaveClient(Session session) {
        this.session = session
        this.config = new WaveConfig(session.config.wave as Map ?: Collections.emptyMap(), SysEnv.get())
        this.fusion = new FusionConfig(session.config.fusion as Map ?: Collections.emptyMap(), SysEnv.get())
        this.tower = new TowerConfig(session.config.tower as Map ?: Collections.emptyMap(), SysEnv.get())
        this.awsFargate = WaveFactory.isAwsBatchFargateMode(session.config)
        this.fusionLayer = fusion.enabled() && !WaveFactory.isFusionNative(session.config)
        this.s5cmdConfigUrl = session.config.navigate('wave.s5cmdConfigUrl') as URL
        this.endpoint = config.endpoint()
        this.condaChannels = session.getCondaConfig()?.getChannels() ?: DEFAULT_CONDA_CHANNELS
        log.debug "Wave config: $config"
        this.packer = new Packer().withPreserveFileTimestamp(config.preserveFileTimestamp())
        this.waveRegistry = new URI(endpoint).getAuthority()
        this.limiter = RateLimiter.create( config.httpOpts().maxRate().rate  )
        this.prefetchLimiter = RateLimiter.create( limiter.rate / 2 )
        // create cache
        this.cache = CacheBuilder<String, Handle>
            .newBuilder()
            .expireAfterWrite(config.tokensCacheMaxDuration().toSeconds(), TimeUnit.SECONDS)
            .build()
        // create http client
        this.httpClient = newHttpClient()
        checkVisibility()
    }

    /**
     * Wave downgrades a private request it cannot honour to public without an error, and the
     * response does not say which visibility the record got, so warn once for the two cases
     * Nextflow can see for itself.
     */
    protected void checkVisibility() {
        if( config.visibility() != WaveConfig.PRIVATE )
            return
        if( !tower.accessToken )
            log.warn "Wave records will be public: 'wave.visibility' is 'private', but no Seqera Platform access token was given - set 'tower.accessToken'"
        else if( config.freezeMode() && !config.buildRepository() )
            log.warn "Wave records will be public: 'wave.visibility' is 'private', but a frozen build without 'wave.build.repository' is pushed to the community registry"
    }

    /* only for testing */
    protected WaveClient() { }

    /**
     * Creates the main HTTP client for Wave/Tower API communication.
     * This client includes Bearer token authentication for secure API calls.
     *
     * @return An {@link HxClient} configured with authentication tokens
     */
    protected HxClient newHttpClient() {
        final refreshUrl = tower.refreshToken ? "${tower.endpoint}/oauth/access_token" : null
        return newHttpClientBuilder()
                .bearerToken(tower.accessToken)
                .refreshToken(tower.refreshToken)
                .refreshTokenUrl(refreshUrl)
                .retryConfig(config.retryOpts())
                .refreshCookiePolicy(CookiePolicy.ACCEPT_ALL)
                .build()
    }

    /**
     * Creates an {@link HxClient} builder with the common HTTP client configuration, including
     * the forward proxy settings which are also inherited by the internal token-refresh client.
     *
     * @return A pre-configured {@link HxClient.Builder}
     */
    protected HxClient.Builder newHttpClientBuilder() {
        final builder = HxClient.newBuilder()
                // seed the retry condition first: config() replaces the config builder (and its
                // proxy/auth), so it must precede withProxyConfig() and the auth settings below
                .config( HxConfig.newBuilder()
                        .retryCondition({ Object t -> retryCondition((Throwable) t) } as Predicate)
                        .build() )
                .version(HttpClient.Version.HTTP_1_1)
                .followRedirects(HttpClient.Redirect.NEVER)
                .connectTimeout(config.httpOpts().connectTimeout())
                // route through the forward proxy when configured
                .withProxyConfig(ProxyConfig.proxyConfig())
        // use virtual threads executor if enabled
        if( Threads.useVirtual() )
            builder.executor(Executors.newVirtualThreadPerTaskExecutor())
        return builder
    }

    /**
     * Creates an HTTP client without authentication for fetching external resources.
     * <p>
     * This client is used for requests to external URLs (e.g., public S3 buckets)
     * that do not require or support Bearer token authentication. Services like
     * AWS S3 reject requests with unsupported Authorization headers.
     *
     * @return An {@link HxClient} without authentication configuration
     * @see #newHttpClient() for authenticated Wave/Tower API calls
     */
    @Memoized
    protected HxClient plainHttpClient() {
        return newHttpClientBuilder()
                .retryConfig(config.retryOpts())
                .build()
    }

    /**
     * Retry-on-exception rule for the Wave/Tower HTTP clients. Retries the httpx default network
     * conditions, plus a request timeout raised after the request was sent - which the httpx
     * default deliberately excludes (see {@link HxConfig#defaultRetryCondition}) - so a single
     * transient stall does not fail an otherwise recoverable request.
     */
    protected static boolean retryCondition(Throwable t) {
        return HxConfig.defaultRetryCondition(t) || t instanceof HttpTimeoutException
    }

    WaveConfig config() { return config }

    protected ContainerLayer makeLayer(ResourcesBundle bundle) {
        final result = packer.layer(bundle.content())
        return result
    }

    SubmitContainerTokenRequest makeRequest(WaveAssets assets) {
        ContainerConfig containerConfig = assets.containerConfig ?: new ContainerConfig()
        // prepend the bundle layer
        if( assets.moduleResources!=null && assets.moduleResources.hasEntries() ) {
            ContainerConfigHelper.prependLayer(containerConfig, makeLayer(assets.moduleResources))
        }
        // prepend project resources bundle
        if( assets.projectResources!=null && assets.projectResources.hasEntries() ) {
            ContainerConfigHelper.prependLayer(containerConfig, makeLayer(assets.projectResources))
        }

        if( !assets.containerImage && !assets.containerFile && !assets.packagesSpec )
            throw new IllegalArgumentException("Wave container request requires at least a image or container file or packages spec to build")

        if( assets.containerImage && assets.containerFile )
            throw new IllegalArgumentException("Wave container image and container file cannot be specified in the same request")

        if( assets.containerImage && assets.packagesSpec )
            throw new IllegalArgumentException("Wave container image and packages spec cannot be specified in the same request")

        if( assets.containerFile && assets.packagesSpec )
            throw new IllegalArgumentException("Wave containerFile file and packages spec cannot be specified in the same request")

        if( config.mirrorMode() && config.freezeMode() )
            throw new IllegalArgumentException("Wave configuration setting 'wave.mirror' and 'wave.freeze' conflicts each other")

        if( config.mirrorMode() && !config.buildRepository() )
            throw new IllegalArgumentException("Wave configuration setting 'wave.mirror' requires the use of 'wave.build.repository' to define the target registry")

        if( config.mirrorMode() && !assets.containerImage )
            throw new IllegalArgumentException("Invalid container mirror operation - missing source container")

        if( config.mirrorMode() && containerConfig ) {
            log.warn1("Wave configuration setting 'wave.mirror' conflicts with the use of module bundles - ignoring custom config for container: $assets.containerImage")
            containerConfig = null
        }

        return new SubmitContainerTokenRequest(
                containerImage: assets.containerImage,
                containerPlatform: assets.containerPlatform,
                containerConfig: containerConfig,
                containerFile: assets.dockerFileEncoded(),
                packages: assets.packagesSpec,
                buildRepository: config().buildRepository(),
                cacheRepository: config.cacheRepository(),
                timestamp: OffsetDateTime.now().toString(),
                fingerprint: assets.fingerprint(),
                freeze: config.freezeMode(),
                format: assets.singularity ? 'sif' : null,
                dryRun: ContainerInspectMode.dryRun(),
                mirror: config.mirrorMode(),
                soci: config.sociMode() && !assets.singularity,
                scanMode: config.scanMode(),
                scanLevels: config.scanAllowedLevels(),
                buildCompression: config.buildCompression(),
                buildTemplate: config.buildTemplate(),
                visibility: config.visibility()
        )
    }

    SubmitContainerTokenResponse sendRequest(WaveAssets assets) {
        final req = makeRequest(assets)
        req.towerAccessToken = tower.accessToken
        req.towerRefreshToken = tower.refreshToken
        req.towerWorkspaceId = tower.workspaceId
        req.towerEndpoint = tower.endpoint
        req.workflowId = tower.workflowId
        return sendRequest(req)
    }

    SubmitContainerTokenResponse sendRequest(String image) {
        final ContainerConfig containerConfig = resolveContainerConfig()
        final request = new SubmitContainerTokenRequest(
                containerImage: image,
                containerConfig: containerConfig,
                towerAccessToken: tower.accessToken,
                towerWorkspaceId: tower.workspaceId,
                towerEndpoint: tower.endpoint,
                workflowId: tower.workflowId,
                freeze: config.freezeMode(),
                dryRun: ContainerInspectMode.dryRun(),
                mirror: config.mirrorMode(),
                soci: config.sociMode(),
                scanMode: config.scanMode(),
                scanLevels: config.scanAllowedLevels(),
                buildCompression: config.buildCompression(),
                buildTemplate: config.buildTemplate(),
                visibility: config.visibility()
        )
        return sendRequest(request)
    }

    private void checkLimiter() {
        final ts = System.currentTimeMillis()
        try {
            if( WavePrefetchObserver.isPrefetchThread() )
                prefetchLimiter.acquire()
            limiter.acquire()
        } finally {
            final delta = System.currentTimeMillis()-ts
            if( delta>0 )
                log.debug "Request limiter blocked ${Duration.ofMillis(delta)}"
        }
    }


    SubmitContainerTokenResponse sendRequest(SubmitContainerTokenRequest request) {
        checkLimiter()
        return sendRequest0(request, 1)
    }

    SubmitContainerTokenResponse sendRequest0(SubmitContainerTokenRequest request, int attempt) {
        assert endpoint, 'Missing wave endpoint'
        assert !endpoint.endsWith('/'), "Endpoint url must not end with a slash - offending value: $endpoint"

        // set the request access token
        request.towerAccessToken = httpClient.currentJwtToken
        request.towerRefreshToken = httpClient.currentRefreshToken

        final trace = TraceUtils.rndTrace()
        final body = JsonOutput.toJson(request)
        final uri = URI.create("${endpoint}/v1alpha2/container")
        log.debug "Wave request: $uri; attempt=$attempt - request: $request"
        final req = HttpRequest.newBuilder()
                .uri(uri)
                .headers('Content-Type','application/json', 'Traceparent', trace)
                .POST(HttpRequest.BodyPublishers.ofString(body))
                .build()

        try {
            final resp = httpClient.sendAsString(req)
            log.debug "Wave response: statusCode=${resp.statusCode()}; body=${resp.body()}"
            if( resp.statusCode()==200 )
                return jsonToSubmitResponse(resp.body())
            else
                throw new BadResponseException("Wave invalid response: POST ${uri} [${resp.statusCode()}] ${resp.body()}")
        }
        catch (IOException e) {
            throw new IllegalStateException("Unable to connect Wave service: $endpoint - cause: ${describeFailure(e)}", e)
        }
    }

    /**
     * Describe an I/O failure including its exception type and cause chain. The JDK HTTP client
     * raises connection and DNS failures as a {@link java.net.ConnectException} with a null message,
     * so the message alone does not tell what went wrong.
     */
    static protected String describeFailure(Throwable error) {
        final result = new ArrayList<String>()
        for( Throwable t=error; t!=null && result.size()<3; t=t.cause ) {
            result.add(t.message ? "${t.class.name}: ${t.message}".toString() : t.class.name)
            if( t.cause==t )
                break
        }
        return result.join(' <- ')
    }

    protected ContainerStatusResponse jsonToContainerStatusResponse(String body) {
        final obj = new JsonSlurper().parseText(body) as Map
        return new ContainerStatusResponse(
            obj.id as String,
            obj.status as ContainerStatus,
            obj.buildId as String,
            obj.mirrorId as String,
            obj.scanId as String,
            obj.vulnerabilities as Map<String,Integer>,
            obj.succeeded as Boolean,
            obj.reason as String,
            obj.detailsUri as String,
            Instant.parse(obj.creationTime as String),
            null
        )
    }

    protected BuildStatusResponse jsonToBuildStatusResponse(String body) {
        final obj = new JsonSlurper().parseText(body) as Map
        new BuildStatusResponse(
            obj.id as String,
            obj.status as BuildStatusResponse.Status,
            obj.startTime ? Instant.parse(obj.startTime as String) : null,
            obj.duration ? Duration.ofMillis(obj.duration as double * 1_000 as long) : null,
            obj.succeeded as Boolean
        )
    }

    protected SubmitContainerTokenResponse jsonToSubmitResponse(String body) {
        return RESPONSE_GSON.fromJson(body, SubmitContainerTokenResponse)
    }

    protected ContainerConfig jsonToContainerConfig(String json) {
        final type = new TypeToken<ContainerConfig>(){}.getType()
        return new Gson().fromJson(json, type)
    }

    protected URL defaultFusionUrl(String platform, boolean snapshots=fusion.snapshotsEnabled()) {
        final isArm = platform.tokenize('/')?.contains('arm64')
        return isArm
                ? fusionArm64(snapshots)
                : fusionAmd64(snapshots)
    }

    /**
     * Whether the task gets the Fusion snapshot layer: the Seqera executor
     * {@code seqera/fusion.snapshot} process hint when set, else {@code fusion.snapshots}
     */
    protected boolean snapshotsEnabled(TaskRun task) {
        // the hint is checked against the session default executor, not the task's own: like the native
        // Fusion mode, it is meant for runs where all processes use the Seqera executor, so a run mixing
        // a non-Seqera default executor with per-process `executor 'seqera'` is not supported
        if( !WaveFactory.isSeqeraExecutor(session.config) )
            return fusion.snapshotsEnabled()
        final hints = task.config.getHints()
        final value = hints.containsKey(SNAPSHOT_HINT) ? hints.get(SNAPSHOT_HINT) : hints.get(SNAPSHOT_HINT.substring('seqera/'.length()))
        return value != null ? Boolean.parseBoolean(value.toString().trim()) : fusion.snapshotsEnabled()
    }

    protected URL fusionAmd64(boolean snapshots) {
        final url = snapshots
                ? FusionConfig.DEFAULT_SNAPSHOT_AMD64_URL
                : FusionConfig.DEFAULT_FUSION_AMD64_URL
        return URI.create(fusion.targetFusionUrl(url)).toURL()
    }

    protected URL fusionArm64(boolean snapshots) {
        final url = snapshots
            ? FusionConfig.DEFAULT_SNAPSHOT_ARM64_URL
            : FusionConfig.DEFAULT_FUSION_ARM64_URL
        return URI.create(fusion.targetFusionUrl(url)).toURL()
    }

    protected URL defaultS5cmdUrl(String platform) {
        final isArm = platform.tokenize('/')?.contains('arm64')
        return isArm
            ? new URL(DEFAULT_S5CMD_ARM64_URL)
            : new URL(DEFAULT_S5CMD_AMD64_URL)
    }

    protected static URI replaceFusionArch(URI uri, String platform) {
        if( uri.scheme == 'file' )
            return uri
        final isArm = platform.tokenize('/')?.contains('arm64')
        final targetArch = isArm ? 'arm64' : 'amd64'
        final original = uri.toString()
        final replaced = original.replaceAll(/(?<=[-_])(amd64|arm64)(?=\.)/, targetArch)
        return replaced != original ? new URI(replaced) : uri
    }

    ContainerConfig resolveContainerConfig(String platform = DEFAULT_DOCKER_PLATFORM, boolean snapshots=fusion.snapshotsEnabled()) {
        final uris = new ArrayList<URI>(config.containerConfigUrl().collect { it.toURI() })
        final platforms = platform ? platform.tokenize(',') : List.of(DEFAULT_DOCKER_PLATFORM)
        if( fusionLayer ) {
            final customUri = fusion.containerConfigURI()
            for( String p : platforms ) {
                final fusionUri = customUri ? replaceFusionArch(customUri, p.trim()) : defaultFusionUrl(p.trim(), snapshots).toURI()
                uris.add(fusionUri)
            }
        }
        if( awsFargate ) {
            final s5cmdUrl = s5cmdConfigUrl ?: defaultS5cmdUrl(platform)
            uris.add(s5cmdUrl.toURI())
        }
        if( !uris )
            return null
        def result = new ContainerConfig()
        for( URI it : uris ) {
            // append each config to the other - the last has priority
            result = ContainerConfigHelper.merge(result, fetchContainerConfig(it))
        }
        return result
    }

    @Memoized
    synchronized protected ContainerConfig fetchContainerConfig(URI configURI) {
        log.debug "Wave fetch container config: $configURI"
        final scheme = configURI.scheme
        if( scheme == 'http' || scheme == 'https' )
            return fetchContainerConfig(configURI.toURL())
        if( scheme == 'file' )
            return fetchContainerConfig(Paths.get(configURI))
        throw new IllegalArgumentException("Unsupported container config URI scheme: $scheme")
    }

    protected ContainerConfig fetchContainerConfig(Path configPath) {
        log.debug "Wave read local container config: $configPath"
        try {
            return jsonToContainerConfig(configPath.text)
        }
        catch( Exception e ) {
            throw new IllegalStateException("Cannot read Fusion container config from $configPath", e)
        }
    }

    protected ContainerConfig fetchContainerConfig(URL configUrl) {
        log.debug "Wave request container config: $configUrl"
        final req = HttpRequest.newBuilder()
                .uri(configUrl.toURI())
                .headers('Content-Type','application/json')
                .GET()
                .build()

        final resp = plainHttpClient().sendAsString(req)
        final code = resp.statusCode()
        final body = resp.body()
        if( code>=200 && code<400 ) {
            log.debug "Wave container config response: [$code] ${body}"
            return jsonToContainerConfig(resp.body())
        }
        throw new BadResponseException("Unexpected response for containerContainerConfigUrl \'$configUrl\': [${resp.statusCode()}] ${resp.body()}")
    }

    protected void checkConflicts(Map<String,String> attrs, String name) {
        if( attrs.container && attrs.conda ) {
            throw new IllegalArgumentException("Process '${name}' declares both 'container' and 'conda' directives that conflict each other")
        }
        checkConflicts0(attrs, name, 'dockerfile')
        checkConflicts0(attrs, name, 'singularityfile')
    }

    protected void checkConflicts0(Map<String,String> attrs, String name, String fileType) {
        if( attrs.get(fileType) && attrs.conda ) {
            throw new IllegalArgumentException("Process '${name}' declares both a 'conda' directive and a module bundle $fileType that conflict each other")
        }
        if( attrs.container && attrs.get(fileType) ) {
            throw new IllegalArgumentException("Process '${name}' declares both a 'container' directive and a module bundle $fileType that conflict each other")
        }
    }

    Map<String,String> resolveConflicts(Map<String,String> attrs, List<String> strategy) {
        final result = new HashMap<String,String>()
        for( String it : strategy ) {
            if( attrs.get(it) ) {
                return [(it): attrs.get(it)]
            }
        }
        return result
    }

    protected List<String> patchStrategy(List<String> strategy, boolean singularity) {
        if( !singularity )
            return strategy
        // when singularity is enabled, replaces `dockerfile` with `singularityfile`
        // in the strategy if not specified explicitly
        final p = strategy.indexOf('dockerfile')
        if( p!=-1 && !strategy.contains('singularityfile') ) {
            final result = new ArrayList(strategy)
            result.remove(p)
            result.add(p, 'singularityfile')
            return Collections.<String>unmodifiableList(result)
        }
        return strategy
    }

    static Architecture defaultArch() {
        try {
            return new Architecture(SysHelper.getArch())
        }
        catch (Exception e) {
            log.debug "Unable to detect system arch", e
            return null
        }
    }

    @Memoized
    WaveAssets resolveAssets(TaskRun task, String containerImage, boolean singularity) {
        // get the bundle
        final bundle = task.getModuleBundle()
        // get the architecture
        final dockerArch = task.getContainerPlatform()
        // compose the request attributes
        def attrs = new HashMap<String,String>()
        attrs.container = containerImage
        attrs.conda = task.config.conda as String
        if( bundle!=null && bundle.dockerfile ) {
            attrs.dockerfile = bundle.dockerfile.text
        }
        if( bundle!=null && bundle.singularityfile ) {
            attrs.singularityfile = bundle.singularityfile.text
        }

        // validate request attributes
        final strategy = config().strategy()
        if( strategy )
            attrs = resolveConflicts(attrs, patchStrategy(strategy, singularity))
        else
            checkConflicts(attrs, task.lazyName())

        // Wave cannot change a Singularity image URL, use it as is
        // (unless Fusion needs Wave to add its layer)
        final engine = task.getContainerConfig()?.getEngine()
        if( engine in ['singularity','apptainer'] && FileHelper.getUrlProtocol(attrs.container) && !fusionLayer )
            return null

        //  resolve the wave assets
        return resolveAssets0(attrs, bundle, singularity, dockerArch, snapshotsEnabled(task))
    }

    protected WaveAssets resolveAssets0(Map<String,String> attrs, ResourcesBundle bundle, boolean singularity, String platform, boolean snapshots) {

        final scriptType = singularity ? 'singularityfile' : 'dockerfile'
        String containerScript = attrs.get(scriptType)
        final containerImage = attrs.container
        PackagesSpec packagesSpec = null

        /*
         * If 'conda' directive is specified use it to create a container file
         * to assemble the target container
         */
        if( attrs.conda ) {
            if( containerScript )
                throw new IllegalArgumentException("Unexpected conda and $scriptType conflict while resolving wave container")

            // map the recipe to a dockerfile
            if( isCondaRemoteFile(attrs.conda) ) {
                packagesSpec = new PackagesSpec()
                    .withType(PackagesSpec.Type.CONDA)
                    .withChannels(condaChannels)
                    .withCondaOpts(config.condaOpts())
                    .withEntries(List.of(attrs.conda))
            }
            else {
                if( isCondaLocalFile(attrs.conda) ) {
                    // 'conda' attribute is the path to the local conda environment
                    // note: ignore the 'channels' attribute because they are supposed to be provided by the conda file
                    final condaFile = DockerHelper.condaFileFromPath(attrs.conda, null)
                    packagesSpec = new PackagesSpec()
                        .withType(PackagesSpec.Type.CONDA)
                        .withCondaOpts(config.condaOpts())
                        .withEnvironment(condaFile.bytes.encodeBase64().toString())
                }
                else {
                    // 'conda' attributes is resolved as the conda packages to be used
                    packagesSpec = new PackagesSpec()
                        .withType(PackagesSpec.Type.CONDA)
                        .withChannels(condaChannels)
                        .withCondaOpts(config.condaOpts())
                        .withEntries(DockerHelper.condaPackagesToList(attrs.conda))
                }

            }
        }

        /*
         * The process should declare at least a container image name via 'container' directive
         * or a dockerfile file to build, otherwise there's no job to be done by wave
         */
        if( !containerScript && !containerImage && !packagesSpec ) {
            return null
        }

        /*
         * project level resources i.e. `ROOT/bin/` directory files
         * are only uploaded when using fusion
         */
        final projectRes = config.bundleProjectResources() && session.binDir
                    ? projectResources(session.binDir)
                    : null

        // check is a valid container image
        WaveAssets.validateContainerName(containerImage)
        // read the container config and go ahead
        final containerConfig = this.resolveContainerConfig(platform, snapshots)
        return new WaveAssets(
                    containerImage,
                    platform,
                    bundle,
                    containerConfig,
                    containerScript,
                    packagesSpec,
                    projectRes,
                    singularity)
    }

    @Memoized
    protected ResourcesBundle projectResources(Path path) {
        log.debug "Wave assets bundle bin resources: $path"
        // place project 'bin' resources under '/usr/local'
        // see https://unix.stackexchange.com/questions/8656/usr-bin-vs-usr-local-bin-on-linux
        return path && path.parent
                ? ResourcesBundle.scan( path.parent, [filePattern: "$path.name/**", baseDirectory:'usr/local'] )
                : null
    }

    ContainerInfo fetchContainerImage(WaveAssets assets) {
        try {
            // compute a unique hash for this request assets
            final key = assets.fingerprint()
            log.trace "Wave fingerprint: $key; assets: $assets"
            // get from cache or submit a new request
            final resp = cache.get(key, () -> {
                final ret = sendRequest(assets);
                responses.put(key,new Handle(ret,Instant.now()));
                return ret
            })
            return new ContainerInfo(assets.containerImage, resp.targetImage, key)
        }
        catch ( UncheckedExecutionException e ) {
            throw e.cause
        }
    }

    protected boolean checkContainerCompletion(Handle handle) {
        final long maxAwait = config.buildMaxDuration().toMillis()
        final startTime = handle.createdAt.toEpochMilli()
        final containerImage = handle.response.targetImage
        final requestId = handle.response.requestId
        final resp = containerStatus(requestId)
        if( resp.status==ContainerStatus.DONE ) {
            if( resp.succeeded )
                return true
            def msg = "Wave provisioning for container '${containerImage}' did not complete successfully"
            if( resp.reason )
                msg += "\n- Reason: ${resp.reason}"
            if( resp.detailsUri )
                msg += "\n- Find out more here: ${resp.detailsUri}"
            throw new ProcessUnrecoverableException(msg)
        }
        if( System.currentTimeMillis()-startTime > maxAwait ) {
            final msg = "Wave provisioning for container '${containerImage}' is exceeding max allowed duration (${config.buildMaxDuration()}) - check details here: ${endpoint}/view/containers/${requestId}"
            throw new ProcessUnrecoverableException(msg)
        }
        // this is expected to be invoked ~ every seconds, therefore
        // print an info message after 10 seconds or every 200 seconds
        if( ((handle.iteration++)-10) % 200 == 0 ) {
            log.info "Awaiting container provisioning: $containerImage"
        }
        return false
    }

    protected boolean checkBuildCompletion(Handle handle) {
        final long maxAwait = config.buildMaxDuration().toMillis()
        final startTime = handle.createdAt.toEpochMilli()
        final containerImage = handle.response.targetImage
        final buildId = handle.response.buildId
        final resp = buildStatus(buildId)
        if( resp.status==BuildStatusResponse.Status.COMPLETED ) {
            if( resp.succeeded )
                return true
            final msg = "Wave provisioning for container '${containerImage}' did not complete successfully - check details here: ${endpoint}/view/builds/${buildId}"
            throw new ProcessUnrecoverableException(msg)
        }
        if( System.currentTimeMillis()-startTime > maxAwait ) {
            final msg = "Wave provisioning for container '${containerImage}' is exceeding max allowed duration (${config.buildMaxDuration()}) - check details here: ${endpoint}/view/builds/${buildId}"
            throw new ProcessUnrecoverableException(msg)
        }
        // this is expected to be invoked ~ every seconds, therefore
        // print an info message after 10 seconds or every 200 seconds
        if( ((handle.iteration++)-10) % 200 == 0 ) {
            log.info "Awaiting container provisioning: $containerImage"
        }
        return false
    }

    boolean isContainerReady(String key) {
        final handle = responses.get(key)
        if( !handle ) {
            // image not handled by Wave (e.g. local or URL Singularity image)
            log.trace "Container key not handled by Wave, assume ready: $key"
            return true
        }
        if( handle.ready )
            return true
        return handle.ready = checkContainerReady(handle)
    }

    protected boolean checkContainerReady(Handle handle) {
        final resp = handle.response
        if( resp.requestId ) {
            return resp.succeeded
                    ? true
                    : checkContainerCompletion(handle)
        }
        if( resp.buildId && !resp.cached )
            return checkBuildCompletion(handle)
        else
            return true
    }

    ContainerMeta getContainerMeta(String key) {
        final handle = responses.get(key)
        if( !handle )
            return null
        final resp = handle.response
        final result = new ContainerMeta()
        result.requestTime = handle.createdAt?.atZone(ZoneId.systemDefault())?.toOffsetDateTime()
        result.requestId = resp.requestId
        result.sourceImage = resp.containerImage
        result.targetImage = resp.targetImage
        result.buildId = !resp.mirror ? resp.buildId : null
        result.mirrorId = resp.mirror ? resp.buildId : null
        result.scanId = resp.scanId
        result.cached = resp.cached
        result.freeze = resp.freeze
        return result
    }

    protected static int randomRange(int min, int max) {
        assert min<max
        Random rand = new Random();
        return rand.nextInt((max - min) + 1) + min;
    }

    protected ContainerStatusResponse containerStatus(String requestId) {
        final String statusEndpoint = endpoint + "/v1alpha2/container/${requestId}/status";
        final HttpRequest req = HttpRequest.newBuilder()
            .uri(URI.create(statusEndpoint))
            .headers("Content-Type","application/json")
            .GET()
            .build();

        final HttpResponse<String> resp = httpClient.sendAsString(req);
        log.debug("Wave container status response: statusCode={}; body={}", resp.statusCode(), resp.body())
        if( resp.statusCode()==200 ) {
            return jsonToContainerStatusResponse(resp.body())
        }
        else {
            String msg = String.format("Wave invalid response: GET %s [%s] %s", statusEndpoint, resp.statusCode(), resp.body());
            throw new BadResponseException(msg)
        }
    }

    @Deprecated
    protected BuildStatusResponse buildStatus(String buildId) {
        final String statusEndpoint = endpoint + "/v1alpha1/builds/${buildId}/status";
        final HttpRequest req = HttpRequest.newBuilder()
            .uri(URI.create(statusEndpoint))
            .headers("Content-Type","application/json")
            .GET()
            .build();

        final HttpResponse<String> resp = httpClient.sendAsString(req);
        log.debug("Wave build status response: statusCode={}; body={}", resp.statusCode(), resp.body())
        if( resp.statusCode()==200 ) {
            return jsonToBuildStatusResponse(resp.body())
        }
        else {
            String msg = String.format("Wave invalid response: GET %s [%s] %s", statusEndpoint, resp.statusCode(), resp.body());
            throw new BadResponseException(msg)
        }
    }

    static protected boolean isCondaLocalFile(String value) {
        if( value.contains('\n') )
            return false
        if( value.startsWith('http://') || value.startsWith('https://') )
            return false
        if( value.startsWith('/') && !value.contains('\n') )
            return true
        return value.endsWith('.yaml') || value.endsWith('.yml') || value.endsWith('.txt')
    }

    static protected boolean isCondaRemoteFile(String value) {
        value.startsWith('http://') || value.startsWith('https://')
    }

}
