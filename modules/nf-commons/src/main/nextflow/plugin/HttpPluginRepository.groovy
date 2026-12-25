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


import java.net.http.HttpRequest
import java.net.http.HttpResponse
import java.nio.file.Files
import java.nio.file.Path
import java.util.concurrent.ConcurrentHashMap

import nextflow.serde.gson.GsonEncoder
import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import io.seqera.http.HxClient
import io.seqera.npr.api.schema.v1.ListDependenciesResponse
import io.seqera.npr.api.schema.v1.PluginDependency
import nextflow.BuildInfo
import nextflow.util.ProxyConfig
import nextflow.util.RetryConfig
import org.pf4j.PluginRuntimeException
import org.pf4j.update.FileDownloader
import org.pf4j.update.FileVerifier
import org.pf4j.update.PluginInfo
import org.pf4j.update.PluginInfo.PluginRelease
import org.pf4j.update.SimpleFileDownloader
import org.pf4j.update.verifier.CompoundVerifier
/**
 * Represents an update repository served via an HTTP api.
 *
 * It implements PrefetchUpdateRepository so that all relevant
 * plugin metadata can be loaded with a single HTTP request, rather
 * than a request-per-plugin.
 *
 * Metadata is prefetched into memory when Nextflow starts and expires
 * upon termination (or when 'refresh()' is called).
 */
@Slf4j
@CompileStatic
class HttpPluginRepository implements PrefetchUpdateRepository {
    private final String id
    private final URI url
    private final HxClient httpClient
    private final String apiKey

    // Initialised eagerly so that getPlugin()/refresh() are safe to call even when prefetch()
    // was skipped (e.g. PluginUpdater skip-if-installed) or failed (non-fatal degradation).
    private Map<String, PluginInfo> plugins = new HashMap<>()

    // plain name of a moved plugin to its `canonicalId`
    private final Map<String,String> canonicalIds = new ConcurrentHashMap<>()

    HttpPluginRepository(String id, URI url, String apiKey=null) {
        this.id = id
        this.apiKey = apiKey
        // ensure url ends with a slash
        this.url = !url.toString().endsWith("/")
            ? URI.create(url.toString() + "/")
            : url
        this.httpClient = HxClient.newBuilder()
                .withProxyConfig(ProxyConfig.proxyConfig())
                .retryConfig(RetryConfig.config())
                .bearerToken(apiKey)
                .build()
    }

    // NOTE ON PREFETCHING
    //
    // The prefetch mechanism is used to work around a limitation in the
    // UpdateRepository interface from pf4j.
    //
    // Specifically, p4fj expects that getPlugins() returns a Map<> of all
    // metadata about all plugins. To implement this for an HTTP repository
    // would require either downloading the entire contents of the remote
    // repository or implementing a lazy map and making an HTTP request for
    // each required plugin.
    //
    // Instead we can use the list of configured plugins to load all relevant
    // metadata in a single HTTP request at startup, and use this to populate
    // the map. Once the prefetch is complete, this repository will behave
    // like any other implementation of UpdateRepository.
    @Override
    void prefetch(List<PluginRef> plugins) {
        if (!plugins)
            return
        try {
            this.plugins = fetchMetadata(plugins)
        }
        catch (PluginRuntimeException e) {
            // Don't abort Nextflow startup if the registry is unreachable or rate-limited:
            // downstream code will either resolve the plugins from the local store or fail
            // with a more specific error when the metadata is actually needed.
            log.warn "Failed to prefetch plugin metadata from ${url} - cause: ${e.message}"
            this.plugins = new HashMap<>()
        }
    }

    @Override
    String getId() {
        return id
    }

    @Override
    URL getUrl() {
        return url.toURL()
    }

    @Override
    Map<String, PluginInfo> getPlugins() {
        return Collections.unmodifiableMap(plugins)
    }

    @Override
    PluginInfo getPlugin(String id) {
        try {
            return fetchPlugin(id)
        }
        catch( PluginRuntimeException e ) {
            // pf4j asks each repository in turn: report "not found" so the next repository is still asked
            log.debug "Failed to fetch metadata for plugin ${id} from ${url} - cause: ${e.message}"
            return null
        }
    }

    /**
     * Like {@link #getPlugin(String)}, but throws the registry error instead of returning null.
     */
    PluginInfo fetchPlugin(String id) {
        if( plugins.containsKey(id) )
            return plugins.get(id)
        final fetched = fetchMetadataByIds([id])
        plugins.putAll(fetched)
        return fetched.get(id)
    }

    Map<String,String> getCanonicalIds() {
        return canonicalIds
    }

    @Override
    void refresh() {
        // nothing to refresh when no metadata was prefetched (null or empty): avoid a
        // pointless registry round-trip. In Groovy an empty or null map is falsy.
        if( !plugins )
            return
        plugins = fetchMetadataByIds(plugins.keySet())
    }

    @Override
    FileDownloader getFileDownloader() {
        return apiKey ? new AuthFileDownloader() : new SimpleFileDownloader()
    }

    /** Whether the given URL has the scheme, host and port of this registry */
    boolean serves(URL target) {
        final own = url.toURL()
        return own.protocol == target.protocol && own.host == target.host
            && (own.port == -1 ? own.defaultPort : own.port) == (target.port == -1 ? target.defaultPort : target.port)
    }

    /** Sends the registry token only to this registry */
    private class AuthFileDownloader extends SimpleFileDownloader {
        @Override
        protected Path downloadFileHttp(URL fileUrl) {
            if( !serves(fileUrl) )
                return super.downloadFileHttp(fileUrl)
            // HttpURLConnection drops the token on a redirect to another host, e.g. S3
            final conn = (HttpURLConnection) fileUrl.openConnection()
            try {
                conn.setRequestProperty('Authorization', "Bearer ${apiKey}")
                // a ConnectException is retried by PluginUpdater
                if( conn.responseCode != 200 )
                    throw new ConnectException("Unable to download plugin from: ${fileUrl} - http status: ${conn.responseCode}")
                final dir = Files.createTempDirectory('pf4j-update-downloader')
                dir.toFile().deleteOnExit()
                final file = dir.resolve(fileUrl.path.substring(fileUrl.path.lastIndexOf('/') + 1))
                conn.inputStream.withCloseable { Files.copy(it, file) }
                return file
            }
            finally {
                conn.disconnect()
            }
        }
    }

    @Override
    FileVerifier getFileVerifier() {
        return new CompoundVerifier()
    }

    // ----------------------------------------------------------------------------
    // http handling

    private Map<String, PluginInfo> fetchMetadataByIds(Collection<String> ids) {
        def specs = ids.collect(id -> new PluginRef(id, null))
        return fetchMetadata(specs)
    }

    private Map<String, PluginInfo> fetchMetadata(Collection<PluginRef> specs) {
        final ordered = specs.sort(false)
        return fetchMetadata0(ordered)
    }

    private Map<String, PluginInfo> fetchMetadata0(List<PluginRef> specs) {
        def pluginsParam = specs.collect { "${it.id}${it.version ? '@' + it.version : ''}" }.join(',')
        def uri = url.resolve("v1/plugins/dependencies?plugins=${URLEncoder.encode(pluginsParam, 'UTF-8')}&nextflowVersion=${URLEncoder.encode(BuildInfo.version, 'UTF-8')}")
        def req = HttpRequest.newBuilder()
            .uri(uri)
            .GET()
            .build()
        try {
            return sendAndParse(req, specs)
        }
        catch (PluginRuntimeException e) {
            throw e
        }
        catch (Exception e) {
            throw new PluginRuntimeException(e, "Unable to connect to %s - cause: %s", uri, e.message)
        }
    }

    private Map<String, PluginInfo> sendAndParse(HttpRequest req, List<PluginRef> specs) {
        final encoder = new GsonEncoder<ListDependenciesResponse>() {}
        final resp = httpClient.send(req, HttpResponse.BodyHandlers.ofString())
        final body = resp.body()
        log.debug "Registry request: ${resp.uri()}\n- code: ${resp.statusCode()}\n- body: ${body}"
        if( resp.statusCode() != 200 ) {
            def msg = "Invalid response while fetching plugin metadata from: ${req.uri()}\n- http status: ${resp.statusCode()}\n- response   : ${body}"
            // only a 400 means the registry may not support namespaces
            if( resp.statusCode() == 400 && specs.any { it.id.contains('/') } )
                msg += "\nThe registry may not support namespaced plugins"
            throw new PluginRuntimeException(msg)
        }
        try {
            final ListDependenciesResponse decoded = encoder.decode(body)
            if( decoded.plugins == null ) {
                throw new PluginRuntimeException("Failed to download plugin metadata: Failed to parse response body")
            }
            final result = new HashMap<String, PluginInfo>()
            for( PluginDependency plugin : decoded.plugins ) {
                if( plugin.releases ) {
                    final pluginInfo = mapToPluginInfo(plugin)
                    result.put(plugin.id, pluginInfo)
                    final canonicalId = plugin.canonicalId
                    if( canonicalId && isCanonicalId(plugin.id, canonicalId) ) {
                        result.put(canonicalId, pluginInfo)
                        // a move keeps the name
                        canonicalIds.put(PluginRef.name(canonicalId), canonicalId)
                    }
                    else if( canonicalId )
                        log.debug "Ignoring invalid canonicalId '${canonicalId}' for plugin ${plugin.id}"
                }
                else
                    log.debug "Registry ${resp.uri().host} has no releases for plugin: ${plugin}"
            }
            return result
        }
        catch( Exception e ) {
            final msg = "Unexpected error while fetching plugin metadata from: ${req.uri()}\n- message : ${e.message}\n- response: ${body}"
            throw new PluginRuntimeException(msg)
        }
    }

    // a move keeps the name: `nf-foo` or `myorg/nf-foo` can only have `myorg/nf-foo`
    private static boolean isCanonicalId(String id, String canonicalId) {
        try {
            return canonicalId.contains('/')
                && PluginRef.parse(canonicalId).id == canonicalId
                && (id.contains('/') ? canonicalId == id : PluginRef.name(canonicalId) == id)
        }
        catch( IllegalArgumentException e ) {
            return false
        }
    }

    /**
     * Maps a Plugin object from the repository API to a PluginInfo object for pf4j compatibility.
     * Handles conversion of OffsetDateTime to Date and ensures the releases collection is never null.
     *
     * @param plugin The Plugin object from the repository API response
     * @return A PluginInfo object compatible with pf4j's update repository interface
     */
    static protected PluginInfo mapToPluginInfo(PluginDependency plugin) {
        assert plugin.releases, "Plugin releases cannot be empty"

        final pluginInfo = new PluginInfo()
        pluginInfo.id = plugin.id
        pluginInfo.projectUrl = plugin.projectUrl
        pluginInfo.provider = plugin.provider

        // Map releases to PluginInfo.PluginRelease
        pluginInfo.releases = new ArrayList<>()
        for (def release : plugin.releases) {
            final pluginRelease = new PluginRelease()
            pluginRelease.version = release.version
            pluginRelease.date = release.date ? Date.from(release.date.toInstant()) : null
            pluginRelease.url = release.url
            pluginRelease.sha512sum = release.sha512sum
            pluginRelease.requires = release.requires
            pluginInfo.releases.add(pluginRelease)
        }

        return pluginInfo
    }

}
