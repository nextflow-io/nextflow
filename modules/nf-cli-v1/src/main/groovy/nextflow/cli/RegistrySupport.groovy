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

package nextflow.cli

import java.nio.file.Path

import groovy.transform.Canonical
import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import io.seqera.npr.client.RegistryClient
import nextflow.SysEnv
import nextflow.config.ConfigCmdAdapter
import nextflow.config.RegistryConfig
import nextflow.exception.AbortOperationException
import nextflow.module.ModuleInfo
import nextflow.module.PipelineSource
import nextflow.module.RegistryClientFactory
import nextflow.module.RegistryRunCache
import nextflow.script.ScriptFile
import nextflow.scm.AssetManager
import nextflow.scm.MultiRevisionRepository
import nextflow.scm.ProviderConfig

/**
 * Helpers for registry pipeline addresses in the project commands
 */
@Slf4j
@CompileStatic
class RegistrySupport {

    /**
     * Registry config from the user config, the `nextflow.config` in the launch directory, and the given config files
     */
    static RegistryConfig registryConfig(CmdBase cmd, List<Path> configFiles = []) {
        final config = new ConfigCmdAdapter()
            .setOptions(cmd.launcher.options)
            .setUserConfigFiles(configFiles)
            .setBaseDir(Path.of('.').toAbsolutePath().normalize())
            .build()
        return config.navigate('registry') as RegistryConfig ?: new RegistryConfig()
    }

    /** A registry pipeline address: the registry API URL, the pipeline name, and the API key to send */
    @Canonical
    static class RegistryAddress {
        String url
        String name
        String apiKey
    }

    /**
     * The registry addressed by a registry page URL, or by a registry host as hub ({@code -hub} or {@code NXF_HUB}).
     * A hub that is a Git provider name keeps addressing Git, as before. A page URL on a host that
     * is neither a Git provider nor a known registry is an error.
     *
     * @return the registry address, or {@code null} when {@code name} and {@code hub} address Git
     */
    static RegistryAddress registryAddress(String name, String hub, Closure<RegistryConfig> registryConfig) {
        final isUrl = name.startsWith('http://') || name.startsWith('https://')
        hub = hub ?: SysEnv.get('NXF_HUB')
        // cheap checks first, so that Git addresses never read the config
        if( !isUrl && !hub )
            return null
        final uri = isUrl ? toUri(name) : null
        // a registry URL is a pipeline page
        if( isUrl && !uri?.path?.contains('/pipelines/') )
            return null
        // a Git provider host is known without the launch config, e.g. a GitLab group named `pipelines`
        if( isUrl && isGitProviderHost(uri) )
            return null
        final providers = isUrl ? null : ProviderConfig.getDefaultProviderNames()
        if( !isUrl && hub in providers )
            return null
        final config = registryConfig.call()
        // the default public registry is always recognized, even when not configured
        final registries = config.allUrls + [RegistryConfig.DEFAULT_REGISTRY_URL]
        // a URL and a hub name a registry by its host, or host and port
        final api = registryOfHost(isUrl ? uri.authority : hub, registries)
        // an address names one registry, and the API key belongs to the primary one
        final apiKey = api && api == config.url ? config.apiKey : null
        if( isUrl ) {
            // a pipeline page on a host that is neither a Git provider nor a known registry
            if( !api )
                throw new AbortOperationException("Registry `${uri.authority}` is not configured -- add it to `registry.url`")
            // a registry URL must be a pipeline page; the scheme is ignored since requests use the configured API URL
            final prefix = (URI.create(pageUrl(api)).path ?: '') + '/pipelines/'
            if( !uri.path.startsWith(prefix) )
                return null
            return newAddress(api, uri.path.substring(prefix.length()).replaceFirst(/\/$/, ''), apiKey)
        }
        if( !api ) {
            final hosts = registries.collect { URI.create(it).authority }.unique()
            throw new AbortOperationException("Unknown repository provider or registry: `$hub` -- providers: ${providers.join(', ')}; registries: ${hosts.join(', ')}")
        }
        return newAddress(api, name, apiKey)
    }

    // checked here rather than when resolving the release, so that it applies offline too
    private static RegistryAddress newAddress(String api, String name, String apiKey) {
        if( name.contains('@') )
            throw new AbortOperationException("Not a valid registry pipeline address: ${name} -- give the version with the `-r` option")
        return new RegistryAddress(api, name, apiKey)
    }

    private static boolean isGitProviderHost(URI uri) {
        final domains = ProviderConfig.getDefaultProviderDomains()
        return domains.any { String it -> it.equalsIgnoreCase(uri.host) || it.equalsIgnoreCase(uri.authority) }
    }

    /**
     * Resolve the release of a registry address, only against the registry it names.
     *
     * @param revision The registry version, or {@code null} for the latest release
     */
    static PipelineSource resolveRelease(RegistryAddress address, String revision, RegistryClient client = null) {
        final release = PipelineSource.resolve(client ?: clientOf(address), address.name, revision)
        log.info "Using registry release ${address.name}@${release.version}" + (release.commitId ? " (commit ${release.commitId.take(10)})" : '')
        return release
    }

    private static RegistryClient clientOf(RegistryAddress address) {
        return RegistryClientFactory.forUrls([address.url], address.apiKey)
    }

    static RegistryRunCache runCache() {
        return new RegistryRunCache(AssetManager.assetsRoot.toPath())
    }

    /**
     * The installed copy of a registry pipeline. Online, the resolved release, installed when missing;
     * offline, the given version or else the highest installed one.
     */
    static Path installRelease(RegistryAddress address, String version, boolean offline, RegistryClient client = null) {
        final cache = runCache()
        if( offline ) {
            final installed = version ?: cache.versions(address.name)[0]
            if( !installed || !cache.has(address.name, installed) )
                throw new AbortOperationException("Unknown project `${address.name}${version ? '@' + version : ''}` -- NOTE: automatic download from remote repositories is disabled")
            return cache.dir(address.name, installed)
        }
        client = client ?: clientOf(address)
        final release = resolveRelease(address, version, client)
        if( !cache.has(release.name, release.version) )
            log.info "Downloading ${release.name}@${release.version} ..."
        return cache.install(release, client)
    }

    /**
     * Registry name of a pipeline in the run cache: from a registry address, or a plain
     * {@code scope/name} that is in the registry run cache and not in the Git one
     */
    static String cachedName(CmdBase cmd, String arg) {
        final name = registryAddress(arg, null) { registryConfig(cmd) }?.name
        if( name )
            return name
        final git = new File(AssetManager.assetsRoot, "${MultiRevisionRepository.REPOS_SUBDIR}/${arg}")
        return PipelineSource.isValidName(arg) && runCache().versions(arg) && !git.exists() ? arg : null
    }

    /** The installed version folder of a cached registry pipeline: the given version, or the highest one */
    static Path cachedDir(String name, String version) {
        final cache = runCache()
        final installed = version ?: cache.versions(name)[0]
        if( !installed || !cache.has(name, installed) )
            throw new AbortOperationException("Unknown project `${name}${version ? '@' + version : ''}`")
        return cache.dir(name, installed)
    }

    /** The script of an installed registry pipeline: {@code -main-script}, then the registry main script, then the manifest */
    static ScriptFile scriptFile(String name, Path dir, String mainScript) {
        final info = ModuleInfo.load(dir)
        final main = mainScript ?: info.workflowPath
        final file = main ? dir.resolve(main).toFile() : new AssetManager().setLocalPath(dir.toFile()).getMainScriptFile()
        if( !file.exists() )
            throw new AbortOperationException("Missing script file: '${file}'")
        final result = new ScriptFile(file)
        result.projectName = name
        result.repository = info.repositoryUrl
        result.revisionInfo = new AssetManager.RevisionInfo(info.commitId, info.version, AssetManager.RevisionInfo.Type.TAG)
        return result
    }

    /** Base URL of the registry web pages: the API URL without {@code /api} */
    static String pageUrl(String apiUrl) {
        return apiUrl.replaceFirst(/\/api\/?$/, '')
    }

    private static String registryOfHost(String host, Collection<String> registryUrls) {
        return registryUrls.find { final uri = URI.create(it); uri.host?.equalsIgnoreCase(host) || uri.authority?.equalsIgnoreCase(host) }
    }

    /** A URL that {@link URI} can't parse is not a registry URL, so it is left to Git */
    private static URI toUri(String url) {
        try {
            return URI.create(url)
        }
        catch( IllegalArgumentException e ) {
            return null
        }
    }
}
