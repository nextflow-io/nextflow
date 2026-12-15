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

package nextflow.config

import groovy.transform.CompileStatic
import nextflow.SysEnv
import nextflow.config.spec.ConfigOption
import nextflow.config.spec.ConfigScope
import nextflow.config.spec.ScopeName
import nextflow.script.dsl.Description

/**
 * Configuration scope for module registry settings
 *
 * @author Jorge Ejarque <jorge.ejarque@seqera.io>
 */
@ScopeName("registry")
@Description("""
    The `registry` scope provides configuration for the Nextflow module registry.
    This includes the registry URL(s) and API key for authentication.
""")
@CompileStatic
class RegistryConfig implements ConfigScope {

    public static final String DEFAULT_REGISTRY_URL = 'https://registry.nextflow.io/api'

    @ConfigOption(types=[String])
    @Description("Registry URL or list of registry URLs in priority order (primary URL first)")
    private final Collection<String> url

    @ConfigOption(types=[String, Map])
    @Description("API key for all registries, or a map of registry host (`host` or `host:port`) to API key")
    private final Object apiKey

    /* required by extension point -- do not remove */
    RegistryConfig() {
        this.url = [DEFAULT_REGISTRY_URL]
        this.apiKey = null
    }

    RegistryConfig(Map opts) {
        final urlObject = opts.url ?: [DEFAULT_REGISTRY_URL]
        if (urlObject instanceof Collection)
            this.url = (urlObject as Collection<String>).collect { it.replaceAll(/\/+$/, '') }
        else
            this.url = [urlObject.toString().replaceAll(/\/+$/, '')]
        this.apiKey = opts.apiKey instanceof Map
            ? (opts.apiKey as Map).collectEntries { k, v -> [k.toString().toLowerCase(), v instanceof CharSequence ? v.toString() : null] }
            : opts.apiKey?.toString()
    }

    /**
     * Get the primary (first) registry URL
     *
     * @return The primary registry URL
     */
    String getUrl() {
        return this.url ? url[0] as String : DEFAULT_REGISTRY_URL
    }

    /**
     * Get all registry URLs (primary first, fallbacks after)
     *
     * @return Collection of registry URLs
     */
    Collection<String> getAllUrls() {
        return this.url ?: [DEFAULT_REGISTRY_URL]
    }

    /**
     * Get the API key for one registry.
     *
     * @return The map entry for the host, or the single key (else NXF_REGISTRY_TOKEN)
     */
    String getApiKey(String registryUrl) {
        return apiKey instanceof Map
            ? hostKey(apiKey as Map, registryUrl)
            : apiKey ?: SysEnv.get('NXF_REGISTRY_TOKEN')
    }

    private static String hostKey(Map keys, String registryUrl) {
        final u = parse(registryUrl)
        if( !u )
            return null
        final host = u.port == -1 || u.port == u.defaultPort ? u.host : "${u.host}:${u.port}".toString()
        return keys[host.toLowerCase()] as String
    }

    private static URL parse(String url) {
        try {
            return URI.create(url).toURL()
        }
        catch( Exception e ) {
            return null
        }
    }
}
