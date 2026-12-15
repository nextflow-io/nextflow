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

package nextflow.module

import groovy.transform.CompileStatic
import io.seqera.http.HxClient
import io.seqera.npr.client.RegistryClient
import nextflow.config.RegistryConfig
import nextflow.scm.RepositoryProvider
import nextflow.util.ProxyConfig
import nextflow.util.RetryConfig

import java.net.http.HttpClient

/**
 * Factory for creating a {@link RegistryClient} configured from Nextflow's {@link RegistryConfig}.
 *
 * @author Jorge Ejarque <jorge.ejarque@seqera.io>
 */
@CompileStatic
class RegistryClientFactory {

    private static volatile RegistryClient instance

    static RegistryClient forConfig(RegistryConfig config) {
        final cfg = config ?: new RegistryConfig()
        // the configured registries are authoritative: use exactly the URLs declared in the
        // `registry` scope (which falls back to the default registry when none are configured)
        final urls = cfg.allUrls as List<String>
        // `getApiKey(url)` is the rule plugins and pipelines use: a private key never reaches the public registry
        final Map<String,String> keys = urls.collectEntries { String url -> [(url): cfg.getApiKey(url)] }
        return RegistryClient.withApiKeys(urls, keys, httpClient())
    }

    /** Client for the given registries; a null {@code apiKey} sends no credentials */
    static RegistryClient forUrls(List<String> urls, String apiKey) {
        return new RegistryClient(urls, apiKey, httpClient())
    }

    private static HxClient httpClient() {
        return HxClient.newBuilder()
            .withProxyConfig(ProxyConfig.proxyConfig())
            .retryConfig(RetryConfig.config())
            // same NXF_HTTPCLIENT_CONNECT_TIMEOUT as the Git provider
            .connectTimeout(RepositoryProvider.httpClientOpts().connectTimeout())
            .followRedirects(HttpClient.Redirect.NORMAL)
            .build()
    }

    static RegistryClient instance(RegistryConfig config) {
        if( instance == null ) {
            synchronized (RegistryClientFactory) {
                if( instance == null )
                    instance = forConfig(config)
            }
        }
        return instance
    }

    static void reset() {
        instance = null
    }
}
