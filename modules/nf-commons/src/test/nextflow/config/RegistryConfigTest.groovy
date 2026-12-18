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

import nextflow.SysEnv
import spock.lang.Specification

/**
 * Tests for RegistryConfig
 *
 * @author Jorge Ejarque <jorge.ejarque@seqera.io>
 */
class RegistryConfigTest extends Specification {

    def 'should create config with default values'() {
        when:
        def config = new RegistryConfig()

        then:
        config.url == RegistryConfig.DEFAULT_REGISTRY_URL
        config.allUrls == [RegistryConfig.DEFAULT_REGISTRY_URL]
        config.apiKey == null
    }

    def 'should initialize with custom URL as string'() {
        when:
        def config = new RegistryConfig([url: 'https://custom.registry.com'])

        then:
        config.url == 'https://custom.registry.com'
        config.allUrls == ['https://custom.registry.com']
    }

    def 'should initialize with URL as list'() {
        when:
        def config = new RegistryConfig([url: ['https://primary.registry.com', 'https://fallback.registry.com']])

        then:
        config.url == 'https://primary.registry.com'
        config.allUrls == ['https://primary.registry.com', 'https://fallback.registry.com']
    }

    def 'should use default URL when none provided'() {
        when:
        def config = new RegistryConfig([:])

        then:
        config.url == RegistryConfig.DEFAULT_REGISTRY_URL
        config.allUrls == [RegistryConfig.DEFAULT_REGISTRY_URL]
        config.apiKey == null
    }

    def 'should initialize with apiKey'() {
        when:
        def config = new RegistryConfig([url: 'https://registry.com', apiKey: 'token123'])

        then:
        config.apiKey == 'token123'
    }



    def 'should fall back to NXF_REGISTRY_TOKEN env var when apiKey not set'() {
        given:
        SysEnv.push([NXF_REGISTRY_TOKEN: 'env_var_token'])
        def config = new RegistryConfig([url: 'https://registry.com'])

        expect:
        // Without env var set, returns null
        config.apiKey == 'env_var_token'

        cleanup:
        SysEnv.pop()
    }

    def 'should give the API key only to the primary registry'() {
        given:
        def config = new RegistryConfig([url: ['https://a.com/api/', 'https://b.com/api'], apiKey: 'k'])

        expect:
        config.getApiKey(REGISTRY) == EXPECTED

        where:
        REGISTRY                | EXPECTED
        'https://a.com/api'     | 'k'
        'https://b.com/api'     | null
        null                    | null
    }

    def 'should use the Platform token only for registries served by Platform'() {
        given:
        SysEnv.push(ENV)

        expect:
        new RegistryConfig([url: REGISTRY], TOWER).getApiKey(REGISTRY) == EXPECTED

        cleanup:
        SysEnv.pop()

        where:
        REGISTRY                                            | TOWER                                             | ENV                                                   | EXPECTED
        'https://api.cloud.seqera.io/registry'              | [:]                                               | [TOWER_ACCESS_TOKEN: 'tw']                            | 'tw'
        'https://API.cloud.seqera.io:443/registry'          | [:]                                               | [TOWER_ACCESS_TOKEN: 'tw']                            | 'tw'
        'https://tower.acme.com/api/registry'               | [endpoint: 'https://tower.acme.com/api']          | [TOWER_ACCESS_TOKEN: 'tw']                            | 'tw'
        'https://tower.acme.com/api/registry'               | [:]                                               | [TOWER_ACCESS_TOKEN: 'tw', TOWER_API_ENDPOINT: 'https://tower.acme.com/api'] | 'tw'
        'https://tower.acme.com/api/registry'               | [endpoint: 'https://tower.acme.com/api', accessToken: 'cfg'] | [:]                                        | 'cfg'
        'https://api.cloud.seqera.io/registry'              | [:]                                               | [TOWER_ACCESS_TOKEN: 'tw', NXF_REGISTRY_TOKEN: 'nxf'] | 'nxf'
        'http://api.cloud.seqera.io/registry'               | [:]                                               | [TOWER_ACCESS_TOKEN: 'tw']                            | null
        'https://registry.example.com/api'                  | [:]                                               | [TOWER_ACCESS_TOKEN: 'tw']                            | null
        'https://api.cloud.seqera.io/registry'              | [accessToken: 'cfg']                              | [TOWER_WORKFLOW_ID: '1', TOWER_ACCESS_TOKEN: 'tw']    | 'tw'
        'registry.acme.com/api'                             | [:]                                               | [TOWER_ACCESS_TOKEN: 'tw']                            | null
        'https://api.cloud.seqera.io/registry'              | [:]                                               | [TOWER_ACCESS_TOKEN: 'tw', TOWER_API_ENDPOINT: 'api.cloud.seqera.io'] | null
        'registry.acme.com/api'                             | [:]                                               | [:]                                                   | null
    }

    def 'should choose the Platform token per registry URL'() {
        given:
        SysEnv.push([TOWER_ACCESS_TOKEN: 'tw'])
        def config = new RegistryConfig([url: ['https://api.cloud.seqera.io/registry', RegistryConfig.DEFAULT_REGISTRY_URL]])

        expect:
        config.getApiKey('https://api.cloud.seqera.io/registry') == 'tw'
        config.getApiKey(RegistryConfig.DEFAULT_REGISTRY_URL) == null

        cleanup:
        SysEnv.pop()
    }

    def 'should give the Platform token to a Platform registry that is not the primary'() {
        given:
        SysEnv.push([TOWER_ACCESS_TOKEN: 'tw'])
        def config = new RegistryConfig([url: ['https://registry.acme.com/api', 'https://api.cloud.seqera.io/registry'], apiKey: 'acme'])

        expect:
        config.getApiKey('https://registry.acme.com/api') == 'acme'
        config.getApiKey('https://api.cloud.seqera.io/registry') == 'tw'

        cleanup:
        SysEnv.pop()
    }

    def 'should give the publish target the API key, else the Platform token'() {
        given:
        SysEnv.push([TOWER_ACCESS_TOKEN: 'tw'])
        def config = new RegistryConfig([url: ['https://a.com/api'], apiKey: KEY])

        expect:
        config.getPublishKey(TARGET) == EXPECTED

        cleanup:
        SysEnv.pop()

        where:
        KEY     | TARGET                                    | EXPECTED
        'k'     | 'https://b.com/api'                       | 'k'
        null    | 'https://api.cloud.seqera.io/registry'    | 'tw'
        null    | 'https://b.com/api'                       | null
    }

    def 'should read the registry and tower scopes from the config'() {
        given:
        SysEnv.push([:])

        expect:
        RegistryConfig.of([registry: [url: 'https://tower.acme.com/api/registry'], tower: [endpoint: 'https://tower.acme.com/api', accessToken: 'cfg']]).getApiKey('https://tower.acme.com/api/registry') == 'cfg'
        RegistryConfig.of(null).url == RegistryConfig.DEFAULT_REGISTRY_URL

        cleanup:
        SysEnv.pop()
    }

    def 'should preserve order of URLs in list'() {
        when:
        def config = new RegistryConfig([url: ['https://first.com', 'https://second.com', 'https://third.com']])

        then:
        config.allUrls == ['https://first.com', 'https://second.com', 'https://third.com']
        config.url == 'https://first.com'
    }

    def 'should handle empty list gracefully'() {
        when:
        def config = new RegistryConfig([url: []])

        then:
        config.allUrls == [RegistryConfig.DEFAULT_REGISTRY_URL]
        config.url == RegistryConfig.DEFAULT_REGISTRY_URL
    }
}