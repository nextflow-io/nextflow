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

package nextflow.cloud.azure.fusion

import nextflow.Global
import nextflow.Session
import nextflow.SysEnv
import nextflow.fusion.FusionConfig

import spock.lang.Specification

/**
 *
 * @author Alberto Miranda <alberto.miranda@seqera.io>
 */
class AzFusionEnvTest extends Specification {

    def setup() {
        SysEnv.push([:])  // <-- clear the system host env
    }

    def cleanup() {
        SysEnv.pop()      // <-- restore the system host env
    }

    def 'should return empty env'() {
        given:
        def provider = new AzFusionEnv()
        when:
        def env = provider.getEnvironment('aws', Mock(FusionConfig))
        then:
        env == Collections.emptyMap()
    }

    def 'should return env environment with SAS token config when accountKey is provided'() {
        given:
        def NAME = 'myaccount'
        def KEY = 'myaccountkey'
        Global.session = Mock(Session) {
            getConfig() >> [azure: [storage: [accountName: NAME, accountKey: KEY]]]
        }

        when:
        def config = Mock(FusionConfig)
        def fusionEnv = Spy(AzFusionEnv)
        1 * fusionEnv.getOrCreateSasToken() >> 'generatedSasToken'
        def env = fusionEnv.getEnvironment('az', config)

        then:
        env.AZURE_STORAGE_ACCOUNT == NAME
        env.AZURE_STORAGE_SAS_TOKEN
        env.size() == 2
    }

    def 'should return env environment with SAS token config when a Service Principal is provided'() {
        given:
        def NAME = 'myaccount'
        def CLIENT_ID = 'myclientid'
        def CLIENT_SECRET = 'myclientsecret'
        def TENANT_ID = 'mytenantid'
        Global.session = Mock(Session) {
            getConfig() >> [
                azure: [
                    activeDirectory: [
                        servicePrincipalId: CLIENT_ID,
                        servicePrincipalSecret: CLIENT_SECRET,
                        tenantId: TENANT_ID
                    ],
                    storage: [
                        accountName: NAME
                    ]
                ]
            ]
        }

        when:
        def config = Mock(FusionConfig)
        def fusionEnv = Spy(AzFusionEnv)
        1 * fusionEnv.getOrCreateSasToken() >> 'generatedSasToken'
        def env = fusionEnv.getEnvironment('az', config)

        then:
        env.AZURE_STORAGE_ACCOUNT == NAME
        env.AZURE_STORAGE_SAS_TOKEN == 'generatedSasToken'
        env.size() == 2
    }

    def 'should return env environment with SAS token config when a user-assigned Managed Identity is provided'() {
        given:
        def NAME = 'myaccount'
        def CLIENT_ID = 'myclientid'
        Global.session = Mock(Session) {
            getConfig() >> [
                azure: [
                    managedIdentity: [
                        clientId: CLIENT_ID,
                    ],
                    storage: [
                        accountName: NAME
                    ]
                ]
            ]
        }

        when:
        def config = Mock(FusionConfig)
        def fusionEnv = Spy(AzFusionEnv)
        1 * fusionEnv.getOrCreateSasToken() >> 'generatedSasToken'
        def env = fusionEnv.getEnvironment('az', config)

        then:
        env.AZURE_STORAGE_ACCOUNT == NAME
        env.AZURE_STORAGE_SAS_TOKEN == 'generatedSasToken'
        env.size() == 2
    }

    def 'should return env environment with SAS token config when a system-assigned Managed Identity is provided'() {
        given:
        def NAME = 'myaccount'
        Global.session = Mock(Session) {
            getConfig() >> [
                azure: [
                    managedIdentity: [
                        system: true
                    ],
                    storage: [
                        accountName: NAME
                    ]
                ]
            ]
        }

        when:
        def config = Mock(FusionConfig)
        def fusionEnv = Spy(AzFusionEnv)
        1 * fusionEnv.getOrCreateSasToken() >> 'generatedSasToken'
        def env = fusionEnv.getEnvironment('az', config)

        then:
        env.AZURE_STORAGE_ACCOUNT == NAME
        env.AZURE_STORAGE_SAS_TOKEN == 'generatedSasToken'
        env.size() == 2
    }

    def 'should return env environment with SAS token config when a sasToken is provided'() {
        given:
        Global.session = Mock(Session) {
            getConfig() >> [azure: [storage: [accountName: 'x1', sasToken: 'y1']]]
        }
        and:

        when:
        def config = Mock(FusionConfig)
        def env = new AzFusionEnv().getEnvironment('az', config)
        then:
        env == [AZURE_STORAGE_ACCOUNT: 'x1', AZURE_STORAGE_SAS_TOKEN: 'y1']

    }

    def 'should throw an exception when missing Azure Storage account name'() {
        given:
        Global.session = Mock(Session) {
            getConfig() >> [azure: [storage: [sasToken: 'y1']]]
        }
        when:
        def config = Mock(FusionConfig)
        def env = new AzFusionEnv().getEnvironment('az', Mock(FusionConfig))
        then:
        thrown(IllegalArgumentException)
    }

    def 'should throw an exception when both account key and SAS token are present'() {
        given:
        Global.session = Mock(Session) {
            getConfig() >> [azure: [storage: [accountName: 'x1', accountKey: 'y1', sasToken: 'z1']]]
        }

        when:
        def config = Mock(FusionConfig)
        def fusionEnv = new AzFusionEnv()
        def env = fusionEnv.getEnvironment('az', config)

        then:
        def ex = thrown(IllegalArgumentException)
        ex.message.contains('Azure Storage Access key and SAS token detected')
    }

    def 'should skip SAS token generation when pool-specific managed identity ID is provided'() {
        given:
        def NAME = 'myaccount'
        def POOL_MSI_ID = 'pool-managed-identity-id'
        Global.session = Mock(Session) {
            getConfig() >> [azure: [storage: [accountName: NAME], batch: [poolIdentityClientId: POOL_MSI_ID]]]
        }

        when:
        def config = Mock(FusionConfig)
        def fusionEnv = new AzFusionEnv()
        def env = fusionEnv.getEnvironment('az', config)

        then:
        env.AZURE_STORAGE_ACCOUNT == NAME
        env.FUSION_AZURE_MSI_CLIENT_ID == POOL_MSI_ID
        env.FUSION_AZ_MSI_CLIENT_ID == POOL_MSI_ID
        !env.AZURE_STORAGE_SAS_TOKEN  // SAS token should NOT be present
        env.size() == 3  // Only account name and managed identity (new and deprecated name)
    }

    def 'should use pool identity from batch config when available'() {
        given:
        def NAME = 'myaccount'
        def POOL_MSI_ID = 'pool-managed-identity-id'
        Global.session = Mock(Session) {
            getConfig() >> [azure: [
                storage: [accountName: NAME],
                batch: [poolIdentityClientId: POOL_MSI_ID]
            ]]
        }

        when:
        def config = Mock(FusionConfig)
        def fusionEnv = new AzFusionEnv()
        def env = fusionEnv.getEnvironment('az', config)

        then:
        env.AZURE_STORAGE_ACCOUNT == NAME
        env.FUSION_AZURE_MSI_CLIENT_ID == POOL_MSI_ID
        env.FUSION_AZ_MSI_CLIENT_ID == POOL_MSI_ID
        !env.AZURE_STORAGE_SAS_TOKEN  // SAS token should NOT be present
        env.size() == 3  // Only account name and managed identity (new and deprecated name)
    }

    def 'should not provide explicit managed identity when pool identity is set to true'() {
        given:
        def NAME = 'myaccount'
        Global.session = Mock(Session) {
            getConfig() >> [azure: [
                storage: [accountName: NAME],
                batch: [poolIdentityClientId: 'auto']
            ]]
        }

        when:
        def config = Mock(FusionConfig)
        def fusionEnv = new AzFusionEnv()
        def env = fusionEnv.getEnvironment('az', config)

        then:
        env.AZURE_STORAGE_ACCOUNT == NAME
        !env.FUSION_AZURE_MSI_CLIENT_ID
        !env.FUSION_AZ_MSI_CLIENT_ID
        !env.AZURE_STORAGE_SAS_TOKEN  // SAS token should NOT be present
        env.size() == 1  // Only account name
    }

    def 'should pass custom storage endpoint to fusion'() {
        given:
        def ENDPOINT = 'https://onelake.blob.fabric.microsoft.com'
        Global.session = Mock(Session) {
            getConfig() >> [azure: [
                storage: [accountName: 'onelake', endpoint: ENDPOINT],
                batch: [poolIdentityClientId: 'pool-managed-identity-id']
            ]]
        }

        when:
        def env = new AzFusionEnv().getEnvironment('az', Mock(FusionConfig))

        then:
        env.AZURE_STORAGE_ACCOUNT == 'onelake'
        env.AZURE_STORAGE_ENDPOINT == ENDPOINT
        env.FUSION_AZURE_MSI_CLIENT_ID == 'pool-managed-identity-id'
        env.FUSION_AZ_MSI_CLIENT_ID == 'pool-managed-identity-id'
        !env.AZURE_STORAGE_SAS_TOKEN
    }

    def 'should throw an exception when using OneLake without a managed identity'() {
        given:
        Global.session = Mock(Session) {
            getConfig() >> [azure: [
                storage: [accountName: 'onelake', endpoint: 'https://onelake.blob.fabric.microsoft.com'],
                activeDirectory: [servicePrincipalId: 'id', servicePrincipalSecret: 'secret', tenantId: 'tenant']
            ]]
        }

        when:
        new AzFusionEnv().getEnvironment('az', Mock(FusionConfig))

        then:
        thrown(IllegalArgumentException)
    }

    def 'should use the node identity instead of a SAS token'() {
        given:
        Global.session = Mock(Session) {
            getConfig() >> [azure: [storage: [accountName: 'myaccount', nodeIdentity: NODE], batch: [poolIdentityClientId: POOL]]]
        }

        when:
        def env = new AzFusionEnv().getEnvironment('az', Mock(FusionConfig))

        then:
        env == EXPECTED

        where:
        NODE    | POOL      | EXPECTED
        'auto'  | null      | [AZURE_STORAGE_ACCOUNT: 'myaccount']
        'cid'   | null      | [AZURE_STORAGE_ACCOUNT: 'myaccount', FUSION_AZURE_MSI_CLIENT_ID: 'cid', FUSION_AZ_MSI_CLIENT_ID: 'cid']
        'auto'  | 'pool-id' | [AZURE_STORAGE_ACCOUNT: 'myaccount']
    }

}
