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

import nextflow.Global
import nextflow.Session
import nextflow.exception.AbortOperationException
import spock.lang.Specification

class AzBatchExecutorTest extends Specification {

    static final String ONELAKE = 'https://onelake.blob.fabric.microsoft.com'

    def cleanup() {
        Global.session = null
    }

    def 'should reject OneLake without fusion and a node identity'() {
        given:
        def session = Mock(Session) { getConfig() >> CONFIG }
        Global.session = session
        def executor = new AzBatchExecutor(session: session)

        when:
        executor.initBatchService()
        then:
        def e = thrown(AbortOperationException)
        e.message.contains('requires Fusion with a node managed identity')

        where:
        CONFIG << [
            // no fusion
            [azure: [storage: [accountName: 'onelake', endpoint: ONELAKE, nodeIdentity: 'node-mi'], activeDirectory: [servicePrincipalId: 'id', servicePrincipalSecret: 'secret', tenantId: 'tenant']]],
            // fusion without a node identity
            [fusion: [enabled: true], azure: [storage: [accountName: 'onelake', endpoint: ONELAKE], activeDirectory: [servicePrincipalId: 'id', servicePrincipalSecret: 'secret', tenantId: 'tenant']]],
        ]
    }

    def 'should allow OneLake with fusion and a node identity without a SAS token'() {
        given:
        def config = [fusion: [enabled: true], azure: [storage: [accountName: 'onelake', endpoint: ONELAKE, nodeIdentity: 'node-mi'], activeDirectory: [servicePrincipalId: 'id', servicePrincipalSecret: 'secret', tenantId: 'tenant']]]
        def session = Mock(Session) { getConfig() >> config }
        Global.session = session
        def executor = new AzBatchExecutor(session: session)

        when:
        executor.initBatchService()
        then:
        noExceptionThrown()
        executor.azConfig.storage().sasToken == null
    }

}
