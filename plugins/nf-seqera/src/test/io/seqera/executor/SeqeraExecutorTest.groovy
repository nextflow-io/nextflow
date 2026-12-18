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

package io.seqera.executor

import io.seqera.config.ExecutorOpts
import io.seqera.config.SeqeraConfig
import io.seqera.sched.api.schema.v1b1.BackendTypeV1b1
import io.seqera.sched.api.schema.v1b1.CreateRunRequestV1b1
import io.seqera.sched.api.schema.v1b1.CreateRunResponseV1b1
import io.seqera.sched.api.schema.v1b1.FusionModeV1b1
import io.seqera.sched.api.schema.v1b1.GetRunResponseV1b1
import io.seqera.sched.api.schema.v1b1.PredictionModelV1b1
import io.seqera.sched.api.schema.v1b1.RunV1b1
import io.seqera.sched.api.schema.v1b1.SchedulingV1b1
import io.seqera.sched.api.schema.v1b1.TaskSubmissionV1b1
import io.seqera.sched.client.SchedClient
import io.seqera.sched.client.SchedClientConfig
import nextflow.Session
import nextflow.SysEnv
import nextflow.platform.PlatformHelper
import nextflow.script.WorkflowMetadata
import nextflow.util.Duration
import spock.lang.Specification

/**
 * Tests for SeqeraExecutor client configuration
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class SeqeraExecutorTest extends Specification {

    def cleanup() {
        SysEnv.pop()
    }

    def 'should create client config with config settings'() {
        given:
        SysEnv.push([:])

        when:
        def config = buildClientConfig(
            [endpoint: 'https://sched.example.com', backend: [region: 'us-west-2']],
            [endpoint: 'https://api.platform.example.com', accessToken: 'config-access-token', refreshToken: 'config-refresh-token']
        )

        then:
        config.endpoint == 'https://sched.example.com'
        config.platformUrl == 'https://api.platform.example.com'
        config.accessToken == 'config-access-token'
        config.refreshToken == 'config-refresh-token'
    }

    def 'should bound each attempt with the configured request timeout'() {
        given:
        SysEnv.push([:])

        when:
        def config = buildClientConfig(
            [endpoint: 'https://sched.example.com', httpClient: [requestTimeout: '5 sec']],
            [endpoint: 'https://api.platform.example.com', accessToken: 'tok']
        )

        then:
        config.requestTimeout == java.time.Duration.ofSeconds(5)
    }

    def 'should leave responses unbounded when the request timeout is zero'() {
        given:
        SysEnv.push([:])

        when:
        def config = buildClientConfig(
            [endpoint: 'https://sched.example.com', httpClient: [requestTimeout: '0 sec']],
            [endpoint: 'https://api.platform.example.com', accessToken: 'tok']
        )

        then:
        config.requestTimeout == null
    }

    def 'should bound the connect phase with the configured connect timeout'() {
        given:
        SysEnv.push([:])

        when:
        def config = buildClientConfig(
            [endpoint: 'https://sched.example.com', httpClient: [connectTimeout: '3 sec']],
            [endpoint: 'https://api.platform.example.com', accessToken: 'tok']
        )

        then:
        config.connectTimeout == java.time.Duration.ofSeconds(3)
    }

    def 'should carry the default timeouts when the http client scope is absent'() {
        given:
        SysEnv.push([:])

        when:
        def config = buildClientConfig(
            [endpoint: 'https://sched.example.com'],
            [endpoint: 'https://api.platform.example.com', accessToken: 'tok']
        )

        then:
        config.connectTimeout == java.time.Duration.ofSeconds(10)
        config.requestTimeout == java.time.Duration.ofSeconds(45)
    }

    def 'should create client config with env variable settings'() {
        given:
        SysEnv.push([
            TOWER_API_ENDPOINT: 'https://api.env.example.com',
            TOWER_ACCESS_TOKEN: 'env-access-token',
            TOWER_REFRESH_TOKEN: 'env-refresh-token'
        ])

        when:
        def config = buildClientConfig(
            [endpoint: 'https://sched.example.com', backend: [region: 'us-west-2']],
            [:]
        )

        then:
        config.endpoint == 'https://sched.example.com'
        config.platformUrl == 'https://api.env.example.com'
        config.accessToken == 'env-access-token'
        config.refreshToken == 'env-refresh-token'
    }

    def 'should use default platform url when not configured'() {
        given:
        SysEnv.push([:])

        when:
        def config = buildClientConfig(
            [endpoint: 'https://sched.example.com', backend: [region: 'us-west-2']],
            [accessToken: 'my-token']
        )

        then:
        config.endpoint == 'https://sched.example.com'
        config.platformUrl == 'https://api.cloud.seqera.io'
        config.accessToken == 'my-token'
        config.refreshToken == null
    }

    def 'should prefer config over env variables'() {
        given:
        SysEnv.push([
            TOWER_API_ENDPOINT: 'https://api.env.example.com',
            TOWER_ACCESS_TOKEN: 'env-access-token',
            TOWER_REFRESH_TOKEN: 'env-refresh-token'
        ])

        when:
        def config = buildClientConfig(
            [endpoint: 'https://sched.example.com', backend: [region: 'us-west-2']],
            [endpoint: 'https://api.config.example.com', accessToken: 'config-access-token', refreshToken: 'config-refresh-token']
        )

        then:
        config.endpoint == 'https://sched.example.com'
        config.platformUrl == 'https://api.config.example.com'
        config.accessToken == 'config-access-token'
        config.refreshToken == 'config-refresh-token'
    }

    def 'should set fusion default version when not configured' () {
        given:
        SysEnv.push([:])
        def fusionConfig = [enabled: true]
        def config = [fusion: fusionConfig]
        def session = Mock(Session) { getConfig() >> config }
        def executor = new SeqeraExecutor(session: session)

        when:
        executor.applyFusionDefaults()

        then:
        fusionConfig.targetVersion == '2.6'
    }

    def 'should not override fusion version when containerConfigUrl is set' () {
        given:
        SysEnv.push([:])
        def fusionConfig = [enabled: true, containerConfigUrl: 'https://custom.url/v3.0-amd64.json']
        def config = [fusion: fusionConfig]
        def session = Mock(Session) { getConfig() >> config }
        def executor = new SeqeraExecutor(session: session)

        when:
        executor.applyFusionDefaults()

        then:
        fusionConfig.targetVersion == null
    }

    def 'should be secret-native so Nextflow suppresses the local-store secrets snippet'() {
        given:
        SysEnv.push([:])

        expect:
        new SeqeraExecutor().isSecretNative()
    }

    def 'should build the run baseline from the auto labels and the config-level process.resourceLabels'() {
        given:
        SysEnv.push([:])
        def executor = new SeqeraExecutor()
        executor.session = Mock(Session) {
            getAutoResourceLabels() >> ['nextflow.io/runName': 'crazy_darwin']
            getConfig() >> [process: [resourceLabels: [team: 'a', priority: 7]]]
        }

        when:
        executor.computeRunResourceLabels()

        then: 'the baseline is the complete label set, so the per-task delta can collapse to empty'
        executor.runResourceLabels == ['nextflow.io/runName': 'crazy_darwin', team: 'a', priority: '7']
    }

    def 'should let the config-level process.resourceLabels win over an auto label'() {
        given:
        SysEnv.push([:])
        def executor = new SeqeraExecutor()
        executor.session = Mock(Session) {
            getAutoResourceLabels() >> ['nextflow.io/runName': 'crazy_darwin']
            getConfig() >> [process: [resourceLabels: ['nextflow.io/runName': 'custom']]]
        }

        when:
        executor.computeRunResourceLabels()

        then:
        executor.runResourceLabels == ['nextflow.io/runName': 'custom']
    }

    def 'should yield an empty run baseline when neither auto nor config-level labels are given'() {
        given:
        SysEnv.push([:])
        def executor = new SeqeraExecutor()
        executor.session = Mock(Session) {
            getAutoResourceLabels() >> [:]
            getConfig() >> [:]
        }

        when:
        executor.computeRunResourceLabels()

        then:
        executor.runResourceLabels == [:]
    }

    def 'should skip a dynamic process.resourceLabels while keeping the auto labels in the baseline'() {
        given:
        SysEnv.push([:])
        def executor = new SeqeraExecutor()
        def dynamic = { [team: 'a', priority: 7] }
        executor.session = Mock(Session) {
            getAutoResourceLabels() >> ['nextflow.io/runName': 'crazy_darwin']
            getConfig() >> [process: [resourceLabels: dynamic]]
        }

        when:
        executor.computeRunResourceLabels()

        then:
        noExceptionThrown()
        executor.runResourceLabels == ['nextflow.io/runName': 'crazy_darwin']
    }

    def 'createRun populates CreateRunRequest.labels with config-level resourceLabels merged with auto-labels'() {
        given:
        SysEnv.push([:])
        CreateRunRequestV1b1 captured = null
        def mockClient = Mock(SchedClient) {
            createRun(_) >> { args ->
                captured = args[0] as CreateRunRequestV1b1
                new CreateRunResponseV1b1().id('run-1')
            }
        }
        def autoLabels = [
            'nextflow.io/projectName': 'my-project',
            'nextflow.io/runName': 'test-run',
            'seqera.io/platform/workspaceId': '1234',
            'seqera.io/platform/computeEnvId': 'ce-abc'
        ]
        def sessionConfig = [
            process: [resourceLabels: [team: 'platform', priority: 3]],
            seqera: [executor: [endpoint: 'https://sched.example.com', backend: [type: 'aws', region: 'us-east-1']]],
            tower: [:]
        ]
        def session = Mock(Session) {
            getAutoResourceLabels() >> autoLabels
            getConfig() >> sessionConfig
            getWorkflowMetadata() >> Mock(WorkflowMetadata) { getPlatform() >> null }
            getWorkDir() >> java.nio.file.Paths.get('/work')
            getRunName() >> 'test-run'
        }
        def seqeraOpts = new ExecutorOpts(endpoint: 'https://sched.example.com', batchFlushInterval: '100ms', backend: [type: 'aws', region: 'us-east-1'])
        def executor = new SeqeraExecutor()
        executor.session = session
        executor.@seqeraConfig = seqeraOpts
        executor.@client = mockClient

        when:
        executor.createRun()

        then:
        captured != null
        captured.getLabels()['team'] == 'platform'
        captured.getLabels()['priority'] == '3'
        captured.getLabels()['nextflow.io/projectName'] == 'my-project'
        captured.getLabels()['nextflow.io/runName'] == 'test-run'
        captured.getLabels()['seqera.io/platform/workspaceId'] == '1234'
        captured.getLabels()['seqera.io/platform/computeEnvId'] == 'ce-abc'

        cleanup:
        executor.batchSubmitter?.shutdown()
    }

    def 'createRun honours the deprecated seqera.executor.autoLabels over tower.autoLabels'() {
        given:
        SysEnv.push([:])
        CreateRunRequestV1b1 captured = null
        def mockClient = Mock(SchedClient) {
            createRun(_) >> { args ->
                captured = args[0] as CreateRunRequestV1b1
                new CreateRunResponseV1b1().id('run-1')
            }
        }
        // a real session, so that the label set the executor sends is the one resolved by
        // `Session#getAutoResourceLabels` out of the two config options
        def session = new Session([
            seqera: [executor: [endpoint: 'https://sched.example.com', autoLabels: 'projectName']],
            tower: [autoLabels: 'runName']
        ])
        session.@workflowMetadata = Mock(WorkflowMetadata) {
            getProjectName() >> 'my-project'
            getRunName() >> 'test-run'
        }
        def executor = new SeqeraExecutor()
        executor.session = session
        executor.@seqeraConfig = new ExecutorOpts(endpoint: 'https://sched.example.com', batchFlushInterval: '100ms', autoLabels: 'projectName')
        executor.@client = mockClient

        when:
        executor.createRun()

        then:
        captured != null
        captured.getLabels() == ['nextflow.io/projectName': 'my-project']

        cleanup:
        executor.batchSubmitter?.shutdown()
    }

    def 'createRun passes the backend, region and fusion mode to CreateRunRequest'() {
        given:
        SysEnv.push([:])
        CreateRunRequestV1b1 captured = null
        def mockClient = Mock(SchedClient) {
            createRun(_) >> { args ->
                captured = args[0] as CreateRunRequestV1b1
                new CreateRunResponseV1b1().id('run-1')
            }
        }
        def workflowMeta = Mock(WorkflowMetadata) {
            getPlatform() >> null
        }
        def session = Mock(Session) {
            getConfig() >> [tower: [:]]
            getWorkflowMetadata() >> workflowMeta
            getWorkDir() >> java.nio.file.Paths.get('/work')
            getRunName() >> 'test-run'
        }
        def seqeraOpts = new ExecutorOpts(
            endpoint: 'https://sched.example.com', batchFlushInterval: '100ms',
            backend: [
                type: 'aws',
                region: 'eu-west-1',
                additionalRegions: ['eu-central-1', [region: 'eu-west-2', network: [vpcId: 'vpc-1', subnetIds: ['subnet-1'], securityGroups: ['sg-1']]]]
            ],
            fusion: [mode: 'native']
        )
        def executor = new SeqeraExecutor()
        executor.session = session
        executor.@seqeraConfig = seqeraOpts
        executor.@client = mockClient

        when:
        executor.createRun()

        then:
        captured != null
        captured.getBackend().getType() == BackendTypeV1b1.AWS_VM
        captured.getBackend().getRegion() == 'eu-west-1'
        captured.getBackend().getAdditionalRegions()*.getRegion() == ['eu-central-1', 'eu-west-2']
        captured.getBackend().getAdditionalRegions()[0].getNetwork() == null
        captured.getBackend().getAdditionalRegions()[1].getNetwork().getVpcId() == 'vpc-1'
        captured.getBackend().getAdditionalRegions()[1].getNetwork().getSubnetIds() == ['subnet-1']
        captured.getBackend().getAdditionalRegions()[1].getNetwork().getSecurityGroups() == ['sg-1']
        captured.getFusion().getMode() == FusionModeV1b1.NATIVE

        cleanup:
        executor.batchSubmitter?.shutdown()
    }

    def 'createRun sends an empty additionalRegions only for a literal empty list'() {
        given:
        SysEnv.push([:])
        CreateRunRequestV1b1 captured = null
        def mockClient = Mock(SchedClient) {
            createRun(_) >> { args ->
                captured = args[0] as CreateRunRequestV1b1
                new CreateRunResponseV1b1().id('run-1')
            }
        }
        def workflowMeta = Mock(WorkflowMetadata) {
            getPlatform() >> null
        }
        def session = Mock(Session) {
            getConfig() >> [tower: [:]]
            getWorkflowMetadata() >> workflowMeta
            getWorkDir() >> java.nio.file.Paths.get('/work')
            getRunName() >> 'test-run'
        }
        def executor = new SeqeraExecutor()
        executor.session = session
        executor.@seqeraConfig = new ExecutorOpts(OPTS + [endpoint: 'https://sched.example.com', batchFlushInterval: '100ms'])
        executor.@client = mockClient

        when:
        executor.createRun()

        then:
        captured.getBackend().getAdditionalRegions() == EXPECTED

        cleanup:
        executor.batchSubmitter?.shutdown()

        where:
        OPTS                        | EXPECTED
        [:]                         | null
        [backend: [additionalRegions: []]]     | []
        [backend: [additionalRegions: '']]     | null
        [backend: [additionalRegions: [null]]] | null
    }

    def 'createRun passes maxCpusPerUser to CreateRunRequest.scheduling'() {
        given:
        SysEnv.push([:])
        CreateRunRequestV1b1 captured = null
        def mockClient = Mock(SchedClient) {
            createRun(_) >> { args ->
                captured = args[0] as CreateRunRequestV1b1
                new CreateRunResponseV1b1().id('run-1')
            }
        }
        def workflowMeta = Mock(WorkflowMetadata) {
            getPlatform() >> null
        }
        def session = Mock(Session) {
            getConfig() >> [tower: [:]]
            getWorkflowMetadata() >> workflowMeta
            getWorkDir() >> java.nio.file.Paths.get('/work')
            getRunName() >> 'test-run'
        }
        def seqeraOpts = new ExecutorOpts(
            endpoint: 'https://sched.example.com', batchFlushInterval: '100ms',
            scheduling: [maxCpusPerUser: 16]
        )
        def executor = new SeqeraExecutor()
        executor.session = session
        executor.@seqeraConfig = seqeraOpts
        executor.@client = mockClient

        when:
        executor.createRun()

        then:
        captured != null
        captured.getScheduling() != null
        captured.getScheduling().getMaxCpusPerUser() == 16

        cleanup:
        executor.batchSubmitter?.shutdown()
    }

    def 'createRun omits the scheduling and access blocks when not set'() {
        given:
        SysEnv.push([:])
        CreateRunRequestV1b1 captured = null
        def mockClient = Mock(SchedClient) {
            createRun(_) >> { args ->
                captured = args[0] as CreateRunRequestV1b1
                new CreateRunResponseV1b1().id('run-1')
            }
        }
        def workflowMeta = Mock(WorkflowMetadata) {
            getPlatform() >> null
        }
        def session = Mock(Session) {
            getConfig() >> [tower: [:]]
            getWorkflowMetadata() >> workflowMeta
            getWorkDir() >> java.nio.file.Paths.get('/work')
            getRunName() >> 'test-run'
        }
        def seqeraOpts = new ExecutorOpts(
            endpoint: 'https://sched.example.com', batchFlushInterval: '100ms'
        )
        def executor = new SeqeraExecutor()
        executor.session = session
        executor.@seqeraConfig = seqeraOpts
        executor.@client = mockClient

        when:
        executor.createRun()

        then:
        captured != null
        captured.getScheduling() == null
        // the fusion snapshot is always sent, so the compute environment default does not apply
        captured.getFusion().getMode() == null
        captured.getFusion().getSnapshot() == false
        captured.getAccess() == null

        cleanup:
        executor.batchSubmitter?.shutdown()
    }

    def 'createRun sends the fusion snapshot setting explicitly'() {
        given:
        SysEnv.push([:])
        CreateRunRequestV1b1 captured = null
        def mockClient = Mock(SchedClient) {
            createRun(_) >> { args ->
                captured = args[0] as CreateRunRequestV1b1
                new CreateRunResponseV1b1().id('run-1')
            }
        }
        def workflowMeta = Mock(WorkflowMetadata) {
            getPlatform() >> null
        }
        def session = Mock(Session) {
            getConfig() >> [tower: [:], fusion: FUSION]
            getWorkflowMetadata() >> workflowMeta
            getWorkDir() >> java.nio.file.Paths.get('/work')
            getRunName() >> 'test-run'
        }
        def seqeraOpts = new ExecutorOpts(
            endpoint: 'https://sched.example.com', batchFlushInterval: '100ms', fusion: [mode: 'native']
        )
        def executor = new SeqeraExecutor()
        executor.session = session
        executor.@seqeraConfig = seqeraOpts
        executor.@client = mockClient

        when:
        executor.createRun()

        then:
        captured.getFusion().getMode() == FusionModeV1b1.NATIVE
        captured.getFusion().getSnapshot() == EXPECTED

        cleanup:
        executor.batchSubmitter?.shutdown()

        where:
        FUSION                              | EXPECTED
        [enabled: true, snapshots: true]    | true
        [enabled: true, snapshots: false]   | false
        [enabled: true]                     | false
        [enabled: false, snapshots: true]   | false
    }

    def 'createRun keeps the prediction model the scheduler resolved for the run'() {
        given:
        SysEnv.push([:])
        def mockClient = Mock(SchedClient) {
            createRun(_) >> new CreateRunResponseV1b1().id('run-1')
            getRun('run-1') >> RESPONSE
        }
        def workflowMeta = Mock(WorkflowMetadata) {
            getPlatform() >> null
        }
        def session = Mock(Session) {
            getConfig() >> [tower: [:]]
            getWorkflowMetadata() >> workflowMeta
            getWorkDir() >> java.nio.file.Paths.get('/work')
            getRunName() >> 'test-run'
        }
        def seqeraOpts = new ExecutorOpts(
            endpoint: 'https://sched.example.com', batchFlushInterval: '100ms', scheduling: SCHEDULING
        )
        def executor = new SeqeraExecutor()
        executor.session = session
        executor.@seqeraConfig = seqeraOpts
        executor.@client = mockClient

        when:
        executor.createRun()

        then:
        executor.getRunPredictionModel() == EXPECTED

        cleanup:
        executor.batchSubmitter?.shutdown()

        where:
        SCHEDULING                  | RESPONSE                                                                                                      | EXPECTED
        // the compute environment default resolved by the scheduler
        [:]                         | new GetRunResponseV1b1().run(new RunV1b1().scheduling(new SchedulingV1b1().predictionModel(PredictionModelV1b1.QR_V3))) | 'qr/v3'
        [predictionModel: 'none']   | new GetRunResponseV1b1().run(new RunV1b1().scheduling(new SchedulingV1b1().predictionModel(PredictionModelV1b1.NONE)))  | 'none'
        [:]                         | new GetRunResponseV1b1().run(new RunV1b1())                                                                   | null
        // the run cannot be fetched, fall back to the configured model
        [predictionModel: 'qr/v3']  | null                                                                                                          | 'qr/v3'
    }

    def 'createRun falls back to the configured prediction model when the run fetch fails'() {
        given:
        SysEnv.push([:])
        def mockClient = Mock(SchedClient) {
            createRun(_) >> new CreateRunResponseV1b1().id('run-1')
            getRun('run-1') >> { throw new RuntimeException('boom') }
        }
        def workflowMeta = Mock(WorkflowMetadata) {
            getPlatform() >> null
        }
        def session = Mock(Session) {
            getConfig() >> [tower: [:]]
            getWorkflowMetadata() >> workflowMeta
            getWorkDir() >> java.nio.file.Paths.get('/work')
            getRunName() >> 'test-run'
        }
        def seqeraOpts = new ExecutorOpts(
            endpoint: 'https://sched.example.com', batchFlushInterval: '100ms', scheduling: [predictionModel: 'qr/v3']
        )
        def executor = new SeqeraExecutor()
        executor.session = session
        executor.@seqeraConfig = seqeraOpts
        executor.@client = mockClient

        when:
        executor.createRun()

        then:
        executor.getRunPredictionModel() == 'qr/v3'

        cleanup:
        executor.batchSubmitter?.shutdown()
    }

    def 'createRun enables the shell access only when access.shell is set'() {
        given:
        SysEnv.push([:])
        CreateRunRequestV1b1 captured = null
        def mockClient = Mock(SchedClient) {
            createRun(_) >> { args ->
                captured = args[0] as CreateRunRequestV1b1
                new CreateRunResponseV1b1().id('run-1')
            }
        }
        def workflowMeta = Mock(WorkflowMetadata) {
            getPlatform() >> null
        }
        def session = Mock(Session) {
            getConfig() >> [tower: [:]]
            getWorkflowMetadata() >> workflowMeta
            getWorkDir() >> java.nio.file.Paths.get('/work')
            getRunName() >> 'test-run'
        }
        def executor = new SeqeraExecutor()
        executor.session = session
        executor.@seqeraConfig = new ExecutorOpts(endpoint: 'https://sched.example.com', batchFlushInterval: '100ms', access: [shell: true])
        executor.@client = mockClient

        when:
        executor.createRun()

        then:
        captured.getAccess().getShell() == true

        cleanup:
        executor.batchSubmitter?.shutdown()
    }

    def 'createRun passes backend.config to CreateRunRequest'() {
        given:
        SysEnv.push([:])
        CreateRunRequestV1b1 captured = null
        def mockClient = Mock(SchedClient) {
            createRun(_) >> { args ->
                captured = args[0] as CreateRunRequestV1b1
                new CreateRunResponseV1b1().id('run-1')
            }
        }
        def workflowMeta = Mock(WorkflowMetadata) {
            getPlatform() >> null
        }
        def session = Mock(Session) {
            getConfig() >> [tower: [:]]
            getWorkflowMetadata() >> workflowMeta
            getWorkDir() >> java.nio.file.Paths.get('/work')
            getRunName() >> 'test-run'
        }
        def seqeraOpts = new ExecutorOpts(
            endpoint: 'https://sched.example.com', batchFlushInterval: '100ms',
            backend: [config: [subnetId: 'subnet-1', securityGroup: 'sg-2']]
        )
        def executor = new SeqeraExecutor()
        executor.session = session
        executor.@seqeraConfig = seqeraOpts
        executor.@client = mockClient

        when:
        executor.createRun()

        then:
        captured != null
        captured.getBackend().getConfig() == [subnetId: 'subnet-1', securityGroup: 'sg-2']

        cleanup:
        executor.batchSubmitter?.shutdown()
    }

    def 'createRun sends the same request for the deprecated config names'() {
        given:
        SysEnv.push([:])
        def requests = []
        def mockClient = Mock(SchedClient) {
            createRun(_) >> { args ->
                requests << (args[0] as CreateRunRequestV1b1)
                new CreateRunResponseV1b1().id('run-1')
            }
        }
        def session = Mock(Session) {
            getConfig() >> [tower: [:]]
            getWorkflowMetadata() >> Mock(WorkflowMetadata) { getPlatform() >> null }
            getWorkDir() >> java.nio.file.Paths.get('/work')
            getRunName() >> 'test-run'
        }
        def current = [
            backend: [type: 'aws', region: 'eu-west-1', computeEnvId: 'ce-1', additionalRegions: ['eu-west-2'], config: [subnetId: 'subnet-1']],
            machine: [types: ['m6i'], disk: [size: '100 GB', allocation: 'ssd', mountPath: '/data']],
            scheduling: [provisioning: 'spotFirst', maxSpotAttempts: 3, onDemandCostRatio: 2.5, predictionModel: 'qr/v3', maxCpusPerUser: 16],
            fusion: [mode: 'native'],
            access: [shell: true]
        ]
        def legacy = [
            provider: 'aws', region: 'eu-west-1', computeEnvId: 'ce-1', additionalRegions: ['eu-west-2'], providerConfig: [subnetId: 'subnet-1'],
            machineRequirement: [machineTypes: ['m6i'], diskSize: '100 GB', diskAllocation: 'ssd', diskMountPath: '/data',
                                 provisioning: 'spotFirst', maxSpotAttempts: 3, onDemandCostRatio: 2.5],
            predictionModel: 'qr/v3',
            schedulingRequirement: [maxCpusPerUser: 16],
            fusionMode: 'native',
            shellEnabled: true
        ]

        when:
        for( def opts : [current, legacy] ) {
            def executor = new SeqeraExecutor()
            executor.session = session
            executor.@seqeraConfig = new ExecutorOpts(opts + [endpoint: 'https://sched.example.com', batchFlushInterval: '100ms'])
            executor.@client = mockClient
            executor.createRun()
            executor.batchSubmitter?.shutdown()
        }

        then:
        requests.size() == 2
        requests[0].getBackend().getType() == BackendTypeV1b1.AWS_VM
        requests[0].getScheduling().getMaxCpusPerUser() == 16
        requests[1] == requests[0]
    }

    def 'createRun publishes the run id to the platform metadata'() {
        given:
        SysEnv.push([:])
        def mockClient = Mock(SchedClient) {
            createRun(_) >> new CreateRunResponseV1b1().id('run-xyz')
        }
        def platformMeta = Mock(nextflow.script.PlatformMetadata)
        def workflowMeta = Mock(WorkflowMetadata) {
            getPlatform() >> platformMeta
        }
        def session = Mock(Session) {
            getConfig() >> [tower: [:]]
            getWorkflowMetadata() >> workflowMeta
            getWorkDir() >> java.nio.file.Paths.get('/work')
            getRunName() >> 'test-run'
        }
        def seqeraOpts = new ExecutorOpts(endpoint: 'https://sched.example.com', batchFlushInterval: '100ms', backend: [type: 'aws', region: 'eu-west-1'])
        def executor = new SeqeraExecutor()
        executor.session = session
        executor.@seqeraConfig = seqeraOpts
        executor.@client = mockClient

        when:
        executor.createRun()

        then:
        executor.runId == 'run-xyz'
        and:
        1 * platformMeta.setSchedRunId('run-xyz')

        cleanup:
        executor.batchSubmitter?.shutdown()
    }


    def 'createRun joins the run given by the launcher instead of creating one'() {
        given:
        SysEnv.push([(SeqeraExecutor.RUN_ID_ENV): 'run-given'])
        def mockClient = Mock(SchedClient)
        def platformMeta = Mock(nextflow.script.PlatformMetadata) {
            getWorkflowId() >> 'wf-1'
        }
        def session = Mock(Session) {
            getConfig() >> [tower: [:], process: [resourceLabels: [team: 'a']]]
            getWorkflowMetadata() >> Mock(WorkflowMetadata) { getPlatform() >> platformMeta }
            getAutoResourceLabels() >> ['nextflow.io/projectName': 'my-project']
        }
        def executor = new SeqeraExecutor()
        executor.session = session
        executor.@seqeraConfig = new ExecutorOpts(endpoint: 'https://sched.example.com', batchFlushInterval: '100ms')
        executor.@client = mockClient

        when:
        executor.createRun()

        then:
        0 * mockClient.createRun(_)
        1 * platformMeta.setSchedRunId('run-given')
        and:
        executor.runId == 'run-given'
        executor.workflowId == 'wf-1'
        executor.batchSubmitter != null
        // the given run carries none of these labels, so every task must send its full set
        executor.runResourceLabels.isEmpty()

        cleanup:
        executor.batchSubmitter?.shutdown()
    }

    def 'createRun keeps the prediction model the scheduler resolved for the given run'() {
        given:
        SysEnv.push([(SeqeraExecutor.RUN_ID_ENV): 'run-given'])
        def mockClient = Mock(SchedClient) {
            getRun('run-given') >> new GetRunResponseV1b1().run(new RunV1b1().scheduling(new SchedulingV1b1().predictionModel(PredictionModelV1b1.QR_V3)))
        }
        def session = Mock(Session) {
            getConfig() >> [tower: [:]]
            getWorkflowMetadata() >> Mock(WorkflowMetadata) { getPlatform() >> null }
        }
        def executor = new SeqeraExecutor()
        executor.session = session
        executor.@seqeraConfig = new ExecutorOpts(endpoint: 'https://sched.example.com', batchFlushInterval: '100ms')
        executor.@client = mockClient

        when:
        executor.createRun()

        then: 'the launcher set the model on the run, from the compute environment'
        0 * mockClient.createRun(_)
        executor.getRunPredictionModel() == 'qr/v3'

        cleanup:
        executor.batchSubmitter?.shutdown()
    }

    def 'terminateRun ends a run it created but not one the launcher gave it'() {
        given:
        SysEnv.push(env)
        def mockClient = Mock(SchedClient) {
            createRun(_) >> new CreateRunResponseV1b1().id('run-created')
        }
        def session = Mock(Session) {
            getConfig() >> [tower: [:]]
            getWorkflowMetadata() >> Mock(WorkflowMetadata) { getPlatform() >> null }
            getWorkDir() >> java.nio.file.Paths.get('/work')
            getRunName() >> 'test-run'
        }
        def executor = new SeqeraExecutor()
        executor.session = session
        executor.@seqeraConfig = new ExecutorOpts(endpoint: 'https://sched.example.com', batchFlushInterval: '100ms', backend: [type: 'aws', region: 'eu-west-1'])
        executor.@client = mockClient
        executor.createRun()

        when:
        executor.terminateRun()

        then:
        calls * mockClient.terminateRun(_, _)
        executor.runId == runId

        cleanup:
        executor.batchSubmitter?.shutdown()

        where:
        env                                             | runId         | calls
        [:]                                             | 'run-created' | 1
        [(SeqeraExecutor.RUN_ID_ENV): 'run-given']      | 'run-given'   | 0
    }

    def 'should not terminate the run on kill when the session is not aborted'() {
        given:
        SysEnv.push([:])
        def client = Mock(SchedClient)
        def executor = new SeqeraExecutor()
        executor.session = Mock(Session) { isAborted() >> false }
        executor.@client = client
        executor.@runId = 'run-1'

        when:
        def result = executor.terminateRunOnAbort()

        then:
        !result
        and:
        0 * client.terminateRun(_, _)
    }

    def 'should terminate the run once on abort'() {
        given:
        SysEnv.push([:])
        def client = Mock(SchedClient)
        def executor = new SeqeraExecutor()
        executor.session = Mock(Session) { isAborted() >> true }
        executor.@client = client
        executor.@runId = 'run-1'

        when:
        def first = executor.terminateRunOnAbort()
        def second = executor.terminateRunOnAbort()
        and:
        executor.terminateRun()

        then:
        first
        second
        and:
        1 * client.terminateRun('run-1', _)
    }

    def 'should fall back to the task cancel when the run termination fails on abort'() {
        given:
        SysEnv.push([:])
        def client = Mock(SchedClient)
        def executor = new SeqeraExecutor()
        executor.session = Mock(Session) { isAborted() >> true }
        executor.@client = client
        executor.@runId = 'run-1'

        when:
        def first = executor.terminateRunOnAbort()
        def second = executor.terminateRunOnAbort()

        then:
        !first
        !second
        and:
        1 * client.terminateRun('run-1', _) >> { throw new RuntimeException('boom') }
    }

    def 'should cancel the tasks one by one on abort in a joined run'() {
        given:
        SysEnv.push([:])
        def client = Mock(SchedClient)
        def executor = new SeqeraExecutor()
        executor.session = Mock(Session) { isAborted() >> true }
        executor.@client = client
        executor.@runId = 'run-given'
        executor.@givenRun = true
        executor.@batchSubmitter = new SeqeraBatchSubmitter(client, 'run-given', Duration.of('10s'))

        when:
        def result = executor.terminateRunOnAbort()

        then: 'the run is left to its launcher, so each task sends its own cancel'
        !result
        0 * client.terminateRun(_, _)
        executor.batchSubmitter.discardPending
    }

    def 'should not send the queued tasks on abort in a joined run'() {
        given:
        SysEnv.push([:])
        def client = Mock(SchedClient)
        def handler = Mock(SeqeraTaskHandler)
        def executor = new SeqeraExecutor()
        executor.session = Mock(Session) { isAborted() >> true }
        executor.@client = client
        executor.@runId = 'run-given'
        executor.@givenRun = true
        def submitter = new SeqeraBatchSubmitter(client, 'run-given', Duration.of('10s'))
        executor.@batchSubmitter = submitter
        submitter.start()
        submitter.submit(handler, new TaskSubmissionV1b1().image('img1'))

        when:
        executor.shutdown()

        then: 'the queued task is failed, not started in the still active run'
        0 * client.createTasks(_, _)
        0 * client.terminateRun(_, _)
        1 * handler.onBatchSubmitFailure(_)
    }

    /**
     * Builds a SchedClientConfig through the same code {@link SeqeraExecutor#createClient()}
     * uses, so removing a setting from that chain fails these specs rather than passing.
     */
    private SchedClientConfig buildClientConfig(Map executorOpts, Map towerConfig) {
        def seqeraConfig = new SeqeraConfig([executor: executorOpts]).executor
        return SeqeraExecutor.clientConfig(seqeraConfig, towerConfig)
    }
}
