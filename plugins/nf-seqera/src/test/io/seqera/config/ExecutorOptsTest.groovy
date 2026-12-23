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

package io.seqera.config

import nextflow.config.spec.SpecNode
import nextflow.platform.AutoLabels
import nextflow.util.Duration
import nextflow.util.MemoryUnit
import spock.lang.Specification

/**
 * Unit tests for SeqeraExecutorConfig
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class ExecutorOptsTest extends Specification {

    def 'should throw error when endpoint is missing' () {
        when:
        new ExecutorOpts([:])

        then:
        def e = thrown(IllegalArgumentException)
        e.message.contains('Missing Seqera endpoint')
    }

    def 'should create config with minimal settings' () {
        when:
        def config = new ExecutorOpts([endpoint: 'https://sched.example.com'])

        then:
        config.endpoint == 'https://sched.example.com'
        config.backend.region == null
        config.backend.additionalRegions == null
        config.backend.type == null
        config.keyPairName == null
        config.batchFlushInterval == Duration.of('5 sec')
        config.httpOpts().requestTimeout() == java.time.Duration.ofSeconds(45)
        config.httpOpts().connectTimeout() == java.time.Duration.ofSeconds(10)
        config.machine != null
        config.scheduling != null
        config.scheduling.provisioning == null
        !config.autoLabels
        !config.access.shell
        config.fusion.mode == null
    }

    def 'should validate the fusion mode' () {
        expect:
        new ExecutorOpts([endpoint: 'https://sched.example.com', fusion: [mode: 'native']]).fusion.mode == 'native'
        new ExecutorOpts([endpoint: 'https://sched.example.com', fusion: [mode: 'wave']]).fusion.mode == 'wave'

        when:
        new ExecutorOpts([endpoint: 'https://sched.example.com', fusion: [mode: 'host']])
        then:
        def e = thrown(IllegalArgumentException)
        e.message == "Invalid 'seqera.executor.fusion.mode' value: 'host' - valid values: wave, native"
    }

    def 'should enable on-demand shell access when set' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            access: [shell: true]
        ])

        then:
        config.access.shell
    }

    def 'should create config with custom region' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            backend: [region: 'us-west-2']
        ])

        then:
        config.endpoint == 'https://sched.example.com'
        config.backend.region == 'us-west-2'
    }

    def 'should parse additional regions' () {
        expect:
        new ExecutorOpts([endpoint: 'https://sched.example.com', backend: [additionalRegions: VALUE]]).backend.additionalRegions*.region == EXPECTED

        where:
        VALUE                                           | EXPECTED
        null                                            | null
        []                                              | []
        ''                                              | null
        ' , '                                           | null
        [null]                                          | null
        [null, ' ']                                     | null
        ['us-east-1', 'us-west-2']                      | ['us-east-1', 'us-west-2']
        'us-east-1'                                     | ['us-east-1']
        'us-east-1, us-west-2'                          | ['us-east-1', 'us-west-2']
        [' us-east-1 ', '']                             | ['us-east-1']
        ['us-east-1', [region: 'us-west-2']]            | ['us-east-1', 'us-west-2']
        [null, 'us-east-1']                             | ['us-east-1']
        [region: 'us-west-2']                           | ['us-west-2']
    }

    def 'should parse additional regions with network' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            backend: [additionalRegions: [
                'us-east-1',
                [region: 'us-west-2', network: [vpcId: 'vpc-1', subnetIds: ['subnet-1', 'subnet-2'], securityGroups: ['sg-1', 'sg-2']]],
                [region: 'eu-west-1', network: [subnetIds: ['subnet-3']]],
                [region: 'ap-south-1', network: [:]]
            ]]
        ])

        then:
        config.backend.additionalRegions == [
            new AdditionalRegionOpts('us-east-1'),
            new AdditionalRegionOpts('us-west-2', 'vpc-1', ['subnet-1', 'subnet-2'], ['sg-1', 'sg-2']),
            new AdditionalRegionOpts('eu-west-1', null, ['subnet-3'], null),
            new AdditionalRegionOpts('ap-south-1')
        ]
        !config.backend.additionalRegions[0].hasNetwork()
        config.backend.additionalRegions[1].hasNetwork()
        config.backend.additionalRegions[2].hasNetwork()
        !config.backend.additionalRegions[3].hasNetwork()
    }

    def 'should reject invalid additional regions' () {
        when:
        new ExecutorOpts([endpoint: 'https://sched.example.com', backend: [additionalRegions: VALUE]])

        then:
        def e = thrown(IllegalArgumentException)
        e.message.contains(MESSAGE)

        where:
        VALUE                                                       | MESSAGE
        [[network: [vpcId: 'vpc-1']]]                               | "Missing 'region'"
        [[region: ' ']]                                             | "Missing 'region'"
        [[region: 'us-east-1', subnets: ['subnet-1']]]              | "Unknown option 'subnets' in 'seqera.executor.backend.additionalRegions'"
        [[region: 'us-east-1', network: 'vpc-1']]                   | "Invalid 'network'"
        [[region: 'us-east-1', network: [vpc: 'vpc-1']]]            | "Unknown option 'vpc' in 'seqera.executor.backend.additionalRegions.network'"
        [[region: 'us-east-1', network: [subnetIds: 'subnet-1']]]   | "Invalid 'subnetIds' in 'seqera.executor.backend.additionalRegions.network' for region 'us-east-1' - expected a list"
        [[region: 'us-east-1', network: [securityGroups: 'sg-1']]]  | "Invalid 'securityGroups' in 'seqera.executor.backend.additionalRegions.network' for region 'us-east-1' - expected a list"
        ['us-east-1', [region: 'US-East-1 ']]                       | "Duplicate region 'US-East-1' in 'seqera.executor.backend.additionalRegions'"
        42                                                          | "Invalid 'seqera.executor.backend.additionalRegions' value: 42 - expected a list or a comma-separated string"
    }

    def 'should declare additional regions as a list or a string in the config spec' () {
        given:
        def root = SpecNode.Scope.of(SeqeraConfig, '')

        expect:
        root.getOption(['executor', 'backend', 'additionalRegions']).types() == [List, String]
    }

    def 'should create config with custom batch flush interval' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            batchFlushInterval: '5 sec'
        ])

        then:
        config.batchFlushInterval == Duration.of('5 sec')
    }

    def 'should create config with the machine, scheduling, fusion and access scopes' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            machine: [types: ['m6g', 'c6g'], disk: [size: '100 GB', allocation: 'ssd', mountPath: '/data']],
            scheduling: [provisioning: 'spotFirst', maxSpotAttempts: 3, onDemandCostRatio: 2.5, predictionModel: 'qr/v3', maxCpusPerUser: 16],
            fusion: [mode: 'native'],
            access: [shell: true]
        ])

        then:
        config.machine.types == ['m6g', 'c6g']
        config.machine.disk.size == MemoryUnit.of('100 GB')
        config.machine.disk.allocation == 'ssd'
        config.machine.disk.mountPath == '/data'
        config.scheduling.provisioning == 'spotFirst'
        config.scheduling.maxSpotAttempts == 3
        config.scheduling.onDemandCostRatio == 2.5d
        config.scheduling.predictionModel == 'qr/v3'
        config.scheduling.maxCpusPerUser == 16
        config.fusion.mode == 'native'
        config.access.shell
    }

    def 'should reject a non-positive maxCpusPerUser' () {
        when:
        new ExecutorOpts([endpoint: 'https://sched.example.com', scheduling: [maxCpusPerUser: VALUE]])

        then:
        def e = thrown(IllegalArgumentException)
        e.message.contains("'seqera.executor.scheduling.maxCpusPerUser'")
        e.message.contains('positive integer')

        where:
        VALUE << [0, -1, -16]
    }

    def 'should create config with retry policy' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            retryPolicy: [maxAttempts: 5, delay: '2s']
        ])

        then:
        config.retryOpts().maxAttempts == 5
        config.retryOpts().delay == Duration.of('2s')
    }

    def 'should bound a single attempt with the configured request timeout' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            httpClient: [requestTimeout: TIMEOUT]
        ])

        then:
        config.httpOpts().requestTimeout() == EXPECTED

        where:
        TIMEOUT                 | EXPECTED
        '5 sec'                 | java.time.Duration.ofSeconds(5)
        Duration.of('5 sec')    | java.time.Duration.ofSeconds(5)
        // zero means "wait indefinitely"; the Duration form is the one Groovy truthiness
        // would silently swallow, since Duration.asBoolean() is false at zero
        '0 sec'                 | null
        Duration.of('0 sec')    | null
    }

    def 'should reject a connect timeout that bounds nothing' () {
        when:
        new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            httpClient: [connectTimeout: TIMEOUT]
        ])

        then: 'the failure names the option, instead of surfacing from the client builder'
        def e = thrown(IllegalArgumentException)
        e.message.contains("'seqera.executor.httpClient.connectTimeout' must be greater than zero")

        where:
        // zero is unbounded for requestTimeout but meaningless here, so it must not be
        // silently accepted and handed to a client that rejects it
        TIMEOUT << ['0 sec', Duration.of('0 sec')]
    }

    def 'should bound the connect phase separately from the response' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            httpClient: [connectTimeout: '3 sec', requestTimeout: '5 sec']
        ])

        then: 'the two bound different phases and neither displaces the other'
        config.httpOpts().connectTimeout() == java.time.Duration.ofSeconds(3)
        config.httpOpts().requestTimeout() == java.time.Duration.ofSeconds(5)
    }

    def 'should create config with all settings' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            backend: [region: 'eu-west-1'],
            keyPairName: 'my-key',
            batchFlushInterval: '2 sec',
            httpClient: [requestTimeout: '5 sec'],
            scheduling: [
                provisioning: 'spot'
            ]
        ])

        then:
        config.endpoint == 'https://sched.example.com'
        config.backend.region == 'eu-west-1'
        config.keyPairName == 'my-key'
        config.batchFlushInterval == Duration.of('2 sec')
        config.httpOpts().requestTimeout() == java.time.Duration.ofSeconds(5)
        config.scheduling.provisioning == 'spot'
    }

    def 'should parse the auto labels with the runtime helper' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            autoLabels: true
        ])

        then:
        config.autoLabels == AutoLabels.DEFAULT_NAMES
    }

    def 'should reject unknown auto labels name' () {
        when:
        new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            autoLabels: ['runName', 'foo']
        ])

        then:
        def err = thrown(IllegalArgumentException)
        err.message.contains("'seqera.executor.autoLabels'")
        err.message.contains('foo')
        err.message.contains('valid names')
    }

    def 'should move the deprecated option #KEY to #PATH' () {
        given:
        def input = [endpoint: 'https://sched.example.com']
        LegacyOptions.put(input, KEY, VALUE)

        when:
        def opts = new ExecutorOpts(input)
        def actual = PATH.tokenize('.').inject((Object)opts) { obj, name -> obj."$name" }

        then:
        actual == EXPECTED

        where:
        KEY                                    | VALUE          | PATH                          | EXPECTED
        'provider'                             | 'gcp'          | 'backend.type'                | 'gcp'
        'region'                               | 'us-east-1'    | 'backend.region'              | 'us-east-1'
        'computeEnvId'                         | 'ce-1'         | 'backend.computeEnvId'        | 'ce-1'
        'additionalRegions'                    | ['us-west-2']  | 'backend.additionalRegions.region' | ['us-west-2']
        'providerConfig'                       | [a: 'b']       | 'backend.config'              | [a: 'b']
        'predictionModel'                      | 'qr/v3'        | 'scheduling.predictionModel'  | 'qr/v3'
        'fusionMode'                           | 'native'       | 'fusion.mode'                 | 'native'
        'shellEnabled'                         | true           | 'access.shell'                | true
        'schedulingRequirement.maxCpusPerUser' | 8              | 'scheduling.maxCpusPerUser'   | 8
        'machineRequirement.provisioning'      | 'spot'         | 'scheduling.provisioning'     | 'spot'
        'machineRequirement.maxSpotAttempts'   | 2              | 'scheduling.maxSpotAttempts'  | 2
        'machineRequirement.onDemandCostRatio' | 1.5            | 'scheduling.onDemandCostRatio'| 1.5d
        'machineRequirement.machineTypes'      | ['m5']         | 'machine.types'               | ['m5']
        'machineRequirement.machineFamilies'   | ['c5']         | 'machine.types'               | ['c5']
        'machineRequirement.diskSize'          | '50 GB'        | 'machine.disk.size'           | MemoryUnit.of('50 GB')
        'machineRequirement.diskAllocation'    | 'ssd'          | 'machine.disk.allocation'     | 'ssd'
        'machineRequirement.diskMountPath'     | '/data'        | 'machine.disk.mountPath'      | '/data'
    }

    def 'should cover every deprecated option in the table above' () {
        expect:
        LegacyOptions.CONFIG.keySet() == [
            'provider', 'region', 'computeEnvId', 'additionalRegions', 'providerConfig', 'predictionModel',
            'fusionMode', 'shellEnabled', 'schedulingRequirement.maxCpusPerUser',
            'machineRequirement.provisioning', 'machineRequirement.maxSpotAttempts', 'machineRequirement.onDemandCostRatio',
            'machineRequirement.machineTypes', 'machineRequirement.machineFamilies', 'machineRequirement.diskSize',
            'machineRequirement.diskAllocation', 'machineRequirement.diskMountPath'
        ] as Set
    }

    def 'should prefer the new option over the deprecated one' () {
        when:
        def opts = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            region: 'us-east-1',
            backend: [region: 'eu-west-1'],
            machineRequirement: [provisioning: 'spot', diskSize: '50 GB'],
            scheduling: [provisioning: 'ondemand']
        ])

        then: 'the new name wins, the deprecated ones left are still applied'
        opts.backend.region == 'eu-west-1'
        opts.scheduling.provisioning == 'ondemand'
        opts.machine.disk.size == MemoryUnit.of('50 GB')
    }

    def 'should accept a ConfigObject without leaking empty scopes' () {
        given:
        def config = new ConfigObject()
        config.endpoint = 'https://sched.example.com'
        config.region = 'us-east-1'
        config.machineRequirement.provisioning = 'spot'

        when:
        def normalized = LegacyOptions.normalize(config)
        def opts = new ExecutorOpts(config)

        then:
        opts.backend.region == 'us-east-1'
        opts.scheduling.provisioning == 'spot'
        and: 'no deprecated or empty scope is left behind'
        normalized.keySet() == ['endpoint', 'backend', 'scheduling'] as Set
        !normalized.values().any { it instanceof ConfigObject }
    }

    def 'should create config with taskEnvironment' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            taskEnvironment: [FOO: 'bar', BAZ: 'qux']
        ])

        then:
        config.taskEnvironment == [FOO: 'bar', BAZ: 'qux']
    }

    def 'should handle null taskEnvironment' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com'
        ])

        then:
        config.taskEnvironment == null
    }

    def 'should handle empty taskEnvironment' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            taskEnvironment: [:]
        ])

        then:
        config.taskEnvironment == [:]
    }

    def 'should create config with the backend scope' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            backend: [type: 'aws', region: 'us-west-2', computeEnvId: 'ce-12345', config: [subnetId: 'subnet-1']]
        ])

        then:
        config.backend.type == 'aws'
        config.backend.region == 'us-west-2'
        config.backend.computeEnvId == 'ce-12345'
        config.backend.config == [subnetId: 'subnet-1']
    }

    def 'should create config with strategy' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            strategy: 'vm'
        ])

        then:
        config.strategy == 'vm'
    }

    def 'should default strategy to null' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com'
        ])

        then:
        config.strategy == null
    }


}
