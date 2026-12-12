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
        config.region == null
        config.additionalRegions == null
        config.provider == null
        config.keyPairName == null
        config.batchFlushInterval == Duration.of('5 sec')
        config.httpOpts().requestTimeout() == java.time.Duration.ofSeconds(45)
        config.httpOpts().connectTimeout() == java.time.Duration.ofSeconds(10)
        config.machineRequirement != null
        config.machineRequirement.provisioning == null
        !config.autoLabels
        !config.shellEnabled
        config.fusionMode == null
    }

    def 'should validate the fusion mode' () {
        expect:
        new ExecutorOpts([endpoint: 'https://sched.example.com', fusionMode: 'native']).fusionMode == 'native'
        new ExecutorOpts([endpoint: 'https://sched.example.com', fusionMode: 'wave']).fusionMode == 'wave'

        when:
        new ExecutorOpts([endpoint: 'https://sched.example.com', fusionMode: 'host'])
        then:
        def e = thrown(IllegalArgumentException)
        e.message == "Invalid 'seqera.executor.fusionMode' value: 'host' - valid values: wave, native"
    }

    def 'should enable on-demand shell access when set' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            shellEnabled: true
        ])

        then:
        config.shellEnabled
    }

    def 'should create config with custom region' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            region: 'us-west-2'
        ])

        then:
        config.endpoint == 'https://sched.example.com'
        config.region == 'us-west-2'
    }

    def 'should parse additional regions' () {
        expect:
        new ExecutorOpts([endpoint: 'https://sched.example.com', additionalRegions: VALUE]).additionalRegions*.region == EXPECTED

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
            additionalRegions: [
                'us-east-1',
                [region: 'us-west-2', network: [vpcId: 'vpc-1', subnetIds: ['subnet-1', 'subnet-2'], securityGroups: ['sg-1', 'sg-2']]],
                [region: 'eu-west-1', network: [subnetIds: ['subnet-3']]],
                [region: 'ap-south-1', network: [:]]
            ]
        ])

        then:
        config.additionalRegions == [
            new AdditionalRegionOpts('us-east-1'),
            new AdditionalRegionOpts('us-west-2', 'vpc-1', ['subnet-1', 'subnet-2'], ['sg-1', 'sg-2']),
            new AdditionalRegionOpts('eu-west-1', null, ['subnet-3'], null),
            new AdditionalRegionOpts('ap-south-1')
        ]
        !config.additionalRegions[0].hasNetwork()
        config.additionalRegions[1].hasNetwork()
        config.additionalRegions[2].hasNetwork()
        !config.additionalRegions[3].hasNetwork()
    }

    def 'should reject invalid additional regions' () {
        when:
        new ExecutorOpts([endpoint: 'https://sched.example.com', additionalRegions: VALUE])

        then:
        def e = thrown(IllegalArgumentException)
        e.message.contains(MESSAGE)

        where:
        VALUE                                                       | MESSAGE
        [[network: [vpcId: 'vpc-1']]]                               | "Missing 'region'"
        [[region: ' ']]                                             | "Missing 'region'"
        [[region: 'us-east-1', subnets: ['subnet-1']]]              | "Unknown option 'subnets' in 'seqera.executor.additionalRegions'"
        [[region: 'us-east-1', network: 'vpc-1']]                   | "Invalid 'network'"
        [[region: 'us-east-1', network: [vpc: 'vpc-1']]]            | "Unknown option 'vpc' in 'seqera.executor.additionalRegions.network'"
        [[region: 'us-east-1', network: [subnetIds: 'subnet-1']]]   | "Invalid 'subnetIds' in 'seqera.executor.additionalRegions.network' for region 'us-east-1' - expected a list"
        [[region: 'us-east-1', network: [securityGroups: 'sg-1']]]  | "Invalid 'securityGroups' in 'seqera.executor.additionalRegions.network' for region 'us-east-1' - expected a list"
        ['us-east-1', [region: 'US-East-1 ']]                       | "Duplicate region 'US-East-1' in 'seqera.executor.additionalRegions'"
        42                                                          | "Invalid 'seqera.executor.additionalRegions' value: 42 - expected a list or a comma-separated string"
    }

    def 'should declare additional regions as a list or a string in the config spec' () {
        given:
        def root = SpecNode.Scope.of(SeqeraConfig, '')

        expect:
        root.getOption(['executor', 'additionalRegions']).types() == [List, String]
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

    def 'should create config with machine requirement settings' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            machineRequirement: [
                provisioning: 'spotFirst',
                maxSpotAttempts: 3,
                machineTypes: ['m6g', 'c6g']
            ]
        ])

        then:
        config.machineRequirement != null
        config.machineRequirement.provisioning == 'spotFirst'
        config.machineRequirement.maxSpotAttempts == 3
        config.machineRequirement.machineTypes == ['m6g', 'c6g']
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
            region: 'eu-west-1',
            keyPairName: 'my-key',
            batchFlushInterval: '2 sec',
            httpClient: [requestTimeout: '5 sec'],
            machineRequirement: [
                provisioning: 'spot'
            ]
        ])

        then:
        config.endpoint == 'https://sched.example.com'
        config.region == 'eu-west-1'
        config.keyPairName == 'my-key'
        config.batchFlushInterval == Duration.of('2 sec')
        config.httpOpts().requestTimeout() == java.time.Duration.ofSeconds(5)
        config.machineRequirement.provisioning == 'spot'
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

    def 'should create config with prediction model' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            predictionModel: 'qr/v1'
        ])

        then:
        config.predictionModel == 'qr/v1'
    }

    def 'should default prediction model to null' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com'
        ])

        then:
        config.predictionModel == null
    }

    def 'should create config with schedulingRequirement.maxCpusPerUser' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            schedulingRequirement: [maxCpusPerUser: 16]
        ])

        then:
        config.schedulingRequirement.maxCpusPerUser == 16
    }

    def 'should default schedulingRequirement.maxCpusPerUser to null' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com'
        ])

        then:
        config.schedulingRequirement != null
        config.schedulingRequirement.maxCpusPerUser == null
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

    def 'should create config with providerConfig' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            providerConfig: [subnetId: 'subnet-1', securityGroup: 'sg-2']
        ])

        then:
        config.providerConfig == [subnetId: 'subnet-1', securityGroup: 'sg-2']
    }

    def 'should handle null providerConfig' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com'
        ])

        then:
        config.providerConfig == null
    }

    def 'should create config with computeEnvId' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            computeEnvId: 'ce-12345'
        ])

        then:
        config.computeEnvId == 'ce-12345'
    }

    def 'should default computeEnvId to null' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com'
        ])

        then:
        config.computeEnvId == null
    }

    def 'should create config with provider' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            provider: 'aws'
        ])

        then:
        config.provider == 'aws'
    }

    def 'should default provider to null' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com'
        ])

        then:
        config.provider == null
    }

    def 'should create config with provider and region' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            provider: 'aws',
            region: 'us-west-2'
        ])

        then:
        config.provider == 'aws'
        config.region == 'us-west-2'
    }

    def 'should create config with strategy' () {
        when:
        def config = new ExecutorOpts([
            endpoint: 'https://sched.example.com',
            provider: 'aws',
            strategy: 'vm'
        ])

        then:
        config.provider == 'aws'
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
