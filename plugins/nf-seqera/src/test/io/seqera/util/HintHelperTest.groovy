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

package io.seqera.util

import io.seqera.config.LegacyOptions
import io.seqera.config.MachineOpts
import io.seqera.config.SchedulingOpts
import nextflow.util.MemoryUnit
import spock.lang.Specification
import spock.lang.Unroll

/**
 * Tests for {@link HintHelper}
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class HintHelperTest extends Specification {

    def 'should return base opts when no seqera hints'() {
        given:
        def machine = new MachineOpts([types: ['m5']])
        def scheduling = new SchedulingOpts([provisioning: 'spot'])

        expect:
        HintHelper.overlayScheduling(scheduling, HINTS).is(scheduling)
        HintHelper.overlayMachine(machine, HINTS).is(machine)

        where:
        HINTS << [[:], [consumableResources: 'my-license']]
    }

    def 'should overlay scheduling hints'() {
        given:
        def base = new SchedulingOpts([provisioning: 'ondemand', maxCpusPerUser: 8])

        when:
        def result = HintHelper.overlayScheduling(base, [
            'seqera/scheduling.provisioning': 'spotFirst',
            'seqera/scheduling.maxSpotAttempts': 3,
            'seqera/scheduling.predictionModel': 'qr/v3'
        ])
        then:
        result.provisioning == 'spotFirst'
        result.maxSpotAttempts == 3
        result.predictionModel == 'qr/v3'
        and: 'the base values not overridden are preserved'
        result.maxCpusPerUser == 8
    }

    def 'should overlay onDemandCostRatio hint over the config value, zero included'() {
        given:
        def base = new SchedulingOpts([onDemandCostRatio: 3.25])

        when:
        def result = HintHelper.overlayScheduling(base, ['seqera/scheduling.onDemandCostRatio': 0])
        then: 'a task 0 (no limit) is a real value, not "unset"'
        result.onDemandCostRatio == 0d
    }

    def 'should overlay machine hints'() {
        given:
        def base = new MachineOpts([types: ['c5'], disk: [allocation: 'ssd', mountPath: '/scratch']])

        when:
        def result = HintHelper.overlayMachine(base, [
            'seqera/machine.types': ['m5', 'm5a'],
            'seqera/machine.disk.size': '100.GB',
            'seqera/machine.disk.allocation': 'node'
        ])
        then:
        result.types == ['m5', 'm5a']
        result.disk.size == MemoryUnit.of('100.GB')
        result.disk.allocation == 'node'
        and: 'the base values not overridden are preserved'
        result.disk.mountPath == '/scratch'
    }

    def 'should overlay a hint onto null base opts'() {
        expect:
        HintHelper.overlayMachine(null, ['seqera/machine.disk.mountPath': '/data']).disk.mountPath == '/data'
        HintHelper.overlayScheduling(null, ['seqera/scheduling.provisioning': 'spot']).provisioning == 'spot'
    }

    def 'should clear a setting with a null hint'() {
        expect:
        HintHelper.overlayScheduling(new SchedulingOpts([provisioning: 'spot', maxSpotAttempts: 2]), ['seqera/scheduling.maxSpotAttempts': null]).maxSpotAttempts == null
    }

    def 'should error on unknown seqera hint'() {
        when:
        HintHelper.extractSeqeraHints([(KEY): 'value'])
        then:
        def e = thrown(IllegalArgumentException)
        e.message.contains('Unknown Seqera Platform hint')
        e.message.contains(KEY)
        and: 'only the current keys are listed'
        e.message.contains('seqera/scheduling.provisioning')
        !e.message.contains('seqera/machineRequirement.provisioning')

        where:
        KEY << ['seqera/scheduling.unknownField', 'seqera/machineRequirement.unknownField']
    }

    def 'should ignore non-seqera hints in extraction'() {
        when:
        def result = HintHelper.extractSeqeraHints([
            consumableResources: 'my-license',
            'k8s/scheduling.nodeSelector': 'gpu=true',
            'seqera/scheduling.provisioning': 'spot'
        ])
        then:
        result == ['scheduling.provisioning': 'spot']
    }

    def 'should handle null hints map'() {
        expect:
        HintHelper.extractSeqeraHints(null).isEmpty()
    }

    def 'should accept unprefixed known keys and ignore unknown ones'() {
        when:
        def result = HintHelper.extractSeqeraHints([
            consumableResources: 'license-a=1',
            somethingElse: 'x',
            'scheduling.provisioning': 'spot',
            'machine.disk.mountPath': '/data',
        ])
        then:
        result == ['scheduling.provisioning': 'spot', 'machine.disk.mountPath': '/data']
    }

    def 'should give prefixed form precedence over unprefixed'() {
        when:
        def result = HintHelper.extractSeqeraHints([
            'scheduling.provisioning': 'ondemand',
            'seqera/scheduling.provisioning': 'spotFirst',
        ])
        then:
        result == ['scheduling.provisioning': 'spotFirst']
    }

    def 'should map the deprecated hint #KEY to #NEW'() {
        expect:
        HintHelper.extractSeqeraHints([('seqera/' + KEY): 'value']) == [(NEW): 'value']
        HintHelper.extractSeqeraHints([(KEY): 'value']) == [(NEW): 'value']

        where:
        KEY                                     | NEW
        'predictionModel'                       | 'scheduling.predictionModel'
        'machineRequirement.provisioning'       | 'scheduling.provisioning'
        'machineRequirement.maxSpotAttempts'    | 'scheduling.maxSpotAttempts'
        'machineRequirement.onDemandCostRatio'  | 'scheduling.onDemandCostRatio'
        'machineRequirement.machineTypes'       | 'machine.types'
        'machineRequirement.machineFamilies'    | 'machine.types'
        'machineRequirement.diskSize'           | 'machine.disk.size'
        'machineRequirement.diskAllocation'     | 'machine.disk.allocation'
        'machineRequirement.diskMountPath'      | 'machine.disk.mountPath'
    }

    def 'should cover every deprecated hint in the table above'() {
        expect:
        LegacyOptions.HINTS.keySet() == [
            'predictionModel', 'machineRequirement.provisioning', 'machineRequirement.maxSpotAttempts',
            'machineRequirement.onDemandCostRatio', 'machineRequirement.machineTypes', 'machineRequirement.machineFamilies',
            'machineRequirement.diskSize', 'machineRequirement.diskAllocation', 'machineRequirement.diskMountPath'
        ] as Set
    }

    def 'should prefer the new hint over the deprecated one'() {
        expect:
        HintHelper.extractSeqeraHints(HINTS) == ['scheduling.provisioning': 'spotFirst']

        where:
        HINTS << [
            ['seqera/machineRequirement.provisioning': 'ondemand', 'seqera/scheduling.provisioning': 'spotFirst'],
            ['seqera/scheduling.provisioning': 'spotFirst', 'seqera/machineRequirement.provisioning': 'ondemand'],
            ['seqera/machineRequirement.provisioning': 'ondemand', 'scheduling.provisioning': 'spotFirst'],
        ]
    }

    def 'should resolve the prediction model hint'() {
        expect:
        HintHelper.resolvePredictionModel(HINTS) == EXPECTED

        where:
        HINTS                                           | EXPECTED
        [:]                                             | null
        ['seqera/scheduling.predictionModel': 'qr/v3']  | 'qr/v3'
        ['seqera/predictionModel': 'none']              | 'none'
    }

    @Unroll
    def 'should resolve fusion.snapshot hint'() {
        expect:
        HintHelper.resolveFusionSnapshot(HINTS) == EXPECTED

        where:
        HINTS                                   | EXPECTED
        null                                    | null
        [:]                                     | null
        ['seqera/fusion.snapshot': false]       | false
        ['seqera/fusion.snapshot': true]        | true
        ['fusion.snapshot': 'False']            | false
        ['awsbatch/fusion.snapshot': true]      | null
    }

    def 'should reject a non boolean fusion.snapshot hint'() {
        when:
        HintHelper.resolveFusionSnapshot(['seqera/fusion.snapshot': 'off'])
        then:
        def e = thrown(IllegalArgumentException)
        e.message.contains('seqera/fusion.snapshot')
        e.message.contains('off')
    }

    def 'should not overlay fusion.snapshot hint onto machine and scheduling settings'() {
        given:
        def machine = new MachineOpts([types: ['m5.large']])
        def scheduling = new SchedulingOpts([provisioning: 'spot'])
        def hints = ['seqera/fusion.snapshot': false]
        expect:
        HintHelper.overlayMachine(machine, hints).is(machine)
        HintHelper.overlayScheduling(scheduling, hints).is(scheduling)
    }

}
