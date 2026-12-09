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

import io.seqera.config.AdditionalRegionOpts
import io.seqera.config.MachineRequirementOpts
import io.seqera.config.SchedulingRequirementOpts
import io.seqera.sched.api.schema.v1b1.AdditionalRegionV1b1
import io.seqera.sched.api.schema.v1b1.BackendTypeV1b1
import io.seqera.sched.api.schema.v1b1.DiskAllocationV1b1
import io.seqera.sched.api.schema.v1b1.FusionModeV1b1
import io.seqera.sched.api.schema.v1b1.NetworkV1b1
import io.seqera.sched.api.schema.v1b1.PredictionModelV1b1
import io.seqera.sched.api.schema.v1b1.PriceModelV1b1
import io.seqera.sched.api.schema.v1b1.ProvisioningV1b1
import nextflow.cloud.types.PriceModel
import nextflow.fusion.FusionConfig
import nextflow.util.MemoryUnit
import spock.lang.Specification

/**
 * Unit tests for SchemaMapperUtil
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class MapperUtilTest extends Specification {

    def 'should map the provider to the backend type' () {
        expect:
        SchemaMapperUtil.toBackendType(PROVIDER) == EXPECTED

        where:
        PROVIDER | EXPECTED
        null     | null
        ''       | null
        'aws'    | BackendTypeV1b1.AWS_VM
        'gcp'    | BackendTypeV1b1.GCP_VM
        'azure'  | BackendTypeV1b1.AZR_VM
        'local'  | BackendTypeV1b1.LOCAL_DKR
        'AWS'    | BackendTypeV1b1.AWS_VM
    }

    def 'should reject an invalid provider' () {
        when:
        SchemaMapperUtil.toBackendType('foo')

        then:
        def e = thrown(IllegalArgumentException)
        e.message.contains("'foo'")
    }

    def 'should return null machine for null or empty opts' () {
        expect:
        SchemaMapperUtil.toMachine(null) == null
        SchemaMapperUtil.toMachine(new MachineRequirementOpts([:])) == null
        SchemaMapperUtil.toMachine(null, null, null) == null
    }

    def 'should map machine types' () {
        when:
        def result = SchemaMapperUtil.toMachine(new MachineRequirementOpts([machineTypes: ['m5', 'c5']]))

        then:
        result.types == ['m5', 'c5']
    }

    def 'should send the on-demand cost ratio only when set, including zero' () {
        when: 'mapped for the run (the default for its tasks) and for a task'
        def opts = new MachineRequirementOpts([onDemandCostRatio: RATIO])
        def runSched = SchemaMapperUtil.toScheduling(opts, null, null)
        def taskSched = SchemaMapperUtil.toScheduling(opts, 0, null)

        then:
        runSched?.onDemandCostRatio == EXPECTED
        taskSched?.onDemandCostRatio == EXPECTED

        where:
        RATIO   | EXPECTED
        null    | null      // absent: the scheduler's per-cloud default applies
        0       | 0d        // explicit zero: no limit, must not be dropped
        2.5     | 2.5d
    }

    def 'should reject a negative on-demand cost ratio' () {
        when:
        SchemaMapperUtil.toScheduling(new MachineRequirementOpts([onDemandCostRatio: -1]), null, null)

        then:
        def e = thrown(IllegalArgumentException)
        e.message.contains('onDemandCostRatio')
    }

    def 'should map run scheduling' () {
        when:
        def result = SchemaMapperUtil.toScheduling(
            new MachineRequirementOpts([provisioning: 'spotFirst', maxSpotAttempts: 3]),
            new SchedulingRequirementOpts([maxCpusPerUser: 16]),
            'qr/v3')

        then:
        result.provisioning == ProvisioningV1b1.SPOT_FIRST
        result.maxSpotAttempts == 3
        result.maxCpusPerUser == 16
        result.predictionModel == PredictionModelV1b1.fromValue('qr/v3')
    }

    def 'should return null run scheduling when nothing is set' () {
        expect:
        SchemaMapperUtil.toScheduling(null, null, null) == null
        SchemaMapperUtil.toScheduling(new MachineRequirementOpts([:]), new SchedulingRequirementOpts([:]), null) == null
    }

    def 'should map maxCpusPerUser alone' () {
        when:
        def result = SchemaMapperUtil.toScheduling(null, new SchedulingRequirementOpts([maxCpusPerUser: 16]), null)

        then:
        result.maxCpusPerUser == 16
        result.provisioning == null
    }

    def 'should map task scheduling' () {
        when:
        def result = SchemaMapperUtil.toScheduling(new MachineRequirementOpts([provisioning: 'spot']), 2, null)

        then:
        result.provisioning == ProvisioningV1b1.SPOT
        result.maxSpotAttempts == 2
        result.maxCpusPerUser == null
    }

    def 'should map task spot attempts alone' () {
        when:
        def result = SchemaMapperUtil.toScheduling(null, FusionConfig.DEFAULT_SNAPSHOT_MAX_SPOT_ATTEMPTS, null)

        then:
        result.maxSpotAttempts == FusionConfig.DEFAULT_SNAPSHOT_MAX_SPOT_ATTEMPTS
    }

    def 'should not set maxSpotAttempts when spot attempts is zero' () {
        expect:
        SchemaMapperUtil.toScheduling(new MachineRequirementOpts([provisioning: 'spot']), 0, null).maxSpotAttempts == null
    }

    def 'should map provisioning' () {
        expect:
        SchemaMapperUtil.toProvisioning(null) == null
        SchemaMapperUtil.toProvisioning('spot') == ProvisioningV1b1.SPOT
        SchemaMapperUtil.toProvisioning('ondemand') == ProvisioningV1b1.ON_DEMAND
        SchemaMapperUtil.toProvisioning('spotFirst') == ProvisioningV1b1.SPOT_FIRST
    }

    def 'should reject an invalid provisioning' () {
        when:
        SchemaMapperUtil.toProvisioning('invalid')

        then:
        thrown(IllegalArgumentException)
    }

    def 'should map fusion mode' () {
        expect:
        SchemaMapperUtil.toFusionMode(null) == null
        SchemaMapperUtil.toFusionMode('wave') == FusionModeV1b1.WAVE
        SchemaMapperUtil.toFusionMode('native') == FusionModeV1b1.NATIVE
    }

    def 'should map price model' () {
        expect:
        SchemaMapperUtil.toPriceModel(null) == null
        SchemaMapperUtil.toPriceModel(PriceModelV1b1.SPOT) == PriceModel.spot
        SchemaMapperUtil.toPriceModel(PriceModelV1b1.STANDARD) == PriceModel.standard
    }

    // tests for machine arch and disk

    def 'should use taskArch when opts is null' () {
        when:
        def result = SchemaMapperUtil.toMachine(null, 'arm64', null)

        then:
        result.arch == 'arm64'
        result.types == null
    }

    def 'should merge config settings with taskArch' () {
        when:
        def result = SchemaMapperUtil.toMachine(new MachineRequirementOpts([machineTypes: ['m5', 'c5']]), 'arm64', null)

        then:
        result.arch == 'arm64'
        result.types == ['m5', 'c5']
    }

    def 'should include disk in machine' () {
        when:
        def result = SchemaMapperUtil.toMachine(new MachineRequirementOpts([:]), 'x86_64', MemoryUnit.of('200 GB'))

        then:
        result.arch == 'x86_64'
        result.disk.sizeGiB == 200
    }

    def 'should return machine with only disk' () {
        when:
        def result = SchemaMapperUtil.toMachine(null, null, MemoryUnit.of('100 GB'))

        then:
        result.arch == null
        result.disk.sizeGiB == 100
    }

    def 'should prefer the task disk size over the config one' () {
        expect:
        SchemaMapperUtil.toMachine(new MachineRequirementOpts([diskSize: '50 GB']), null, null).disk.sizeGiB == 50
        SchemaMapperUtil.toMachine(new MachineRequirementOpts([diskSize: '50 GB']), null, MemoryUnit.of('80 GB')).disk.sizeGiB == 80
    }

    // tests for disk mapping

    def 'should return null disk for null or zero disk size' () {
        expect:
        SchemaMapperUtil.toDisk(null) == null
        SchemaMapperUtil.toDisk(MemoryUnit.of(0)) == null
    }

    def 'should map disk size with defaults' () {
        when:
        def result = SchemaMapperUtil.toDisk(MemoryUnit.of('100 GB'))

        then:
        result.sizeGiB == 100
        result.allocation == DiskAllocationV1b1.NODE
        result.mountPath == null
    }

    def 'should map disk size in different units' () {
        expect:
        SchemaMapperUtil.toDisk(MemoryUnit.of('1 TB')).sizeGiB == 1024
        SchemaMapperUtil.toDisk(MemoryUnit.of('50 GB')).sizeGiB == 50
    }

    def 'should map disk allocation' () {
        expect:
        SchemaMapperUtil.toDiskAllocation(null) == null
        SchemaMapperUtil.toDiskAllocation('node') == DiskAllocationV1b1.NODE
        SchemaMapperUtil.toDiskAllocation('ssd') == DiskAllocationV1b1.SSD
        // deprecated alias
        SchemaMapperUtil.toDiskAllocation('nvme') == DiskAllocationV1b1.SSD
    }

    def 'should throw exception for invalid disk allocation' () {
        when:
        SchemaMapperUtil.toDiskAllocation(VALUE)

        then:
        thrown(IllegalArgumentException)

        where:
        VALUE << ['invalid', 'task']
    }

    def 'should create ssd disk without disk size' () {
        when:
        def result = SchemaMapperUtil.toDisk(null, new MachineRequirementOpts([diskAllocation: 'ssd']))

        then:
        result.allocation == DiskAllocationV1b1.SSD
        result.sizeGiB == null
    }

    def 'should set diskMountPath for all allocation types' () {
        when:
        def result = SchemaMapperUtil.toDisk(MemoryUnit.of('100 GB'), new MachineRequirementOpts([diskAllocation: ALLOCATION, diskMountPath: '/data']))

        then:
        result.allocation == EXPECTED_ALLOCATION
        result.sizeGiB == 100
        result.mountPath == '/data'

        where:
        ALLOCATION | EXPECTED_ALLOCATION
        'node'     | DiskAllocationV1b1.NODE
        'ssd'      | DiskAllocationV1b1.SSD
    }

    def 'should map additional regions' () {
        expect:
        SchemaMapperUtil.toAdditionalRegions(null) == null
        SchemaMapperUtil.toAdditionalRegions([]) == []

        and:
        SchemaMapperUtil.toAdditionalRegions([
            new AdditionalRegionOpts('us-east-1'),
            new AdditionalRegionOpts('us-west-2', 'vpc-1', ['subnet-1'], ['sg-1'])
        ]) == [
            new AdditionalRegionV1b1().region('us-east-1'),
            new AdditionalRegionV1b1().region('us-west-2').network(new NetworkV1b1().vpcId('vpc-1').subnetIds(['subnet-1']).securityGroups(['sg-1']))
        ]
    }

}
