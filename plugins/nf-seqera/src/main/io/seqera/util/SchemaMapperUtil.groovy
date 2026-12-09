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

import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import io.seqera.config.AdditionalRegionOpts
import io.seqera.config.MachineRequirementOpts
import io.seqera.config.SchedulingRequirementOpts
import io.seqera.sched.api.schema.v1b1.AdditionalRegionV1b1
import io.seqera.sched.api.schema.v1b1.BackendTypeV1b1
import io.seqera.sched.api.schema.v1b1.DiskAllocationV1b1
import io.seqera.sched.api.schema.v1b1.DiskV1b1
import io.seqera.sched.api.schema.v1b1.FusionModeV1b1
import io.seqera.sched.api.schema.v1b1.MachineV1b1
import io.seqera.sched.api.schema.v1b1.NetworkV1b1
import io.seqera.sched.api.schema.v1b1.PredictionModelV1b1
import io.seqera.sched.api.schema.v1b1.PriceModelV1b1
import io.seqera.sched.api.schema.v1b1.ProvisioningV1b1
import io.seqera.sched.api.schema.v1b1.SchedulingV1b1
import nextflow.cloud.types.PriceModel
import nextflow.util.MemoryUnit

/**
 * Utility class to map Nextflow config objects to Sched API (v1b1) schema objects.
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Slf4j
@CompileStatic
class SchemaMapperUtil {

    /**
     * Maps the {@code seqera.executor.provider} setting to the backend type.
     *
     * @param provider the provider name ({@code aws}, {@code gcp}, {@code azure}, {@code local}), or null
     * @return the backend type, or null when the provider is not set: the scheduler then resolves it
     *      from the compute environment and the region
     */
    static BackendTypeV1b1 toBackendType(String provider) {
        if( !provider )
            return null
        switch( provider.trim().toLowerCase() ) {
            case 'aws': return BackendTypeV1b1.AWS_VM
            case 'gcp': return BackendTypeV1b1.GCP_VM
            case 'azure': return BackendTypeV1b1.AZR_VM
            case 'local': return BackendTypeV1b1.LOCAL_DKR
            default: throw new IllegalArgumentException("Invalid 'seqera.executor.provider' value: '${provider}' - valid values: aws, gcp, azure, local")
        }
    }

    /**
     * Maps the additional regions config to the API objects.
     *
     * @param opts the config options (can be null)
     * @return the API objects, or null if opts is null. An empty list is kept, since the
     *      scheduler takes it as an override of the compute environment's regions
     */
    static List<AdditionalRegionV1b1> toAdditionalRegions(List<AdditionalRegionOpts> opts) {
        if( opts == null )
            return null
        return opts.collect { AdditionalRegionOpts it ->
            new AdditionalRegionV1b1()
                .region(it.region)
                .network(it.hasNetwork() ? toNetwork(it) : null)
        }
    }

    private static NetworkV1b1 toNetwork(AdditionalRegionOpts opts) {
        new NetworkV1b1()
            .vpcId(opts.vpcId)
            .subnetIds(opts.subnetIds)
            .securityGroups(opts.securityGroups)
    }

    /**
     * Maps the run-level machine settings.
     *
     * @param opts the config options (can be null)
     * @return the machine object, or null if there are no settings
     */
    static MachineV1b1 toMachine(MachineRequirementOpts opts) {
        return toMachine(opts, null, null)
    }

    /**
     * Maps the machine settings of a task, merging the config with the task arch and disk.
     *
     * @param opts the config options (can be null)
     * @param arch the task container platform/arch (can be null)
     * @param diskSize the disk size from the task config, overriding the config one (can be null)
     * @return the machine object, or null if there are no settings
     */
    static MachineV1b1 toMachine(MachineRequirementOpts opts, String arch, MemoryUnit diskSize) {
        final types = opts?.machineTypes
        final disk = toDisk(diskSize ?: opts?.diskSize, opts)
        if( !arch && !types && !disk )
            return null
        new MachineV1b1()
            .arch(arch)
            .types(types)
            .disk(disk)
    }

    /**
     * Maps the run-level scheduling settings.
     *
     * @param opts the machine config options (can be null)
     * @param scheduling the scheduling config options (can be null)
     * @param predictionModel the run prediction model (can be null)
     * @return the scheduling object, or null if there are no settings
     */
    static SchedulingV1b1 toScheduling(MachineRequirementOpts opts, SchedulingRequirementOpts scheduling, String predictionModel) {
        final result = toScheduling(opts, opts?.maxSpotAttempts ?: 0, predictionModel)
        final maxCpus = scheduling?.maxCpusPerUser
        if( maxCpus == null )
            return result
        return (result ?: new SchedulingV1b1()).maxCpusPerUser(maxCpus)
    }

    /**
     * Maps the scheduling settings of a task.
     *
     * @param opts the machine config options (can be null)
     * @param spotAttempts the number of spot attempts, {@code 0} when not applicable
     * @param predictionModel the prediction model, or null to inherit the run one
     * @return the scheduling object, or null if there are no settings
     */
    static SchedulingV1b1 toScheduling(MachineRequirementOpts opts, int spotAttempts, String predictionModel) {
        final provisioning = toProvisioning(opts?.provisioning)
        final maxSpotAttempts = spotAttempts > 0 ? spotAttempts : null
        final costRatio = toOnDemandCostRatio(opts)
        final model = predictionModel ? PredictionModelV1b1.fromValue(predictionModel) : null
        if( !provisioning && !maxSpotAttempts && costRatio == null && !model )
            return null
        new SchedulingV1b1()
            .provisioning(provisioning)
            .maxSpotAttempts(maxSpotAttempts)
            .onDemandCostRatio(costRatio)
            .predictionModel(model)
    }

    /**
     * Validates the spot to on-demand fallback cost ratio. Compared against null rather than by
     * truthiness, because an explicit {@code 0} (no limit) is a real value that must be sent.
     *
     * @param opts the config options (can be null)
     * @return the ratio, or null when not set
     */
    static Double toOnDemandCostRatio(MachineRequirementOpts opts) {
        final ratio = opts?.onDemandCostRatio
        if( ratio != null && ratio < 0 )
            throw new IllegalArgumentException("Invalid onDemandCostRatio value: ${ratio} -- the value must be zero or a positive number")
        return ratio
    }

    /**
     * Maps a disk size to the disk API object. With {@code ssd} allocation the disk is the
     * instance local SSD, whose size is fixed by the instance type, so it is sent even with no size.
     *
     * @param diskSize the disk size (can be null)
     * @param opts the machine requirement options with disk settings (can be null)
     * @return the disk API object, or null if there is no disk
     */
    static DiskV1b1 toDisk(MemoryUnit diskSize, MachineRequirementOpts opts=null) {
        final allocation = toDiskAllocation(opts?.diskAllocation)
        if( allocation == DiskAllocationV1b1.SSD ) {
            return new DiskV1b1()
                .sizeGiB(diskSize ? diskSize.toGiga() as Integer : null)
                .allocation(allocation)
                .mountPath(opts?.diskMountPath)
        }
        if( !diskSize || diskSize.toGiga() <= 0 )
            return null
        new DiskV1b1()
            .sizeGiB(diskSize.toGiga() as Integer)
            .allocation(DiskAllocationV1b1.NODE)
            .mountPath(opts?.diskMountPath)
    }

    /**
     * Maps a disk allocation string to the API enum.
     *
     * @param value the disk allocation: {@code node} or {@code ssd} ({@code nvme} is a deprecated alias of {@code ssd})
     * @return the API enum value, or null if value is null
     */
    static DiskAllocationV1b1 toDiskAllocation(String value) {
        if( !value )
            return null
        switch( value ) {
            case 'node': return DiskAllocationV1b1.NODE
            case 'ssd': return DiskAllocationV1b1.SSD
            case 'nvme':
                log.warn1("The `diskAllocation` value 'nvme' is deprecated -- use 'ssd' instead")
                return DiskAllocationV1b1.SSD
            default: throw new IllegalArgumentException("Invalid diskAllocation value: '${value}' - valid values: node, ssd")
        }
    }

    /**
     * Maps a provisioning string to the API enum.
     *
     * @param value the provisioning: {@code spot}, {@code ondemand} or {@code spotFirst}
     * @return the API enum value, or null if value is null
     */
    static ProvisioningV1b1 toProvisioning(String value) {
        if( !value )
            return null
        switch( value ) {
            case 'spot': return ProvisioningV1b1.SPOT
            case 'ondemand': return ProvisioningV1b1.ON_DEMAND
            case 'spotFirst': return ProvisioningV1b1.SPOT_FIRST
            default: throw new IllegalArgumentException("Invalid provisioning value: '${value}' - valid values: spot, ondemand, spotFirst")
        }
    }

    /**
     * Maps the {@code seqera.executor.fusionMode} setting to the API enum.
     *
     * @param value the fusion mode: {@code wave} or {@code native}
     * @return the API enum value, or null if value is null
     */
    static FusionModeV1b1 toFusionMode(String value) {
        value ? FusionModeV1b1.fromValue(value.toUpperCase()) : null
    }

    /**
     * Maps Sched API PriceModel to Nextflow PriceModel.
     *
     * @param schedPriceModel the Sched API price model
     * @return the Nextflow PriceModel, or null if input is null or unknown
     */
    static PriceModel toPriceModel(PriceModelV1b1 schedPriceModel) {
        if( schedPriceModel == null )
            return null
        switch( schedPriceModel ) {
            case PriceModelV1b1.SPOT:
                return PriceModel.spot
            case PriceModelV1b1.STANDARD:
                return PriceModel.standard
            default:
                return null
        }
    }

}
