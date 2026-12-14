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

import groovy.transform.CompileStatic
import nextflow.config.spec.ConfigOption
import nextflow.config.spec.ConfigScope
import nextflow.script.dsl.Description

/**
 * The {@code seqera.executor.backend} scope: where the run executes.
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@CompileStatic
class BackendOpts implements ConfigScope {

    @ConfigOption
    @Description("""
        The compute backend: `aws`, `gcp`, `azure` or `local`. When omitted, the scheduler
        resolves it from the compute environment and the region.
    """)
    final String type

    @ConfigOption
    @Description("""
        The primary region of the run (e.g. `eu-west-1`). A region set by the compute environment takes precedence.
    """)
    final String region

    @ConfigOption
    @Description("""
        The Seqera Platform compute environment ID. When specified, the scheduler resolves
        the compute environment directly by this ID instead of listing all workspace CEs.
        Used as a fallback when the workflow launch does not include a CE reference.
    """)
    final String computeEnvId

    @ConfigOption(types=[String])
    @Description("""
        Additional cloud regions the scheduler can use for task execution, besides `region`.
        Each entry is either a region name or a map with the `region` and, optionally, the
        `network` to run tasks in (`vpcId`, `subnetIds`, `securityGroups`). For example:
        `['us-east-1', [region: 'us-west-2', network: [vpcId: 'vpc-1', subnetIds: ['subnet-1'], securityGroups: ['sg-1']]]]`.
        A comma-separated string of region names is also accepted.
        When it names a region, or is an empty list (`[]`), it overrides the regions of the
        Seqera Platform compute environment. Otherwise the compute environment's regions apply,
        including when it names no region (e.g. an empty string, or only null or blank entries).
    """)
    final List additionalRegions

    @ConfigOption
    @Description("""
        Backend-specific settings merged into the properties of the clusters the run uses
        (for cluster isolation).
    """)
    final Map<String,String> config

    /* required by config scope -- do not remove */
    BackendOpts() {}

    BackendOpts(Map opts) {
        this.type = opts.type as String
        this.region = opts.region as String
        this.computeEnvId = opts.computeEnvId as String
        this.additionalRegions = AdditionalRegionOpts.parse(opts.additionalRegions)
        this.config = opts.config as Map<String,String>
    }

    String getType() { type }

    String getRegion() { region }

    String getComputeEnvId() { computeEnvId }

    List<AdditionalRegionOpts> getAdditionalRegions() { additionalRegions as List<AdditionalRegionOpts> }

    Map<String,String> getConfig() { config }
}
