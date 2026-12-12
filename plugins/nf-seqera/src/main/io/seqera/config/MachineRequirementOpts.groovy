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
import nextflow.util.MemoryUnit

/**
 * Machine/infrastructure requirements configuration options.
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Deprecated
@CompileStatic
class MachineRequirementOpts implements ConfigScope {

    @Deprecated
    @ConfigOption
    @Description("""
        DEPRECATED: use `seqera.executor.scheduling.provisioning` instead.

        The instance provisioning mode: `spot`, `ondemand`, or `spotFirst`.
    """)
    final String provisioning

    @Deprecated
    @ConfigOption
    @Description("""
        DEPRECATED: use `seqera.executor.scheduling.maxSpotAttempts` instead.

        Maximum number of spot retry attempts before falling back to on-demand.
        Only used when provisioning is `spot` or `spotFirst`.
    """)
    final Integer maxSpotAttempts

    @Deprecated
    @ConfigOption
    @Description("""
        DEPRECATED: use `seqera.executor.scheduling.onDemandCostRatio` instead.

        Cost limit on the spot to on-demand fallback. With `spotFirst`, a task falls back to on-demand
        only while on-demand costs at most this multiple of the spot price. When not set, the
        scheduler's default for the cloud provider applies. Set to `0` to remove the limit, so tasks
        always fall back whatever the price. Only used when provisioning is `spotFirst`.
    """)
    final Double onDemandCostRatio

    @Deprecated
    @ConfigOption
    @Description("""
        DEPRECATED: use `seqera.executor.machine.types` instead.

        List of acceptable machine type patterns. Supports exact types (e.g., `t3.small`),
        family prefixes (e.g., `m5` matches all m5 sizes), and glob wildcards (e.g., `t*.small`).
    """)
    final List<String> machineTypes

    @Deprecated
    @ConfigOption
    @Description("""
        DEPRECATED: use `seqera.executor.machine.disk.allocation` instead.

        The disk allocation strategy: `node` or `ssd` (`nvme` is a deprecated alias of `ssd`).
        - `node`: Per-node disk attached when the instance is launched and shared by its tasks (default)
        - `ssd`: The instance local SSD (NVMe instance store); requires instance types with local storage, and its size is fixed by the instance type
    """)
    final String diskAllocation

    @Deprecated
    @ConfigOption
    @Description("""
        DEPRECATED: use `seqera.executor.machine.disk.mountPath` instead.

        The container path where the disk is mounted (e.g., `/data`).
        Default: `/tmp`.
    """)
    final String diskMountPath

    @Deprecated
    @ConfigOption
    @Description("""
        DEPRECATED: use `seqera.executor.machine.disk.size` instead.

        The disk size for session-level storage (e.g., `100.GB`).
    """)
    final MemoryUnit diskSize

    /* required by config scope -- do not remove */
    MachineRequirementOpts() {}
}
