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
 * The {@code seqera.executor.machine.disk} scope: the disk attached to a task's machine.
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@CompileStatic
class DiskOpts implements ConfigScope {

    @ConfigOption
    @Description("""
        The disk size (e.g. `100.GB`). The process `disk` directive takes precedence.
    """)
    final MemoryUnit size

    @ConfigOption
    @Description("""
        The disk allocation strategy: `node` or `ssd` (`nvme` is a deprecated alias of `ssd`).
        - `node`: Per-node disk attached when the instance is launched and shared by its tasks (default)
        - `ssd`: The instance local SSD (NVMe instance store); requires instance types with local storage, and its size is fixed by the instance type
    """)
    final String allocation

    @ConfigOption
    @Description("""
        The container path where the disk is mounted (default: `/tmp`).
    """)
    final String mountPath

    /* required by config scope -- do not remove */
    DiskOpts() {}

    DiskOpts(Map opts) {
        this.size = opts.size instanceof MemoryUnit
            ? opts.size as MemoryUnit
            : (opts.size ? MemoryUnit.of(opts.size as String) : null)
        this.allocation = opts.allocation as String
        this.mountPath = opts.mountPath as String
    }

    MemoryUnit getSize() { size }

    String getAllocation() { allocation }

    String getMountPath() { mountPath }
}
