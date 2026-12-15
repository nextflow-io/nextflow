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
 * The {@code seqera.executor.machine} scope: the machines the tasks run on.
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@CompileStatic
class MachineOpts implements ConfigScope {

    @ConfigOption
    @Description("""
        List of acceptable machine type patterns. Supports exact types (e.g., `t3.small`),
        family prefixes (e.g., `m5` matches all m5 sizes), and glob wildcards (e.g., `t*.small`).
    """)
    final List<String> types

    @Description("""
        The disk attached to the machine and mounted into the task container.
    """)
    final DiskOpts disk

    /* required by config scope -- do not remove */
    MachineOpts() {}

    MachineOpts(Map opts) {
        this.types = opts.types as List<String>
        this.disk = new DiskOpts(opts.disk as Map ?: Map.of())
    }

    List<String> getTypes() { types }

    DiskOpts getDisk() { disk }
}
