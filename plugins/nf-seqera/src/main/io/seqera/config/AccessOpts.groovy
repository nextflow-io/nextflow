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
 * The {@code seqera.executor.access} scope: interactive access to the run's tasks.
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@CompileStatic
class AccessOpts implements ConfigScope {

    @ConfigOption
    @Description("""
        Enable on-demand interactive shell access (e.g. SSH) to this run's task containers
        (VM and local backends). When `true`, a running task can be reached with
        `sched task ssh <task-id>` (or a plain `ssh <task-id>@<scheduler>`), and the
        connection survives task completion. Default: `false`.
    """)
    final boolean shell

    /* required by config scope -- do not remove */
    AccessOpts() {}

    AccessOpts(Map opts) {
        this.shell = opts.shell as boolean
    }

    boolean getShell() { shell }
}
