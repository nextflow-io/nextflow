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
 * The {@code seqera.executor.fusion} scope: how the run's tasks get the Fusion client.
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@CompileStatic
class FusionOpts implements ConfigScope {

    static final List<String> MODES = ['wave', 'native']

    @ConfigOption
    @Description("""
        *Experimental: may change in a future release.*

        How the task containers get the Fusion client. Supported values:
          - `wave` (default): Wave adds the Fusion layer to the task container
          - `native`: the compute hosts provide the Fusion client; Wave is optional
    """)
    final String mode

    /* required by config scope -- do not remove */
    FusionOpts() {}

    FusionOpts(Map opts) {
        this.mode = opts.mode as String ?: null
        if( mode && mode !in MODES )
            throw new IllegalArgumentException("Invalid 'seqera.executor.fusion.mode' value: '$mode' - valid values: ${MODES.join(', ')}")
    }

    String getMode() { mode }
}
