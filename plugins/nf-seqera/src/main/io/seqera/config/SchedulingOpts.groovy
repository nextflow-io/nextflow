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
 * The {@code seqera.executor.scheduling} scope: how machines are provisioned and how task
 * resources are estimated.
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@CompileStatic
class SchedulingOpts implements ConfigScope {

    @ConfigOption
    @Description("""
        The instance provisioning mode: `spot`, `ondemand`, or `spotFirst`.
    """)
    final String provisioning

    @ConfigOption
    @Description("""
        Maximum number of spot attempts before falling back to on-demand or failing.
        Only used when provisioning is `spot` or `spotFirst`.
    """)
    final Integer maxSpotAttempts

    @ConfigOption
    @Description("""
        Cost limit on the spot to on-demand fallback. With `spotFirst`, a task falls back to on-demand
        only while on-demand costs at most this multiple of the spot price. When not set, the
        scheduler's default for the cloud provider applies. Set to `0` to remove the limit, so tasks
        always fall back whatever the price. Only used when provisioning is `spotFirst`.
    """)
    final Double onDemandCostRatio

    @ConfigOption
    @Description("""
        The resource prediction model to use for estimating task resource requirements
        based on historical execution metrics. Supported values: `qr/v3` (quantile regression), `none`.
        When not set, no resource estimation is applied.
    """)
    final String predictionModel

    @ConfigOption
    @Description("""
        Maximum concurrent vCPUs a single user may consume across all of that user's runs on this
        compute environment (default: no limit). A task requesting more `cpus` than this cap fails
        instead of being queued.
    """)
    final Integer maxCpusPerUser

    /* required by config scope -- do not remove */
    SchedulingOpts() {}

    SchedulingOpts(Map opts) {
        this.provisioning = opts.provisioning as String
        this.maxSpotAttempts = opts.maxSpotAttempts as Integer
        this.onDemandCostRatio = opts.onDemandCostRatio as Double
        this.predictionModel = opts.predictionModel as String ?: null
        this.maxCpusPerUser = opts.maxCpusPerUser as Integer
        if( maxCpusPerUser != null && maxCpusPerUser <= 0 )
            throw new IllegalArgumentException("Invalid 'seqera.executor.scheduling.maxCpusPerUser' value '${maxCpusPerUser}' - expected a positive integer")
    }

    String getProvisioning() { provisioning }

    Integer getMaxSpotAttempts() { maxSpotAttempts }

    Double getOnDemandCostRatio() { onDemandCostRatio }

    String getPredictionModel() { predictionModel }

    Integer getMaxCpusPerUser() { maxCpusPerUser }
}
