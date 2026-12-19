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
import nextflow.platform.AutoLabels
import nextflow.script.dsl.Description
import nextflow.util.Duration

/**
 * Configuration for the Seqera executor.
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Description("""
    The `seqera.executor` scope provides configuration for the Seqera compute executor.
""")
@CompileStatic
class ExecutorOpts implements ConfigScope {

    final RetryOpts retryPolicy

    @Description("""
        HTTP client settings for requests to the Seqera scheduler service.
    """)
    final HttpClientOpts httpClient

    @ConfigOption
    @Description("""
        The Seqera scheduler service endpoint URL.
    """)
    final String endpoint

    @Deprecated
    @ConfigOption
    @Description("""
        DEPRECATED: use `seqera.executor.backend.type` instead.

        The compute backend provider: `aws`, `gcp`, `azure` or `local`.
        When specified, used together with region to select the matching compute environment.
    """)
    final String provider

    @ConfigOption
    @Description("""
        Deprecated: ignored. The scheduler runs tasks on VMs only; the backend is selected by `provider`.
    """)
    final String strategy

    @Deprecated
    @ConfigOption
    @Description("""
        DEPRECATED: use `seqera.executor.backend.region` instead.

        The AWS region for task execution (default: `eu-central-1`).
    """)
    final String region

    @Deprecated
    @ConfigOption(types=[String])
    @Description("""
        DEPRECATED: use `seqera.executor.backend.additionalRegions` instead.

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
        The EC2 key pair name for SSH access to instances.
    """)
    final String keyPairName

    @ConfigOption
    @Description("""
        The interval for batching task submissions (default: `5 sec`).
    """)
    final Duration batchFlushInterval

    @Deprecated
    @Description("""
        DEPRECATED: use the `seqera.executor.machine` and `seqera.executor.scheduling` scopes instead.
    """)
    final MachineRequirementOpts machineRequirement

    @Deprecated
    @ConfigOption
    @Description("""
        DEPRECATED: use `tower.autoLabels` instead. This option is honoured for backward
        compatibility and takes precedence over `tower.autoLabels` when specified, including
        when set to `false`.

        Automatically attach workflow metadata labels (with the `nextflow.io/` and
        `seqera.io/platform/` prefixes) to the compute resources. Accepts:
          - `true`: include all available metadata labels
          - `false` (default): disable
          - a list or comma-separated string of short names: e.g.
            `['runName', 'projectName']` or `'runName,projectName'`
        Valid names: `projectName`, `userName`, `runName`, `sessionId`, `resume`,
        `revision`, `commitId`, `repository`, `manifestName`, `runtimeVersion`,
        `workflowId`, `workspaceId`, `computeEnvId`.
    """)
    final Set<String> autoLabels

    @Deprecated
    @ConfigOption
    @Description("""
        DEPRECATED: use `seqera.executor.scheduling.predictionModel` instead.

        The resource prediction model to use for estimating task resource requirements
        based on historical execution metrics. Supported values: `qr/v3` (quantile regression), `none`.
        When not set, no resource estimation is applied.
    """)
    final String predictionModel

    @Deprecated
    @Description("""
        DEPRECATED: use the `seqera.executor.scheduling` scope instead.
    """)
    final SchedulingRequirementOpts schedulingRequirement

    @Description("""
        Where the run executes: backend type, region, compute environment and additional regions.
    """)
    final BackendOpts backend

    @Description("""
        The machines the run's tasks execute on: machine types and disk.
    """)
    final MachineOpts machine

    @Description("""
        How machines are provisioned and how task resources are estimated.
    """)
    final SchedulingOpts scheduling

    @Description("""
        How the run's tasks get the Fusion client.
    """)
    final FusionOpts fusion

    @Description("""
        Interactive access to the run's tasks.
    """)
    final AccessOpts access

    @ConfigOption
    @Description("""
        Custom environment variables to apply to all tasks submitted by the Seqera executor.
        These are merged with the Fusion environment variables, with Fusion variables taking precedence.
    """)
    final Map<String, String> taskEnvironment

    @Deprecated
    @ConfigOption
    @Description("""
        DEPRECATED: use `seqera.executor.backend.config` instead.

        Backend-specific provider configuration merged into the compute cluster's backend
        properties (for cluster isolation). When omitted, the backend falls back to its
        environment variable configuration.
    """)
    final Map<String, String> providerConfig

    @Deprecated
    @ConfigOption
    @Description("""
        DEPRECATED: use `seqera.executor.backend.computeEnvId` instead.

        The Seqera Platform compute environment ID. When specified, the scheduler resolves
        the compute environment directly by this ID instead of listing all workspace CEs.
        Used as a fallback when the workflow launch does not include a CE reference.
    """)
    final String computeEnvId

    @Deprecated
    @ConfigOption
    @Description("""
        DEPRECATED: use `seqera.executor.access.shell` instead.

        Enable on-demand interactive shell access (e.g. SSH) to this run's task containers
        (VM and local backends). When `true`, a running task can be reached with
        `sched task ssh <task-id>` (or a plain `ssh <task-id>@<scheduler>`), and the
        connection survives task completion. Default: `false`.
    """)
    final boolean shellEnabled

    @Deprecated
    @ConfigOption
    @Description("""
        DEPRECATED: use `seqera.executor.fusion.mode` instead.

        *Experimental: may change in a future release.*

        How the task containers get the Fusion client. Supported values:
          - `wave` (default): Wave adds the Fusion layer to the task container
          - `native`: the compute hosts provide the Fusion client; Wave is optional
    """)
    final String fusionMode

    /* required by config scope -- do not remove */

    ExecutorOpts() {}

    ExecutorOpts(Map config) {
        // the deprecated v1a1-style names are moved to the scopes that replace them
        final opts = LegacyOptions.normalize(config)
        this.retryPolicy = new RetryOpts(opts.retryPolicy as Map ?: Map.of())
        this.httpClient = new HttpClientOpts(opts.httpClient as Map ?: Map.of())
        this.endpoint = opts.endpoint as String
        if (!endpoint)
            throw new IllegalArgumentException("Missing Seqera endpoint - make sure to specify 'seqera.executor.endpoint' settings")

        this.strategy = opts.strategy as String
        this.keyPairName = opts.keyPairName as String
        this.batchFlushInterval = opts.batchFlushInterval
            ? Duration.of(opts.batchFlushInterval as String)
            : Duration.of('5 sec')
        // note the labels are resolved session-wide by `Session#getAutoResourceLabels` -- parsing
        // them here still validates the setting and rejects an unknown name at config load time
        this.autoLabels = AutoLabels.parse(opts.get('autoLabels'), 'seqera.executor.autoLabels')
        // custom task environment variables
        this.taskEnvironment = opts.taskEnvironment as Map<String, String>
        this.backend = new BackendOpts(opts.backend as Map ?: Map.of())
        this.machine = new MachineOpts(opts.machine as Map ?: Map.of())
        this.scheduling = new SchedulingOpts(opts.scheduling as Map ?: Map.of())
        this.fusion = new FusionOpts(opts.fusion as Map ?: Map.of())
        this.access = new AccessOpts(opts.access as Map ?: Map.of())
    }

    RetryOpts retryOpts() {
        this.retryPolicy
    }

    HttpClientOpts httpOpts() {
        this.httpClient
    }

    String getEndpoint() {
        return endpoint
    }

    String getStrategy() {
        return strategy
    }

    String getKeyPairName() {
        return keyPairName
    }

    Duration getBatchFlushInterval() {
        return batchFlushInterval
    }

    Set<String> getAutoLabels() {
        return autoLabels
    }

    Map<String, String> getTaskEnvironment() {
        return taskEnvironment
    }

    BackendOpts getBackend() {
        return backend
    }

    MachineOpts getMachine() {
        return machine
    }

    SchedulingOpts getScheduling() {
        return scheduling
    }

    FusionOpts getFusion() {
        return fusion
    }

    AccessOpts getAccess() {
        return access
    }
}
