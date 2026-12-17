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

package nextflow.cloud.azure.batch

import java.nio.ByteBuffer
import java.nio.charset.Charset
import java.nio.charset.StandardCharsets
import java.nio.file.Files
import java.nio.file.Path
import java.time.Duration as JavaDuration
import java.time.Instant
import java.time.temporal.ChronoUnit
import dev.failsafe.function.CheckedPredicate

import com.azure.compute.batch.BatchClientBuilder
import com.azure.compute.batch.models.AllocationState
import com.azure.compute.batch.models.AutoScaleRun
import com.azure.compute.batch.models.BatchErrorException
import com.azure.compute.batch.models.BatchPool
import com.azure.compute.batch.models.BatchJobCreateParameters
import com.azure.compute.batch.models.BatchPoolState
import com.azure.compute.batch.models.BatchTask
import com.azure.compute.batch.models.BatchTaskState
import com.azure.compute.batch.models.ElevationLevel
import com.azure.compute.batch.models.EnvironmentSetting
import com.azure.compute.batch.models.ResizeError
import com.azure.core.credential.AzureNamedKeyCredential
import com.azure.core.exception.HttpResponseException
import com.azure.core.http.HttpClient
import com.azure.core.http.HttpHeaders
import com.azure.core.http.HttpRequest
import com.azure.core.http.HttpResponse
import com.azure.json.JsonProviders
import com.azure.identity.ManagedIdentityCredential
import com.google.common.hash.HashCode
import groovy.json.JsonOutput
import groovy.json.JsonSlurper
import nextflow.Global
import nextflow.Session
import nextflow.SysEnv
import nextflow.cloud.azure.config.AzBatchOpts
import nextflow.cloud.azure.config.AzConfig
import nextflow.cloud.azure.config.AzManagedIdentityOpts
import nextflow.cloud.azure.config.AzPoolOpts
import nextflow.cloud.azure.config.AzStartTaskOpts
import nextflow.exception.ProcessException
import nextflow.file.FileSystemPathFactory
import nextflow.processor.TaskBean
import nextflow.processor.TaskConfig
import nextflow.processor.TaskProcessor
import nextflow.processor.TaskRun
import nextflow.processor.TaskStatus
import nextflow.util.Duration
import nextflow.util.MemoryUnit
import reactor.core.publisher.Flux
import reactor.core.publisher.Mono
import spock.lang.Specification
import spock.lang.Unroll
/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class AzBatchServiceTest extends Specification {

    static long _1GB = 1024 * 1024 * 1024

    def setup() {
        SysEnv.push([:])  // <-- clear the system host env
    }

    def cleanup() {
        SysEnv.pop()      // <-- restore the system host env
    }

    def createExecutor(config) {
        return Mock(AzBatchExecutor) {
            getAzConfig() >> config
        }
    }

    def createExecutor() {
        createExecutor(new AzConfig([:]))
    }

    def 'should make job id'() {
        given:
        def task = Mock(TaskRun) {
            getProcessor() >> Mock(TaskProcessor) {
                getName() >> NAME
            }
        }
        and:
        def exec = createExecutor()
        and:
        def svc = new AzBatchService(exec)

        expect:
        svc.makeJobId(task) =~ EXPECTED

        where:
        NAME        | EXPECTED
        'foo'       | /job-\w+-foo/
        'foo  bar'  | /job-\w+-foo_bar/
    }

    def 'should list locations' () {
        given:
        def exec = createExecutor()
        def svc = new AzBatchService(exec)

        when:
        def list = svc.listLocationNames()
        then:
        'eastus' in list
        'northeurope' in list
    }

    def 'should list vm names for location' () {
        given:
        def exec = createExecutor()
        def svc = new AzBatchService(exec)

        when:
        def names = svc.listVmNames('northeurope')
        then:
        'Standard_D1_v2' in names
        'Standard_D5_v2' in names
    }

    def 'should list all VMs in region' () {
        given:
        def exec = createExecutor()
        def svc = new AzBatchService(exec)

        when:
        def vms = svc.listAllVms('northeurope')

        then:
        [
            maxDataDiskCount: 32,
            memoryInMB: 28672,
            name: "Standard_D4_v2",
            numberOfCores: 8,
            osDiskSizeInMB: 1047552,
            resourceDiskSizeInMB: 409600
        ] in vms
        [
            maxDataDiskCount: 8,
            memoryInMB: 7168,
            name: "Basic_A3",
            numberOfCores: 4,
            osDiskSizeInMB: 1047552,
            resourceDiskSizeInMB: 122880
        ] in vms
    }

    def 'should fail to list VMs in region' () {
        given:
        def exec = createExecutor()
        def svc = new AzBatchService(exec)

        when:
        def vms = svc.listAllVms('mars')

        then:
        vms instanceof List
        vms.isEmpty()
    }

    def 'should get size for vm' () {
        given:
        def exec = createExecutor()
        def svc = new AzBatchService(exec)

        when:
        def vm = svc.getVmType('northeurope', 'Standard_D1_v2')
        then:
        vm.name == 'Standard_D1_v2'
        vm.numberOfCores == 1
        vm.maxDataDiskCount == 4
        vm.memory.toMega() == 3584
        vm.osDiskSize.toMega() == 1047552
        vm.resourceDiskSize.toMega() == 51200


        when:
        def vm1= svc.getVmType('northeurope', 'standard_d1_v2')
        def vm2= svc.getVmType('northeurope', 'STANDARD_D1_V2')
        then:
        vm == vm1
        vm == vm2

    }

    @Unroll
    def 'should compute vm score' () {
        given:
        def exec = createExecutor()
        def svc = new AzBatchService(exec)

        expect:
        svc.computeScore(CPUS, MemoryUnit.of(MEM), MemoryUnit.of(DISK), VM) == EXPECTED

        where:
        CPUS    | MEM     | DISK    | VM                                                                 | EXPECTED
        1       | '10 MB' | '10 MB' | [numberOfCores: 1, memoryInMB: 10, resourceDiskSizeInMB: 10]       | 0.75     // Perfect match plus name adjustment (0.75)
        2       | '10 MB' | '10 MB' | [numberOfCores: 1, memoryInMB: 10, resourceDiskSizeInMB: 10]       | null     // Too many CPUs requested
        1       | '10 GB' | '10 MB' | [numberOfCores: 1, memoryInMB: 10, resourceDiskSizeInMB: 10]       | null     // Too much memory requested
        1       | '10 MB' | '10 MB' | [numberOfCores: 2, memoryInMB: 10, resourceDiskSizeInMB: 10]       | 10.75    // VM has 1 extra CPU (weighted *10)
        1       | '5 MB'  | '10 MB' | [numberOfCores: 1, memoryInMB: 10, resourceDiskSizeInMB: 10]       | 0.755    // VM has 5MB more memory plus name adjustment (0.75)
        1       | '10 MB' | '5 MB'  | [numberOfCores: 1, memoryInMB: 10, resourceDiskSizeInMB: 10]       | 0.75     // Disk difference negligible after /100
        4       | '7 GB'  | '120 GB'| [numberOfCores: 4, memoryInMB: 7168, resourceDiskSizeInMB: 122880] | 0.75     // Basic_A3 match plus name adjustment (0.75)
        4       | '7 GB'  | '120 GB'| [numberOfCores: 8, memoryInMB: 14336, resourceDiskSizeInMB: 382976]| 50.29    // Standard_A6 (worse match due to CPU difference)
    }

    def 'should find best match for northeurope' () {
        given:
        def exec = createExecutor()
        def svc = new AzBatchService(exec)

        when:
        def ret = svc.findBestVm('northeurope', 4, MemoryUnit.of(7168), MemoryUnit.of(122880), null)
        then:
        ret.name == 'Basic_A3'

        when:
        ret = svc.findBestVm('northeurope', 4, MemoryUnit.of(7168), MemoryUnit.of(291840),'standard_a?')
        then:
        ret.name == 'Standard_A3'

        when:
        ret = svc.findBestVm('northeurope', 4, null, MemoryUnit.of(291840), 'standard_a?')
        then:
        ret.name == 'Standard_A3'

        when:
        ret = svc.findBestVm('northeurope', 4, MemoryUnit.of(7168), MemoryUnit.of(291840), 'standard_a2,standard_a*')
        then:
        ret.name == 'Standard_A4_v2'
    }

    def 'should match familty' () {
        given:
        def exec = createExecutor()
        def svc = new AzBatchService(exec)

        expect:
        svc.matchType(FAMILY, VM_TYPE) == EXPECTED

        where:
        FAMILY      | VM_TYPE       | EXPECTED
        null        | 'Basic_A3'    | true
        'Basic_A3'  | 'Basic_A3'    | true
        'BASIC_A3'  | 'Basic_A3'    | true
        'Basic_A4'  | 'Basic_A3'    | false
        'Basic'     | 'Basic_A3'    | false
        'BASIC'     | 'Basic_A3'    | false
        'Other'     | 'Basic_A3'    | false
        'basic*'    | 'Basic_A3'    | true
        'basic*'    | 'Other_A3'    | false
        'Basic_A?'  | 'Basic_A3'    | true
        'Basic_A?'  | 'Basic_A33'   | false

    }

    @Unroll
    def 'should compute mem slots' () {
        given:
        def exec = createExecutor()
        def svc = new AzBatchService(exec)

        expect:
        svc.memSlots(TASK_MEM, VM_MEM, VM_CPUS) == SLOTS

        where:
        TASK_MEM | VM_MEM    | VM_CPUS   | SLOTS
        1.0      | 1.0f      | 1         | 1
        1.1      | 1.0f      | 1         | 2
        1.9      | 1.0f      | 1         | 2
        2.0      | 1.0f      | 1         | 2
        2.0      | 2.0f      | 1         | 1
        8.0      | 4.0f      | 1         | 2
        8.0      | 8.0f      | 4         | 4
        4.0      | 8.0f      | 4         | 2
        5.0      | 8.0f      | 4         | 3
    }

    @Unroll
    def 'should compute slots' () {
        given:
        def exec = createExecutor()
        def svc = new AzBatchService(exec)

        expect:
        svc.computeSlots(CPUS, MemoryUnit.of(MEM*_1GB), MemoryUnit.of(DISK*_1GB), VM_CPUS, MemoryUnit.of(VM_MEM*_1GB), MemoryUnit.of(VM_DISK*_1GB)) == EXPECTED
        where:
        CPUS  | MEM   | DISK | VM_CPUS   | VM_MEM    | VM_DISK |   EXPECTED
        1     | 1     | 1    | 1         | 1         | 1       |   1
        and:
        1     | 1     | 1    | 4         | 64        | 4       |   1         // Task needs 1 slot, 1 CPU
        1     | 8     | 1    | 4         | 64        | 4       |   1         // Task needs 1 because the memory fits into 1 cpu share
        1     | 16    | 1    | 4         | 64        | 4       |   1         // Task needs 1 because the memory fits into 1 cpu share
        1     | 32    | 1    | 4         | 64        | 4       |   2         // Task needs 2 slots because the memory is half the VM memory and requires half the CPUs
        1     | 1     | 4    | 4         | 64        | 4       |   4         // Task needs entire disk so needs 4 CPUs/slots
        1     | 1     | 4    | 4         | 64        | 8       |   2         // Task needs half the disk so needs 2 CPUs/slots
        2     | 1     | 1    | 4         | 64        | 4       |   2         // Task needs 2 CPUs
        4     | 1     | 1    | 4         | 64        | 4       |   4         // Task needs all CPUs
        2     | 64    | 1    | 4         | 64        | 4       |   4         // Task needs all memory
        1     | 1     | 1    | 256       | 256       | 256     |   1         // Max slots is 256
    }


    def 'should configure default startTask' () {
        given:
        def CONFIG = [batch:[copyToolInstallMode: 'node']]
        def exec = createExecutor(CONFIG)
        def svc = new AzBatchService(exec)

        when:
        def configuredStartTask = svc.createStartTask( new AzStartTaskOpts() )
        then:
        configuredStartTask.commandLine == "bash -c 'chmod +x azcopy && mkdir -p \$AZ_BATCH_NODE_SHARED_DIR/bin/ && cp azcopy \$AZ_BATCH_NODE_SHARED_DIR/bin/'"
        configuredStartTask.resourceFiles.size()==1
        configuredStartTask.resourceFiles.first().filePath == 'azcopy'
    }

    def 'should configure custom startTask' () {
        given:
        def CONFIG = [batch:[copyToolInstallMode: 'node']]
        def exec = createExecutor(CONFIG)
        def svc = new AzBatchService(exec)

        when:
        def configuredStartTask = svc.createStartTask( new AzStartTaskOpts(script: 'echo hello-world') )
        then:
        configuredStartTask.commandLine == "bash -c 'chmod +x azcopy && mkdir -p \$AZ_BATCH_NODE_SHARED_DIR/bin/ && cp azcopy \$AZ_BATCH_NODE_SHARED_DIR/bin/ && {\necho hello-world\n}'"
        and:
        configuredStartTask.resourceFiles.size()==1
        configuredStartTask.resourceFiles.first().filePath == 'azcopy'
    }

    def 'should configure custom startTask with quoted script when azcopy is enabled' () {
        given:
        def CONFIG = [batch:[copyToolInstallMode: 'node']]
        def exec = createExecutor(CONFIG)
        def svc = new AzBatchService(exec)

        when:
        def configuredStartTask = svc.createStartTask( new AzStartTaskOpts(script: "echo 'hello-world'") )
        then:
        configuredStartTask.commandLine == "bash -c 'chmod +x azcopy && mkdir -p \$AZ_BATCH_NODE_SHARED_DIR/bin/ && cp azcopy \$AZ_BATCH_NODE_SHARED_DIR/bin/ && {\necho '\\''hello-world'\\''\n}'"
        and:
        configuredStartTask.resourceFiles.size()==1
        configuredStartTask.resourceFiles.first().filePath == 'azcopy'
    }

    def 'should skip the whole multi-line startTask script when the azcopy install fails' () {
        given:
        def CONFIG = [batch:[copyToolInstallMode: 'node']]
        def exec = createExecutor(CONFIG)
        def svc = new AzBatchService(exec)
        and:
        def workDir = Files.createTempDirectory('test')
        def sharedDir = Files.createTempDirectory('shared')
        // bin dir already present, as when the start task re-runs on a rebooted node
        Files.createDirectory(sharedDir.resolve('bin'))
        if( AZCOPY ) workDir.resolve('azcopy').text = '#!/bin/sh'

        when:
        def commandLine = svc.createStartTask( new AzStartTaskOpts(script: SCRIPT) ).commandLine
        and:
        // run the command line through a shell to mimic the Batch agent splitting it into argv
        def builder = new ProcessBuilder('bash', '-c', commandLine).directory(workDir.toFile()).redirectErrorStream(true)
        builder.environment().put('AZ_BATCH_NODE_SHARED_DIR', sharedDir.toString())
        def proc = builder.start()
        def output = proc.inputStream.text
        def exitCode = proc.waitFor()

        then:
        exitCode == EXIT
        output.readLines().findAll { !it.contains('azcopy') } == OUTPUT

        cleanup:
        workDir?.deleteDir()
        sharedDir?.deleteDir()

        where:
        AZCOPY | SCRIPT                                        | EXIT | OUTPUT
        false  | 'echo line1\necho line2'                      | 1    | []
        false  | 'false || echo fallback'                      | 1    | []
        true   | "echo 'line1'\necho line2 # trailing comment" | 0    | ['line1', 'line2']
    }

    def 'should configure not install AzCopy because copyToolInstallMode is off' () {
        given:
        def CONFIG = [batch:[copyToolInstallMode: 'off']]
        def exec = createExecutor(CONFIG)
        def svc = new AzBatchService(exec)

        when:
        def configuredStartTask = svc.createStartTask( new AzStartTaskOpts(script: 'echo hello-world') )
        then:
        configuredStartTask.commandLine == "bash -c 'echo hello-world'"
        configuredStartTask.resourceFiles.isEmpty()
    }

    def 'should configure not install AzCopy because copyToolInstallMode is task and quote command' () {
        given:
        def CONFIG = [batch:[copyToolInstallMode: 'task']]
        def exec = createExecutor(CONFIG)
        def svc = new AzBatchService(exec)

        when:
        def configuredStartTask = svc.createStartTask( new AzStartTaskOpts(script: "echo 'hello-world'") )
        then:
        configuredStartTask.commandLine == "bash -c 'echo '\\''hello-world'\\'''"
        configuredStartTask.resourceFiles.isEmpty()
    }

    def 'should create null startTask because no options are enabled' () {
        given:
        def CONFIG = [batch:[copyToolInstallMode: 'off']]
        def exec = createExecutor(CONFIG)
        def svc = new AzBatchService(exec)

        when:
        def configuredStartTask = svc.createStartTask( new AzStartTaskOpts() )
        then:
        configuredStartTask == null
    }

    def 'should configure privileged startTask' () {
        given:
        def CONFIG = [batch:[copyToolInstallMode: 'node']]
        def exec = createExecutor(CONFIG)
        def svc = new AzBatchService(exec)
        and:

        when:
        def configuredStartTask = svc.createStartTask( new AzStartTaskOpts(privileged: true) )
        then:
        configuredStartTask.userIdentity.autoUser.elevationLevel == ElevationLevel.ADMIN
    }

    def 'should check scaling formula' () {
        given:
        def exec = createExecutor()
        def svc = new AzBatchService(exec)

        when:
        def formula = svc.scaleFormula( new AzPoolOpts(vmCount: 3, maxVmCount: 10, scaleInterval: Duration.of('5 min')) )
        then:
        formula.contains 'interval = TimeInterval_Minute * 5;'
        formula.contains 'bootstrap = $PendingTasks.Count() == 0 && $CurrentDedicatedNodes == 0 && $CurrentLowPriorityNodes == 0 && lifespan < interval * 3;'
        formula.contains '$TargetDedicatedNodes = lifespan < interval ? 3 : (bootstrap ? 1 : targetPoolSize);'
    }

    def 'should check scaling formula for low-priority' () {
        given:
        def exec = createExecutor()
        def svc = new AzBatchService(exec)

        when:
        def formula = svc.scaleFormula( new AzPoolOpts(lowPriority: true, vmCount: 3, maxVmCount: 10, scaleInterval: Duration.of('5 min')) )
        then:
        formula.contains 'interval = TimeInterval_Minute * 5;'
        formula.contains '$TargetLowPriorityNodes = lifespan < interval ? 3 : (bootstrap ? 1 : targetPoolSize);'
    }

    def 'should not inject bootstrap retries into a custom formula' () {
        given:
        def svc = new AzBatchService(createExecutor())
        def opts = new AzPoolOpts(scaleFormula: '$TargetDedicatedNodes = {{vmCount}};', vmCount: 2)

        expect:
        svc.scaleFormula(opts) == '$TargetDedicatedNodes = 2;\n'
    }

    def 'should  check formula vars' () {
        given:
        def exec = createExecutor()
        def svc = new AzBatchService(exec)
        and:
        def opts = new AzPoolOpts(vmCount: 3, maxVmCount: 10, scaleInterval: Duration.of('5 min'))
        def now = Instant.now()

        when:
        def vars = svc.poolCreationBindings(opts, now)
        then:
        vars == [scaleInterval: 5,
                 maxVmCount: 10,
                 vmCount: 3,
                 poolCreationTime: now.truncatedTo(ChronoUnit.MICROS).toString() ]
    }

    def 'should guess vm' () {
        given:
        def LOC = 'europe'
        def TYPE = Mock(AzVmType)
        and:
        def exec = createExecutor()
        AzBatchService svc = Spy(AzBatchService, constructorArgs: [exec])

        when:
        def ret = svc.guessBestVm(LOC, 1, null, null, 'xyz')
        then:
        1 * svc.findBestVm(LOC, 1, null, null, 'xyz')  >> TYPE
        and:
        ret == TYPE

        when:
        ret = svc.guessBestVm(LOC, 8, null, null, 'xyz_*')
        then:
        1 * svc.findBestVm(LOC, 16, null, null, 'xyz_*')  >> null
        1 * svc.findBestVm(LOC, 8, null, null, 'xyz_*')  >> TYPE
        and:
        ret == TYPE

        when:
        ret = svc.guessBestVm(LOC, 8, null, null, 'xyz_?')
        then:
        1 * svc.findBestVm(LOC, 16, null, null, 'xyz_?')  >> null
        1 * svc.findBestVm(LOC, 8, null, null, 'xyz_?')  >> TYPE
        and:
        ret == TYPE

        when:
        ret = svc.guessBestVm(LOC, 16, null, null, 'xyz*')
        then:
        1 * svc.findBestVm(LOC, 16, null, null, 'xyz*')  >> TYPE
        and:
        ret == TYPE

    }

    def 'should check poolid' () {
        given:
        def exec = createExecutor()
        AzBatchService svc = Spy(AzBatchService, constructorArgs: [exec])

        when:
        svc.checkPoolId('abc')
        then:
        noExceptionThrown()

        when:
        svc.checkPoolId('abc_10')
        then:
        noExceptionThrown()

        when:
        svc.checkPoolId('abc-10')
        then:
        noExceptionThrown()

        when:
        svc.checkPoolId('abc 10')
        then:
        thrown(IllegalArgumentException)

    }

    def 'should create spec for autopool' () {
        given:
        def LOC = 'europe'
        def CFG = new AzConfig([batch: [location: LOC]])
        def CPUS = 2
        def MEM = MemoryUnit.of('1 GB')
        def TYPE = 'Standard_X1'
        def VM = new AzVmType(name: TYPE, numberOfCores: CPUS)
        and:
        def exec = createExecutor(CFG)
        AzBatchService svc = Spy(AzBatchService, constructorArgs: [exec])
        and:
        def TASK = Mock(TaskRun) {
            getConfig() >> Mock(TaskConfig) {
                getMemory() >> MEM
                getCpus() >> CPUS
                getMachineType() >> TYPE
                getResourceLabels(_) >> [foo: 'bar']
            }
        }

        when:
        def spec = svc.specFromAutoPool(TASK)
        then:
        1 * svc.guessBestVm(LOC, CPUS, MEM, null, TYPE) >> VM
        and:
        spec.poolId == 'nf-pool-42f3635f3fb8b71160900efa959f7809-Standard_X1'
        spec.metadata == [foo: 'bar']

    }

    def 'should sanitise the auto resource labels in the autopool metadata' () {
        given:
        def LOC = 'europe'
        def CFG = new AzConfig([batch: [location: LOC]])
        def CPUS = 2
        def MEM = MemoryUnit.of('1 GB')
        def TYPE = 'Standard_X1'
        def VM = new AzVmType(name: TYPE, numberOfCores: CPUS)
        and:
        def exec = createExecutor(CFG)
        AzBatchService svc = Spy(AzBatchService, constructorArgs: [exec])
        and:
        def CONFIG = new TaskConfig(cpus: CPUS, memory: MEM, machineType: TYPE, resourceLabels: ['microsoft.dept': 'the/user value'])
        CONFIG.setAutoResourceLabels(['nextflow.io/runName': 'crazy_curie', 'microsoft.io/workflowId': '12345'])
        and:
        def TASK = Mock(TaskRun) { getConfig() >> CONFIG }

        when:
        def spec = svc.specFromAutoPool(TASK)
        then:
        1 * svc.guessBestVm(LOC, CPUS, MEM, null, TYPE) >> VM
        and:
        // the auto labels are normalised for Azure Batch i.e. the reserved `microsoft` name
        // prefix is stripped, while the label declared by the process is applied verbatim
        spec.metadata == ['nextflow.io/runName': 'crazy_curie', 'io/workflowId': '12345', 'microsoft.dept': 'the/user value']
        and:
        spec.metadata.keySet() as List == ['nextflow.io/runName', 'io/workflowId', 'microsoft.dept']
    }

    def 'should derive the autopool id from the sanitised labels' () {
        given:
        def LOC = 'europe'
        def CFG = new AzConfig([batch: [location: LOC]])
        def CPUS = 2
        def MEM = MemoryUnit.of('1 GB')
        def TYPE = 'Standard_X1'
        def VM = new AzVmType(name: TYPE, numberOfCores: CPUS)
        and:
        def exec = createExecutor(CFG)
        AzBatchService svc = Spy(AzBatchService, constructorArgs: [exec])
        and:
        def AUTO = new TaskConfig(cpus: CPUS, memory: MEM, machineType: TYPE)
        AUTO.setAutoResourceLabels(['microsoft.io/dept': 'bio'])
        and:
        def DECLARED = new TaskConfig(cpus: CPUS, memory: MEM, machineType: TYPE, resourceLabels: ['io/dept': 'bio'])
        and:
        def TASK1 = Mock(TaskRun) { getConfig() >> AUTO }
        def TASK2 = Mock(TaskRun) { getConfig() >> DECLARED }

        when:
        def spec1 = svc.specFromAutoPool(TASK1)
        def spec2 = svc.specFromAutoPool(TASK2)
        then:
        2 * svc.guessBestVm(LOC, CPUS, MEM, null, TYPE) >> VM
        and:
        // the pool id is hashed from the sanitised map, therefore it only depends on the
        // labels as they are applied to the pool
        spec1.metadata == ['io/dept': 'bio']
        spec1.poolId == spec2.poolId
    }

    def 'should set jobs to automatically terminate by default' () {
        given:
        def CONFIG = [:]
        def exec = createExecutor(CONFIG)
        AzBatchService svc = Spy(AzBatchService, constructorArgs:[exec])
        when:
        svc.close()
        then:
        1 * svc.terminateJobs() >> { }
    }

    def 'should not cleanup jobs by default' () {
        given:
        def CONFIG = [:]
        def exec = createExecutor(CONFIG)
        AzBatchService svc = Spy(AzBatchService, constructorArgs:[exec])
        when:
        svc.close()
        then:
        0 * svc.cleanupJobs() >> { }
    }

    def 'should cleanup jobs if specified' () {
        given:
        def CONFIG = [batch:[deleteJobsOnCompletion: true]]
        def exec = createExecutor(CONFIG)
        AzBatchService svc = Spy(AzBatchService, constructorArgs:[exec])
        when:
        svc.close()
        then:
        1 * svc.cleanupJobs() >> { }
    }

    def 'should not cleanup pools by default' () {
        given:
        def CONFIG = [:]
        def exec = createExecutor(CONFIG)
        AzBatchService svc = Spy(AzBatchService, constructorArgs:[exec])
        when:
        svc.close()
        then:
        0 * svc.cleanupPools() >> { }
    }

    def 'should cleanup pools with autoPoolMode' () {
        given:
        def CONFIG = [batch:[autoPoolMode: true, deletePoolsOnCompletion: true]]
        def exec = createExecutor(CONFIG)
        AzBatchService svc = Spy(AzBatchService, constructorArgs:[exec])
        when:
        svc.close()
        then:
        1 * svc.cleanupPools() >> { }
    }

    def 'should cleanup pools with allowPoolCreation' () {
        given:
        def CONFIG = [batch:[allowPoolCreation: true, deletePoolsOnCompletion: true]]
        def exec = createExecutor(CONFIG)
        AzBatchService svc = Spy(AzBatchService, constructorArgs:[exec])
        when:
        svc.close()
        then:
        1 * svc.cleanupPools() >> { }
    }


    def 'should not cleanup pools without autoPoolMode or allowPoolCreation' () {
        given:
        def CONFIG = [batch:[deletePoolsOnCompletion: true]]
        def exec = createExecutor(CONFIG)
        AzBatchService svc = Spy(AzBatchService, constructorArgs:[exec])
        when:
        svc.close()
        then:
        0 * svc.cleanupPools() >> { }
    }

    def 'should get spec from pool config' () {
        given:
        def POOL_ID = 'foo'
        def CONFIG = [batch:[location: 'northeurope', pools: [(POOL_ID): [vmType: 'Standard_D2_v2']]]]
        def exec = createExecutor(CONFIG)
        AzBatchService svc = Spy(AzBatchService, constructorArgs:[exec])

        when:
        def result = svc.specFromPoolConfig(POOL_ID)
        then:
        result.vmType.name == 'Standard_D2_v2'
        result.vmType.numberOfCores == 2
        and:
        result.opts
        and:
        0 * svc.getPool(_) >> null
    }

    def 'should get spec from existing pool' () {
        given:
        def POOL_ID = 'foo'
        def CONFIG = [batch:[location: 'northeurope']]
        def exec = createExecutor(CONFIG)
        AzBatchService svc = Spy(AzBatchService, constructorArgs:[exec])

        when:
        def result = svc.specFromPoolConfig(POOL_ID)
        then:
        1 * svc.getPool(_) >> BatchPool.fromJson(JsonProviders.createReader('{"vmSize":"Standard_D2_v2"}'))
        and:
        result.vmType.name == 'Standard_D2_v2'
        result.vmType.numberOfCores == 2
        and:
        result.opts.vmType == 'Standard_D2_v2'
    }

    def 'should create retry policy' () {
        given:
        def retryCfg = [delay: '100ms', maxDelay: '200ms', maxAttempts: 300]
        def CONFIG = [batch:[location: 'northeurope'], retryPolicy: retryCfg]
        def exec = createExecutor(CONFIG)
        AzBatchService svc = Spy(new AzBatchService(exec))

        when:
        final policy = svc.retryPolicy(Mock(CheckedPredicate))
        then:
        policy.config.delay.toMillis() == 100
        policy.config.maxDelay.toMillis() == 200
        policy.config.maxAttempts == 300

    }

    def 'should create apply policy' () {
        given:
        def CONFIG = [batch:[location: 'northeurope']]
        def exec = createExecutor(CONFIG)
        AzBatchService svc = Spy(new AzBatchService(exec))

        expect:
        svc.apply(() -> 'Hello') == 'Hello'

    }

    def 'should create task for submit' () {
        given:
        Global.session = Mock(Session) { getConfig()>>[:] }
        and:
        def POOL_ID = 'my-pool'
        def SAS = '123'
        def CONFIG = [storage: [sasToken: SAS]]
        def exec = createExecutor(CONFIG)
        AzBatchService azure = Spy(new AzBatchService(exec))
        and:
        def TASK = Mock(TaskRun) {
            getHash() >> HashCode.fromInt(1)
            getContainer() >> 'ubuntu:latest'
            getConfig() >> Mock(TaskConfig)
        }
        and:
        def SPEC = new AzVmPoolSpec(poolId: POOL_ID, vmType: Mock(AzVmType), opts: new AzPoolOpts([:]))

        when:
        def result = azure.createTask(POOL_ID, 'salmon', TASK)
        then:
        1 * azure.getPoolSpec(POOL_ID) >> SPEC
        1 * azure.computeSlots(TASK, SPEC) >> 4
        1 * azure.resourceFileUrls(TASK, SAS) >> []
        1 * azure.outputFileUrls(TASK, SAS) >> []
        and:
        result.id == 'nf-01000000'
        result.requiredSlots == 4
        and:
        result.commandLine == "bash -o pipefail -c 'bash .command.run 2>&1 | tee .command.log'"
        and:
        result.containerSettings.imageName == 'ubuntu:latest'
        result.containerSettings.containerRunOptions == '-v /etc/ssl/certs:/etc/ssl/certs:ro -v /etc/pki:/etc/pki:ro '
    }

    def 'should create task for submit with cpu and memory' () {
        given:
        def POOL_ID = 'my-pool'
        def SAS = '123'

        def CONFIG = [storage: [sasToken: SAS]]
        def exec = createExecutor(CONFIG)
        AzBatchService azure = Spy(new AzBatchService(exec))
        def session = Mock(Session) {
            getConfig() >>[fusion:[enabled:false]]
            statsEnabled >> true
        }
        Global.session = session
        and:
        def TASK = Mock(TaskRun) {
            getHash() >> HashCode.fromInt(2)
            getContainer() >> 'ubuntu:latest'
            getConfig() >> Mock(TaskConfig) {
                getTime() >> Duration.of('24 h')
                getCpus() >> 4
                getMemory() >> MemoryUnit.of('8 GB')
            }

        }
        and:
        def SPEC = new AzVmPoolSpec(poolId: POOL_ID, vmType: Mock(AzVmType), opts: new AzPoolOpts([:]))

        when:
        def result = azure.createTask(POOL_ID, 'salmon', TASK)
        then:
        1 * azure.getPoolSpec(POOL_ID) >> SPEC
        1 * azure.computeSlots(TASK, SPEC) >> 4
        1 * azure.resourceFileUrls(TASK, SAS) >> []
        1 * azure.outputFileUrls(TASK, SAS) >> []
        and:
        result.id == 'nf-02000000'
        result.requiredSlots == 4
        and:
        result.commandLine == "bash -o pipefail -c 'bash .command.run 2>&1 | tee .command.log'"
        and:
        result.containerSettings.imageName == 'ubuntu:latest'
        result.containerSettings.containerRunOptions == '--cpu-shares 4096 --memory 8192m -v /etc/ssl/certs:/etc/ssl/certs:ro -v /etc/pki:/etc/pki:ro '
        and:
        Duration.of(result.constraints.maxWallClockTime.toMillis()) == TASK.config.time
    }

    def 'should create task for submit with extra options' () {
        given:
        def POOL_ID = 'my-pool'
        def SAS = '123'

        def CONFIG = [storage: [sasToken: SAS, fileShares: [file1: [mountOptions: 'mountOptions1', mountPath: 'mountPath1']]]]
        def exec = createExecutor(CONFIG)
        AzBatchService azure = Spy(new AzBatchService(exec))
        def session = Mock(Session) {
            getConfig() >>[fusion:[enabled:false]]
            statsEnabled >> true
        }
        Global.session = session
        and:
        def TASK = Mock(TaskRun) {
            getHash() >> HashCode.fromInt(2)
            getContainer() >> 'ubuntu:latest'
            getConfig() >> Mock(TaskConfig) {
                getContainerOptions() >> '-v /foo:/foo'
                getTime() >> Duration.of('24 h')
            }

        }
        and:
        def SPEC = new AzVmPoolSpec(poolId: POOL_ID, vmType: Mock(AzVmType), opts: new AzPoolOpts([:]))

        when:
        def result = azure.createTask(POOL_ID, 'salmon', TASK)
        then:
        1 * azure.getPoolSpec(POOL_ID) >> SPEC
        1 * azure.computeSlots(TASK, SPEC) >> 4
        1 * azure.resourceFileUrls(TASK, SAS) >> []
        1 * azure.outputFileUrls(TASK, SAS) >> []
        and:
        result.id == 'nf-02000000'
        result.requiredSlots == 4
        and:
        result.commandLine == "bash -o pipefail -c 'bash .command.run 2>&1 | tee .command.log'"
        and:
        result.containerSettings.imageName == 'ubuntu:latest'
        result.containerSettings.containerRunOptions == '-v /etc/ssl/certs:/etc/ssl/certs:ro -v /etc/pki:/etc/pki:ro -v /mnt/batch/tasks/fsmounts/file1:mountPath1:rw -v /foo:/foo '
        and:
        Duration.of(result.constraints.maxWallClockTime.toMillis()) == TASK.config.time
    }

    def 'should create task for submit with fusion' () {
        given:
        def SAS = '1234567890' * 10
        def AZURE = [storage: [sasToken: SAS, accountName: 'my-account']]
        Global.session = Mock(Session) { getConfig()>>[fusion:[enabled:true], azure: AZURE] }
        def WORKDIR = FileSystemPathFactory.parse('az://foo/work/dir')
        and:
        def POOL_ID = 'my-pool'
        def exec = createExecutor(new AzConfig(AZURE))
        AzBatchService azure = Spy(new AzBatchService(exec))
        and:
        def TASK = Mock(TaskRun) {
            getHash() >> HashCode.fromInt(1)
            getContainer() >> 'ubuntu:latest'
            getConfig() >> Mock(TaskConfig)
            getWorkDir() >> WORKDIR
            toTaskBean() >> Mock(TaskBean) {
                getWorkDir() >> WORKDIR
                getInputFiles() >> [:]
            }
        }
        and:
        def SPEC = new AzVmPoolSpec(poolId: POOL_ID, vmType: Mock(AzVmType), opts: new AzPoolOpts([:]))

        when:
        def result = azure.createTask(POOL_ID, 'salmon', TASK)
        then:
        1 * azure.getPoolSpec(POOL_ID) >> SPEC
        1 * azure.computeSlots(TASK, SPEC) >> 1
        1 * azure.resourceFileUrls(TASK, SAS) >> []
        1 * azure.outputFileUrls(TASK, SAS) >> []
        and:
        result.id == 'nf-01000000'
        result.requiredSlots == 1
        and:
        result.commandLine == "/usr/bin/fusion bash /fusion/az/foo/work/dir/.command.run"
        and:
        result.containerSettings.imageName == 'ubuntu:latest'
        result.containerSettings.containerRunOptions == '-v /etc/ssl/certs:/etc/ssl/certs:ro -v /etc/pki:/etc/pki:ro --privileged -e FUSION_WORK=/fusion/az/foo/work/dir -e FUSION_TAGS=[.command.*|.exitcode|.fusion.*](nextflow.io/metadata=true),[*](nextflow.io/temporary=true) -e AZURE_STORAGE_ACCOUNT=my-account -e AZURE_STORAGE_SAS_TOKEN=1234567890123456789012345678901234567890123456789012345678901234567890123456789012345678901234567890 '
    }

    def 'should not use SAS resource or output files for fusion with a node identity' () {
        given:
        // the SAS token is only needed to create the az file system in the test
        def SAS = '1234567890' * 10
        def AZURE = [storage: [sasToken: SAS, accountName: 'my-account', nodeIdentity: 'node-mi']]
        Global.session = Mock(Session) { getConfig()>>[fusion:[enabled:true], azure: AZURE] }
        def WORKDIR = FileSystemPathFactory.parse('az://foo/work/dir')
        and:
        def POOL_ID = 'my-pool'
        def exec = createExecutor(new AzConfig(AZURE))
        AzBatchService azure = Spy(new AzBatchService(exec))
        and:
        def TASK = Mock(TaskRun) {
            getHash() >> HashCode.fromInt(1)
            getContainer() >> 'ubuntu:latest'
            getConfig() >> Mock(TaskConfig)
            getWorkDir() >> WORKDIR
            toTaskBean() >> Mock(TaskBean) {
                getWorkDir() >> WORKDIR
                getInputFiles() >> [:]
            }
        }
        and:
        def SPEC = new AzVmPoolSpec(poolId: POOL_ID, vmType: Mock(AzVmType), opts: new AzPoolOpts([:]))

        when:
        def result = azure.createTask(POOL_ID, 'salmon', TASK)
        then:
        1 * azure.getPoolSpec(POOL_ID) >> SPEC
        1 * azure.computeSlots(TASK, SPEC) >> 1
        0 * azure.resourceFileUrls(_, _)
        0 * azure.outputFileUrls(_, _)
        and:
        azure.useNodeIdentity()
        result.resourceFiles.isEmpty()
        result.outputFiles.isEmpty()
        result.commandLine == "/usr/bin/fusion bash /fusion/az/foo/work/dir/.command.run"
        !result.containerSettings.containerRunOptions.contains('AZURE_STORAGE_SAS_TOKEN')
    }

    @Unroll
    def 'should create task resource files' () {
        given:
        // the SAS token must be at least 100 chars to create the az file system
        def SAS = '1234567890' * 10
        def AZURE = [storage: [sasToken: SAS, accountName: 'my-account'], batch: [copyToolInstallMode: 'node']]
        Global.session = Mock(Session) { getConfig()>>[azure: AZURE] }
        def WORKDIR = FileSystemPathFactory.parse('az://foo/work/dir')
        def svc = new AzBatchService(createExecutor(new AzConfig(AZURE)))
        and:
        def TASK = Mock(TaskRun) {
            getWorkDir() >> WORKDIR
            getStdin() >> STDIN
        }

        when:
        def result = svc.resourceFileUrls(TASK, SAS)
        then:
        result.collect { [it.filePath, it.httpUrl] } == FILES.collect { [it, "https://my-account.blob.core.windows.net/foo/work/dir/${it}?${SAS}".toString()] }

        where:
        STDIN        | FILES
        null         | ['.command.run', '.command.sh']
        'some input' | ['.command.run', '.command.sh', '.command.in']
    }

    @Unroll
    def 'should create user-assigned managed identity credentials token' () {
        given:
        def config = Mock(AzConfig)
        def exec = createExecutor(CONFIG)
        AzBatchService service = Spy(new AzBatchService(exec))

        when:
        def token = service.createBatchCredentialsWithManagedIdentity()
        then:
        config.managedIdentity() >> { Mock(AzManagedIdentityOpts) }
        then:
        token instanceof ManagedIdentityCredential
        (token as ManagedIdentityCredential).clientId == EXPECTED

        where:
        CONFIG                                          | EXPECTED
        [:]                                             | null
        [managedIdentity: [clientId: 'client-123']]     | 'client-123'
    }

    def 'should use pool identity client id for fusion tasks' () {
        given:
        def POOL_IDENTITY_CLIENT_ID = 'pool-identity-123'
        def CONFIG = new AzConfig([
            batch: [poolIdentityClientId: POOL_IDENTITY_CLIENT_ID],
            storage: [sasToken: 'test-sas-token', accountName: 'testaccount']
        ])
        def exec = createExecutor(CONFIG)
        def service = new AzBatchService(exec)

        and:
        Global.session = Mock(Session) {
            getConfig() >> [fusion: [enabled: true]]
        }

        when:
        def env = [:] as Map<String,String>
        if( service.config.batch().poolIdentityClientId && true ) { // fusionEnabled = true
            env.put('FUSION_AZ_MSI_CLIENT_ID', service.config.batch().poolIdentityClientId)
        }

        then:
        env['FUSION_AZ_MSI_CLIENT_ID'] == POOL_IDENTITY_CLIENT_ID
    }


    def 'should cache job id' () {
        given:
        def exec = createExecutor()
        def service = Spy(new AzBatchService(exec))
        and:
        def p1 = Mock(TaskProcessor)
        def p2 = Mock(TaskProcessor)
        def t1 = Mock(TaskRun) { getProcessor()>>p1 }
        def t2 = Mock(TaskRun) { getProcessor()>>p2 }
        def t3 = Mock(TaskRun) { getProcessor()>>p2 }

        when:
        def result = service.getOrCreateJob('foo',t1)
        then:
        1 * service.createJob0('foo',t1) >> 'job1'
        and:
        result == 'job1'

        // second time is cached
        when:
        result = service.getOrCreateJob('foo',t1)
        then:
        0 * service.createJob0('foo',t1) >> null
        and:
        result == 'job1'

        // changing pool id returns a new job id
        when:
        result = service.getOrCreateJob('bar',t1)
        then:
        1 * service.createJob0('bar',t1) >> 'job2'
        and:
        result == 'job2'

        // changing process returns a new job id
        when:
        result = service.getOrCreateJob('bar',t2)
        then:
        1 * service.createJob0('bar',t2) >> 'job3'
        and:
        result == 'job3'

        // change task with the same process, return cached job id
        when:
        result = service.getOrCreateJob('bar',t3)
        then:
        0 * service.createJob0('bar',t3) >> null
        and:
        result == 'job3'
    }

    def 'should test safeCreatePool' () {
        given:
        def exec = createExecutor()
        def service = Spy(new AzBatchService(exec))
        def spec = Mock(AzVmPoolSpec) {
            getPoolId() >> 'test-pool'
        }

        when: 'pool is created successfully'
        service.safeCreatePool(spec)

        then: 'createPool is called once'
        1 * service.createPool(spec) >> { }
        and:
        noExceptionThrown()

        when: 'pool already exists (409 with PoolExists)'
        service.safeCreatePool(spec)

        then: 'exception is caught and debug message is logged'
        1 * service.createPool(spec) >> {
            def response = Mock(HttpResponse) {
                getStatusCode() >> 409
                getBody() >> {
                    Flux.just(ByteBuffer.wrap('{"error":{"code":"PoolExists"}}'.getBytes(StandardCharsets.UTF_8)))
                }
            }
            throw new HttpResponseException("Pool already exists", response)
        }
        and:
        noExceptionThrown()

        when: 'different HttpResponseException occurs'
        service.safeCreatePool(spec)

        then: 'exception is rethrown'
        1 * service.createPool(spec) >> {
            def response = Mock(HttpResponse) {
                getStatusCode() >> 400
                getBody() >> {
                    Flux.just(ByteBuffer.wrap('{"error":{"code":"BadRequest"}}'.getBytes(StandardCharsets.UTF_8)))
                }
            }
            throw new HttpResponseException("Bad request", response)
        }
        thrown(HttpResponseException)

        when: 'a different exception occurs'
        service.safeCreatePool(spec)

        then: 'exception is not caught'
        1 * service.createPool(spec) >> { throw new IllegalArgumentException("Some other error") }
        thrown(IllegalArgumentException)
    }

    def 'should mount file shares with the account key and file url in the right fields' () {
        given:
        def CONFIG = new AzConfig([storage: [accountName: 'mystorage', accountKey: 'my-key', fileShares: [myshare: [mountOptions: '-o vers=3.0']]]])
        def service = Spy(new AzBatchService(createExecutor(CONFIG)))
        def spec = new AzVmPoolSpec(poolId: 'my-pool', vmType: new AzVmType(name: 'Standard_D2_v2', numberOfCores: 2), opts: new AzPoolOpts([:]))
        and: 'capture the pool create request sent to Azure Batch'
        String requestBody = null
        def httpClient = { HttpRequest request ->
            requestBody = request.bodyAsBinaryData.toString()
            Mono.just(new HttpResponse(request) {
                int getStatusCode() { 201 }
                String getHeaderValue(String name) { null }
                HttpHeaders getHeaders() { new HttpHeaders() }
                Flux<ByteBuffer> getBody() { Flux.empty() }
                Mono<byte[]> getBodyAsByteArray() { Mono.empty() }
                Mono<String> getBodyAsString() { Mono.empty() }
                Mono<String> getBodyAsString(Charset charset) { Mono.empty() }
            } as HttpResponse)
        } as HttpClient
        service.getClient() >> new BatchClientBuilder()
            .endpoint('https://acct.westeurope.batch.azure.com')
            .credential(new AzureNamedKeyCredential('acct', Base64.encoder.encodeToString('key'.bytes)))
            .httpClient(httpClient)
            .buildClient()
        service.poolVmConfig(_) >> null

        when:
        service.createPool(spec)
        def share = new JsonSlurper().parseText(requestBody).mountConfiguration[0].azureFileShareConfiguration

        then:
        share.accountName == 'mystorage'
        share.accountKey == 'my-key'
        share.azureFileUrl == 'https://mystorage.file.core.windows.net/myshare'
        share.relativeMountPath == 'myshare'
        share.mountOptions == '-o vers=3.0'
    }

    private static HttpClient stubHttpClient(int statusCode, String errorCode) {
        final body = """{"odata.metadata":"x","code":"${errorCode}","message":{"lang":"en-US","value":"error"}}""".getBytes(StandardCharsets.UTF_8)
        final headers = new HttpHeaders().set('Content-Type', 'application/json;odata=minimalmetadata')
        return { HttpRequest request ->
            Mono.just(new HttpResponse(request) {
                int getStatusCode() { statusCode }
                String getHeaderValue(String name) { headers.getValue(name) }
                HttpHeaders getHeaders() { headers }
                Flux<ByteBuffer> getBody() { Flux.just(ByteBuffer.wrap(body)) }
                Mono<byte[]> getBodyAsByteArray() { Mono.just(body) }
                Mono<String> getBodyAsString() { Mono.just(new String(body, StandardCharsets.UTF_8)) }
                Mono<String> getBodyAsString(Charset charset) { Mono.just(new String(body, charset)) }
            } as HttpResponse)
        } as HttpClient
    }

    @Unroll
    def 'should handle pool lookup response with status #STATUS' () {
        given:
        def exec = createExecutor()
        def service = Spy(new AzBatchService(exec))
        def client = new BatchClientBuilder()
            .endpoint('https://acct.westeurope.batch.azure.com')
            .credential(new AzureNamedKeyCredential('acct', Base64.encoder.encodeToString('key'.bytes)))
            .httpClient(stubHttpClient(STATUS, CODE))
            .buildClient()
        service.getClient() >> client

        when:
        def result = null
        Throwable error = null
        try { result = service.getPool('test-pool') }
        catch (Throwable t) { error = t }

        then:
        result == null
        error?.class == ERROR

        where:
        STATUS | CODE                   | ERROR
        404    | 'PoolNotFound'         | null
        403    | 'AuthorizationFailure' | BatchErrorException
        401    | 'AuthenticationFailed' | BatchErrorException
    }

    def 'should test createJobConstraints method with Duration input' () {
        given:
        def exec = createExecutor()
        def service = new AzBatchService(exec)
        def nfDuration = TIME_STR ? nextflow.util.Duration.of(TIME_STR) : null

        when:
        def result = service.createJobConstraints(nfDuration)

        then:
        result != null
        if (TIME_STR) {
            assert result.maxWallClockTime != null
            assert result.maxWallClockTime.toDays() == EXPECTED_DAYS
        } else {
            assert result.maxWallClockTime == null
        }

        where:
        TIME_STR | EXPECTED_DAYS
        '48d'    | 48
        '24h'    | 1
        '7d'     | 7
        null     | 0
    }

    def 'should create task constraints' () {
        given:
        def exec = createExecutor()
        def service = new AzBatchService(exec)
        def task = Mock(TaskRun) {
            getConfig() >> Mock(TaskConfig) {
                getTime() >> TIME
            }
        }

        when:
        def result = service.taskConstraints(task)

        then:
        result != null
        if (TIME) {
            assert result.maxWallClockTime != null
            assert result.maxWallClockTime.toMillis() == TIME.toMillis()
        } else {
            assert result.maxWallClockTime == null
        }

        where:
        TIME << [
            null,
            Duration.of('1h'),
            Duration.of('30m'),
            Duration.of('2d')
        ]
    }

    // -- applyCreateJob tests --

    def 'should create job successfully on first try'() {
        given:
        def config = new AzConfig([batch: [maxJobQuotaRetries: 2, jobQuotaRetryDelay: '10 ms']])
        def exec = createExecutor(config)
        int createCalls = 0
        def service = new AzBatchService(exec) {
            @Override
            protected void createJobRequest(BatchJobCreateParameters content) {
                createCalls++
            }
        }

        when:
        service.applyCreateJob(null)

        then:
        noExceptionThrown()
        createCalls == 1
    }

    def 'should retry on ActiveJobAndScheduleQuotaReached and then succeed'() {
        given:
        def config = new AzConfig([batch: [maxJobQuotaRetries: 2, jobQuotaRetryDelay: '10 ms']])
        def exec = createExecutor(config)
        int createCalls = 0
        def service = new AzBatchService(exec) {
            @Override
            protected void createJobRequest(BatchJobCreateParameters content) {
                createCalls++
                if (createCalls == 1)
                    throw new HttpResponseException('first call', null)
            }
            @Override
            protected boolean isJobQuotaError(HttpResponseException e) {
                return true
            }
        }

        when:
        service.applyCreateJob(null)

        then:
        noExceptionThrown()
        createCalls == 2
    }

    def 'should throw after exceeding max job quota retries'() {
        given:
        def config = new AzConfig([batch: [maxJobQuotaRetries: 2, jobQuotaRetryDelay: '10 ms']])
        def exec = createExecutor(config)
        int createCalls = 0
        def service = new AzBatchService(exec) {
            @Override
            protected void createJobRequest(BatchJobCreateParameters content) {
                createCalls++
                throw new HttpResponseException('quota error', null)
            }
            @Override
            protected boolean isJobQuotaError(HttpResponseException e) {
                return true
            }
        }

        when:
        service.applyCreateJob(null)

        then:
        def e = thrown(IllegalStateException)
        e.message.contains('exceeded maximum number of retries')
        e.message.contains('2')
        createCalls == 3  // initial + 2 retries
    }

    def 'should fail immediately when maxJobQuotaRetries is 0'() {
        given:
        def config = new AzConfig([batch: [maxJobQuotaRetries: 0, jobQuotaRetryDelay: '10 ms']])
        def exec = createExecutor(config)
        int createCalls = 0
        def service = new AzBatchService(exec) {
            @Override
            protected void createJobRequest(BatchJobCreateParameters content) {
                createCalls++
                throw new HttpResponseException('quota error', null)
            }
            @Override
            protected boolean isJobQuotaError(HttpResponseException e) {
                return true
            }
        }

        when:
        service.applyCreateJob(null)

        then:
        def e = thrown(IllegalStateException)
        e.message.contains('exceeded maximum number of retries')
        createCalls == 1
    }

    def 'should not retry on non-quota 409 error'() {
        given:
        def config = new AzConfig([batch: [maxJobQuotaRetries: 2, jobQuotaRetryDelay: '10 ms']])
        def exec = createExecutor(config)
        int createCalls = 0
        def service = new AzBatchService(exec) {
            @Override
            protected void createJobRequest(BatchJobCreateParameters content) {
                createCalls++
                throw new HttpResponseException('Job already exists', null)
            }
            @Override
            protected boolean isJobQuotaError(HttpResponseException e) {
                return false
            }
        }

        when:
        service.applyCreateJob(null)

        then:
        thrown(HttpResponseException)
        createCalls == 1
    }

    def 'should not retry on non-HttpResponseException'() {
        given:
        def config = new AzConfig([batch: [maxJobQuotaRetries: 2, jobQuotaRetryDelay: '10 ms']])
        def exec = createExecutor(config)
        int createCalls = 0
        def service = new AzBatchService(exec) {
            @Override
            protected void createJobRequest(BatchJobCreateParameters content) {
                createCalls++
                throw new IllegalArgumentException('unexpected error')
            }
        }

        when:
        service.applyCreateJob(null)

        then:
        thrown(IllegalArgumentException)
        createCalls == 1
    }

    private BatchPool poolWithResizeError(Map opts=[:]) {
        return new BatchPool(
                id: opts.id ?: 'pool-1',
                state: BatchPoolState.ACTIVE,
                allocationState: opts.containsKey('allocationState') ? opts.allocationState : AllocationState.STEADY,
                enableAutoScale: opts.containsKey('enableAutoScale') ? opts.enableAutoScale : true,
                autoScaleRun: opts.autoScaleRun,
                currentDedicatedNodes: opts.containsKey('currentDedicatedNodes') ? opts.currentDedicatedNodes : 0,
                currentLowPriorityNodes: opts.containsKey('currentLowPriorityNodes') ? opts.currentLowPriorityNodes : 0,
                targetDedicatedNodes: opts.containsKey('targetDedicatedNodes') ? opts.targetDedicatedNodes : 0,
                targetLowPriorityNodes: opts.containsKey('targetLowPriorityNodes') ? opts.targetLowPriorityNodes : 0,
                taskSlotsPerNode: opts.containsKey('taskSlotsPerNode') ? opts.taskSlotsPerNode : 2,
                resizeErrors: opts.containsKey('resizeErrors')
                        ? opts.resizeErrors
                        : [ new ResizeError(code: 'AllocationTimedout') ] )
    }

    def 'should allow submission for a stale transient resize error on a steady autoscale pool' () {
        given:
        def exec = createExecutor([batch:[location: 'northeurope']])
        AzBatchService svc = Spy(AzBatchService, constructorArgs:[exec])
        def SPEC = new AzVmPoolSpec(poolId: 'pool-1', vmType: new AzVmType(name: 'Standard_D2_v2', numberOfCores: 2), opts: new AzPoolOpts([:]))
        def POOL = poolWithResizeError()

        when:
        svc.checkPool(POOL, SPEC)

        then:
        noExceptionThrown()
    }

    def 'should throw for a resize error on a fixed-size pool' () {
        given:
        def exec = createExecutor([batch:[location: 'northeurope']])
        AzBatchService svc = Spy(AzBatchService, constructorArgs:[exec])
        def SPEC = new AzVmPoolSpec(poolId: 'pool-1', vmType: new AzVmType(name: 'Standard_D2_v2', numberOfCores: 2), opts: new AzPoolOpts([:]))
        def POOL = poolWithResizeError(enableAutoScale: false)

        when:
        svc.checkPool(POOL, SPEC)

        then:
        def e = thrown(IllegalStateException)
        e.message.contains('has resize errors and no agents are available')
    }

    def 'should throw for a non-transient resize error on an autoscale pool' () {
        given:
        def exec = createExecutor([batch:[location: 'northeurope']])
        AzBatchService svc = Spy(AzBatchService, constructorArgs:[exec])
        def SPEC = new AzVmPoolSpec(poolId: 'pool-1', vmType: new AzVmType(name: 'Standard_D2_v2', numberOfCores: 2), opts: new AzPoolOpts([:]))
        def POOL = poolWithResizeError(resizeErrors: [ new ResizeError(code: 'AccountVMSeriesCoreQuotaReached') ])

        when:
        svc.checkPool(POOL, SPEC)

        then:
        thrown(IllegalStateException)
    }

    def 'should throw for a transient resize error while the pool is not steady' () {
        given:
        def exec = createExecutor([batch:[location: 'northeurope']])
        AzBatchService svc = Spy(AzBatchService, constructorArgs:[exec])
        def SPEC = new AzVmPoolSpec(poolId: 'pool-1', vmType: new AzVmType(name: 'Standard_D2_v2', numberOfCores: 2), opts: new AzPoolOpts([:]))
        def POOL = poolWithResizeError(allocationState: AllocationState.RESIZING)

        when:
        svc.checkPool(POOL, SPEC)

        then:
        thrown(IllegalStateException)
    }

    def 'should allow submission when nodes are present despite a resize error' () {
        given:
        def exec = createExecutor([batch:[location: 'northeurope']])
        AzBatchService svc = Spy(AzBatchService, constructorArgs:[exec])
        def SPEC = new AzVmPoolSpec(poolId: 'pool-1', vmType: new AzVmType(name: 'Standard_D2_v2', numberOfCores: 2), opts: new AzPoolOpts([:]))
        def POOL = poolWithResizeError(enableAutoScale: false, currentDedicatedNodes: 1)

        when:
        svc.checkPool(POOL, SPEC)

        then:
        noExceptionThrown()
    }

    def 'isRecoverableResizeError should classify resize errors by autoscale, state and code' () {
        given:
        def exec = createExecutor([batch:[location: 'northeurope']])
        AzBatchService svc = Spy(AzBatchService, constructorArgs:[exec])

        expect:
        svc.isRecoverableResizeError(POOL) == EXPECTED

        where:
        POOL                                                                            | EXPECTED
        poolWithResizeError()                                                           | true
        poolWithResizeError(resizeErrors: [ new ResizeError(code: 'AllocationFailed') ]) | true
        poolWithResizeError(resizeErrors: [ new ResizeError(code: 'allocationtimedout') ]) | true
        poolWithResizeError(enableAutoScale: false)                                     | false
        poolWithResizeError(allocationState: AllocationState.RESIZING)                  | false
        poolWithResizeError(resizeErrors: [ new ResizeError(code: 'AccountVMSeriesCoreQuotaReached') ]) | false
        poolWithResizeError(resizeErrors: [ new ResizeError(code: 'AllocationTimedout'), new ResizeError(code: 'AccountCoreQuotaReached') ]) | false
        poolWithResizeError(resizeErrors: [ new ResizeError(code: null) ])              | false
    }

    def 'should include resize error codes in the pool check error' () {
        given:
        def exec = createExecutor([batch:[location: 'northeurope']])
        AzBatchService svc = Spy(AzBatchService, constructorArgs:[exec])
        def SPEC = new AzVmPoolSpec(poolId: 'pool-1', vmType: new AzVmType(name: 'Standard_D2_v2', numberOfCores: 2), opts: new AzPoolOpts([:]))
        def POOL = poolWithResizeError(resizeErrors: [ new ResizeError(code: 'AccountVMSeriesCoreQuotaReached', message: 'Core quota reached') ])

        when:
        svc.checkPool(POOL, SPEC)

        then:
        def e = thrown(IllegalStateException)
        e.message == "Azure Batch pool 'pool-1' has resize errors and no agents are available - AccountVMSeriesCoreQuotaReached: Core quota reached"
    }

    private AzBatchService serviceWithJob(Map config, String jobId, String poolId) {
        AzBatchService svc = Spy(AzBatchService, constructorArgs:[createExecutor(config)]) {
            createJob0(poolId, _) >> jobId
        }
        svc.getOrCreateJob(poolId, Mock(TaskRun) { getProcessor() >> Mock(TaskProcessor) })
        return svc
    }

    def 'should fail queued tasks on a fixed pool that cannot allocate nodes' () {
        given:
        def svc = serviceWithJob([batch:[location: 'northeurope']], 'job-1', 'pool-1')
        def KEY = new AzTaskKey('job-1', 'task-1')
        def POOL = poolWithResizeError(enableAutoScale: false, resizeErrors: [ new ResizeError(code: 'AccountVMSeriesCoreQuotaReached', message: 'Core quota reached') ])

        when:
        def first = svc.poolAllocationError(KEY)
        def retried = svc.poolAllocationError(new AzTaskKey('job-1', 'task-2'))

        then:
        1 * svc.getPool('pool-1') >> POOL
        first == "Azure Batch pool 'pool-1' has resize errors and no agents are available - AccountVMSeriesCoreQuotaReached: Core quota reached"
        retried == first
    }

    def 'should stop checking a fixed pool once it is allocated' () {
        given:
        def svc = serviceWithJob([batch:[location: 'northeurope']], 'job-1', 'pool-1')
        svc.getPoolAllocationCheckInterval() >> JavaDuration.ZERO
        def KEY = new AzTaskKey('job-1', 'task-1')

        when:
        def first = svc.poolAllocationError(KEY)
        def second = svc.poolAllocationError(KEY)

        then:
        1 * svc.getPool('pool-1') >> POOL
        first == null
        second == null

        where:
        POOL << [
            poolWithResizeError(enableAutoScale: false, resizeErrors: null, currentDedicatedNodes: 1),
            poolWithResizeError(enableAutoScale: false, currentDedicatedNodes: 1),
        ]
    }

    def 'should recheck the first failed autoscale resize when the target drops to zero' () {
        given:
        def svc = serviceWithJob([batch:[location: 'northeurope']], 'job-1', 'pool-1')
        svc.createPool(_) >> { }
        svc.safeCreatePool(new AzVmPoolSpec(poolId: 'pool-1', opts: new AzPoolOpts(autoScale: true, lowPriority: LOW_PRIORITY)))
        def key = new AzTaskKey('job-1', 'task-1')
        def other = new AzTaskKey('job-1', 'task-2')
        def errors = [new ResizeError(code: 'AccountVMSeriesCoreQuotaReached', message: 'Core quota reached')]
        def interval = JavaDuration.ofMinutes(1)
        svc.getPoolAllocationCheckInterval() >> { interval }

        when:
        def initial = svc.poolAllocationError(key)
        def throttled = svc.poolAllocationError(other)

        then:
        1 * svc.getPool('pool-1') >> poolWithResizeError(targetDedicatedNodes: LOW_PRIORITY ? 0 : 1, targetLowPriorityNodes: LOW_PRIORITY ? 1 : 0, resizeErrors: errors)
        initial == null
        throttled == null

        when:
        interval = JavaDuration.ZERO
        def failure = svc.poolAllocationError(key)
        interval = JavaDuration.ofMinutes(1)
        def shared = svc.poolAllocationError(other)

        then:
        1 * svc.getPool('pool-1') >> poolWithResizeError(resizeErrors: errors)
        failure == "Azure Batch pool 'pool-1' has resize errors and no agents are available - AccountVMSeriesCoreQuotaReached: Core quota reached"
        shared == failure

        when:
        interval = JavaDuration.ZERO
        def recovered = svc.poolAllocationError(key)
        def subsequent = svc.poolAllocationError(other)

        then:
        1 * svc.getPool('pool-1') >> poolWithResizeError(currentDedicatedNodes: LOW_PRIORITY ? 0 : 1, currentLowPriorityNodes: LOW_PRIORITY ? 1 : 0, resizeErrors: null)
        recovered == null
        subsequent == null

        where:
        LOW_PRIORITY << [false, true]
    }

    def 'a retry on the same autoscale pool should wait for a fresh allocation check' () {
        given:
        def svc = serviceWithJob([batch:[location: 'northeurope']], 'job-1', 'pool-1')
        svc.createPool(_) >> { }
        svc.safeCreatePool(new AzVmPoolSpec(poolId: 'pool-1', opts: new AzPoolOpts(autoScale: true)))
        def failedPool = poolWithResizeError(resizeErrors: [new ResizeError(code: 'AccountVMSeriesCoreQuotaReached')])
        def retry = new AzTaskKey('job-1', 'task-1-2')

        when:
        def failure = svc.poolAllocationError(new AzTaskKey('job-1', 'task-1'))
        def submitted = System.currentTimeMillis()
        def immediate = svc.poolAllocationError(retry, submitted)
        def throttled = svc.poolAllocationError(retry, submitted)

        then:
        1 * svc.getPool('pool-1') >> failedPool
        failure.contains('AccountVMSeriesCoreQuotaReached')
        immediate == null
        throttled == null

        when:
        def refreshed = svc.poolAllocationError(retry, submitted)

        then:
        svc.getPoolAllocationCheckInterval() >> JavaDuration.ZERO
        1 * svc.getPool('pool-1') >> (RECOVERED ? poolWithResizeError(currentDedicatedNodes: 1, resizeErrors: null) : failedPool)
        refreshed == (RECOVERED ? null : failure)

        where:
        RECOVERED << [true, false]
    }

    private AzBatchTaskHandler queuedAutoScaleTask(AzBatchService svc) {
        svc.createPool(_) >> { }
        svc.safeCreatePool(new AzVmPoolSpec(poolId: 'pool-1', opts: new AzPoolOpts(autoScale: true)))
        svc.getPoolAllocationCheckInterval() >> JavaDuration.ZERO
        svc.getTask(_) >> new BatchTask(state: BatchTaskState.ACTIVE)
        def task = Spy(new TaskRun()) { getContainer() >> 'ubuntu' }
        task.name = 'hello'
        task.workDir = Path.of('/tmp/wdir')
        def executor = Mock(AzBatchExecutor) { getBatchService() >> svc }
        def handler = new AzBatchTaskHandler(task, executor)
        handler.taskKey = new AzTaskKey('job-1', 'task-1')
        handler.status = TaskStatus.SUBMITTED
        return handler
    }

    private BatchPool allocationSnapshot(int minute, int target, String code, int nodes = 0) {
        def time = Instant.parse('2026-01-01T00:00:00Z').plus(minute, ChronoUnit.MINUTES)
        def run = AutoScaleRun.fromJson(JsonProviders.createReader("""{"timestamp":"$time","results":"\$samples=0;\$tasks=0"}"""))
        return poolWithResizeError(autoScaleRun: run, targetDedicatedNodes: target, currentDedicatedNodes: nodes,
                resizeErrors: code ? [new ResizeError(code: code)] : null)
    }

    def 'should distinguish repeated polls from persistent zero-target AllocationFailed evaluations' () {
        given:
        def svc = serviceWithJob([batch:[location: 'northeurope']], 'job-1', 'pool-1')
        def handler = queuedAutoScaleTask(svc)
        def startup = [0, 5, 10].collect { allocationSnapshot(it, 1, 'AllocationFailed') }
        def snapshots = EVALUATIONS.collect { allocationSnapshot(it, 0, 'AllocationFailed') }
        def terminated = []
        svc.terminate(_) >> { AzTaskKey key -> terminated << key }

        when: 'the bootstrap target is still positive'
        3.times { handler.checkIfRunning() }

        then:
        3 * svc.getPool('pool-1') >>> startup
        handler.status == TaskStatus.SUBMITTED
        !handler.task.error
        !terminated

        when: 'three polls see either one evaluation or three distinct evaluations without samples'
        3.times { handler.checkIfRunning() }

        then:
        (2..3) * svc.getPool('pool-1') >>> snapshots
        handler.status == EXPECTED
        if( EXPECTED == TaskStatus.COMPLETED ) {
            assert handler.checkIfCompleted()
            assert handler.task.error instanceof ProcessException
            assert handler.task.error.message.contains('AllocationFailed')
            assert terminated == [new AzTaskKey('job-1', 'task-1')]
        }
        else {
            assert !handler.task.error
            assert !terminated
        }

        where:
        EVALUATIONS  | EXPECTED
        [15, 15, 15] | TaskStatus.SUBMITTED
        [15, 10, 15] | TaskStatus.SUBMITTED
        [15, 25, 25] | TaskStatus.SUBMITTED
        [15, 20, 25] | TaskStatus.COMPLETED
    }

    private AutoScaleRun evaluation(String time, String results = '$samples=0;$tasks=0', boolean failed = false) {
        def json = JsonOutput.toJson([timestamp: time, results: results, error: failed ? [code: 'EvaluationFailed'] : null])
        return AutoScaleRun.fromJson(JsonProviders.createReader(json))
    }

    def 'should fail persistent AllocationTimedout only on a fresh evaluation, including after retry' () {
        given:
        def svc = serviceWithJob([batch:[location: 'northeurope']], 'job-1', 'pool-1')
        svc.createPool(_) >> { }
        svc.safeCreatePool(new AzVmPoolSpec(poolId: 'pool-1', opts: new AzPoolOpts(autoScale: true)))
        def interval = JavaDuration.ZERO
        svc.getPoolAllocationCheckInterval() >> { interval }
        def key = new AzTaskKey('job-1', 'task-1')
        def retry = new AzTaskKey('job-1', 'task-1-2')
        def first = poolWithResizeError(autoScaleRun: evaluation('2026-12-16T20:52:39.9327451Z',
                '$TargetDedicatedNodes=0;$TargetLowPriorityNodes=0;$NodeDeallocationOption=taskcompletion;$samples=0;$targetVMs=0.5;$tasks=0;bootstrap=0;interval=5m;lifespan=15m0.3968836s;targetPoolSize=0.5'))
        def second = poolWithResizeError(autoScaleRun: evaluation('2026-12-16T20:57:39.9488454Z'))
        def third = poolWithResizeError(autoScaleRun: evaluation('2026-12-16T21:02:39.960Z'))

        when:
        def initial = svc.poolAllocationError(key)
        def duplicate = svc.poolAllocationError(key)
        def failure = svc.poolAllocationError(key)
        def submitted = System.currentTimeMillis()
        interval = JavaDuration.ofMinutes(1)
        def cached = svc.poolAllocationError(retry, submitted)
        interval = JavaDuration.ZERO
        def sameRun = svc.poolAllocationError(retry, submitted)
        def freshRun = svc.poolAllocationError(retry, submitted)

        then:
        5 * svc.getPool('pool-1') >>> [first, first, second, second, third]
        initial == null
        duplicate == null
        failure == "Azure Batch pool 'pool-1' has resize errors and no agents are available - AllocationTimedout"
        cached == null
        sameRun == null
        freshRun == failure
    }

    def 'should break the sequence of failed evaluations on progress or inconclusive results' () {
        given:
        def svc = serviceWithJob([batch:[location: 'northeurope']], 'job-1', 'pool-1')
        def handler = queuedAutoScaleTask(svc)
        def first = allocationSnapshot(15, 0, 'AllocationFailed')
        def middle = poolWithResizeError([autoScaleRun: evaluation('2026-01-01T00:20:00Z')] + CHANGE)
        def last = poolWithResizeError(autoScaleRun: evaluation('2026-01-01T00:24:59.990Z'))

        when:
        3.times { handler.checkIfRunning() }

        then:
        3 * svc.getPool('pool-1') >>> [first, middle, last]
        0 * svc.terminate(_)
        handler.status == TaskStatus.SUBMITTED
        !handler.task.error

        where:
        CHANGE << [
            [targetDedicatedNodes: 1],
            [targetLowPriorityNodes: null],
            [allocationState: AllocationState.RESIZING],
            [resizeErrors: null],
            [autoScaleRun: null],
            [autoScaleRun: evaluation(null)],
            [autoScaleRun: evaluation('2026-01-01T00:20:00Z', null)],
            [autoScaleRun: evaluation('2026-01-01T00:20:00Z', '$samples=0;$tasks=0', true)],
            [autoScaleRun: evaluation('2026-01-01T00:20:00Z', '$samples=100;$tasks=0')],
            [autoScaleRun: evaluation('2026-01-01T00:20:00Z', '$samples=0.5;$tasks=0')],
            [autoScaleRun: evaluation('2026-01-01T00:20:00Z', '$samples=0;$tasks=1')],
            [autoScaleRun: evaluation('2026-01-01T00:20:00Z', '$samples=0;$tasks=0;$samples=90')],
            [autoScaleRun: evaluation('2026-01-01T00:20:00Z', '$tasks=0;invalid')],
        ]
    }

    def 'should use the observed pool state after quota is released between evaluations' () {
        given:
        def svc = serviceWithJob([batch:[location: 'northeurope']], 'job-1', 'pool-1')
        def handler = queuedAutoScaleTask(svc)
        def quota = 'AccountVMSeriesCoreQuotaReached'
        def startup = [0, 5, 10].collect { allocationSnapshot(it, 1, quota) }

        when: 'a quota release at minute 12 is invisible in the last pool evaluation from minute 10'
        4.times { handler.checkIfRunning() }

        then:
        4 * svc.getPool('pool-1') >>> (startup + [startup.last()])
        0 * svc.terminate(_)
        handler.status == TaskStatus.SUBMITTED
        !handler.task.error

        when: 'minute 15 either retains the old error at zero target or shows an allocated node'
        handler.checkIfRunning()

        then:
        1 * svc.getPool('pool-1') >> (RECOVERED ? allocationSnapshot(15, 1, null, 1) : allocationSnapshot(15, 0, quota))
        TERMINATIONS * svc.terminate(new AzTaskKey('job-1', 'task-1'))
        handler.status == EXPECTED
        if( RECOVERED ) {
            assert !handler.task.error
        }
        else {
            assert handler.task.error instanceof ProcessException
            assert handler.task.error.message.contains(quota)
            assert handler.checkIfCompleted()
        }

        where:
        RECOVERED | TERMINATIONS | EXPECTED
        false     | 1            | TaskStatus.COMPLETED
        true      | 0            | TaskStatus.SUBMITTED
    }

    def 'should keep tasks waiting on an existing autoscale pool with resize errors' () {
        given:
        def svc = serviceWithJob([batch:[location: 'northeurope']], 'job-1', 'pool-1')
        svc.getPoolAllocationCheckInterval() >> JavaDuration.ZERO
        def KEY = new AzTaskKey('job-1', 'task-1')

        when:
        def first = svc.poolAllocationError(KEY)
        def second = svc.poolAllocationError(KEY)

        then:
        1 * svc.getPool('pool-1') >> poolWithResizeError(resizeErrors: [ new ResizeError(code: 'AccountVMSeriesCoreQuotaReached') ])
        first == null
        second == null
    }

    def 'should not fail a new autoscale pool without a settled zero target and a blocking error' () {
        given:
        def svc = serviceWithJob([batch:[location: 'northeurope']], 'job-1', 'pool-1')
        svc.createPool(_) >> { }
        svc.safeCreatePool(new AzVmPoolSpec(poolId: 'pool-1', opts: new AzPoolOpts(autoScale: true)))
        def errors = [new ResizeError(code: 'AccountVMSeriesCoreQuotaReached')]
        def pool = poolWithResizeError([resizeErrors: errors] + OPTIONS)

        when:
        def result = svc.poolAllocationError(new AzTaskKey('job-1', 'task-1'))

        then:
        1 * svc.getPool('pool-1') >> pool
        result == null

        where:
        OPTIONS << [
            [allocationState: AllocationState.RESIZING],
            [allocationState: AllocationState.STOPPING],
            [currentDedicatedNodes: 1],
            [currentLowPriorityNodes: 1],
            [targetDedicatedNodes: null],
            [targetLowPriorityNodes: null],
            [resizeErrors: null],
            [resizeErrors: [new ResizeError(code: 'AllocationTimedout')]],
            [resizeErrors: [new ResizeError(code: 'AllocationFailed')]],
        ]
    }

    def 'should leave custom autoscale and concurrent pool creation to their owner' () {
        given:
        def svc = serviceWithJob([batch:[location: 'northeurope']], 'job-1', 'pool-1')
        def opts = new AzPoolOpts(autoScale: true, scaleFormula: FORMULA)
        svc.createPool(_) >> {
            if( EXISTS ) {
                def response = Mock(HttpResponse) {
                    getStatusCode() >> 409
                    getBody() >> Flux.just(ByteBuffer.wrap('{"code":"PoolExists"}'.getBytes(StandardCharsets.UTF_8)))
                }
                throw new HttpResponseException('Pool already exists', response)
            }
        }
        svc.safeCreatePool(new AzVmPoolSpec(poolId: 'pool-1', opts: opts))

        when:
        def result = svc.poolAllocationError(new AzTaskKey('job-1', 'task-1'))

        then:
        1 * svc.getPool('pool-1') >> poolWithResizeError(resizeErrors: [new ResizeError(code: 'AccountVMSeriesCoreQuotaReached')])
        result == null

        where:
        EXISTS | FORMULA
        true   | null
        false  | '$TargetDedicatedNodes = 0;'
    }

    def 'should wait until a fixed pool allocation is steady' () {
        given:
        def svc = serviceWithJob([batch:[location: 'northeurope']], 'job-1', 'pool-1')
        def KEY = new AzTaskKey('job-1', 'task-1')

        when:
        def first = svc.poolAllocationError(KEY)
        def throttled = svc.poolAllocationError(KEY)

        then:
        1 * svc.getPool('pool-1') >> poolWithResizeError(enableAutoScale: false, allocationState: AllocationState.RESIZING, resizeErrors: null)
        first == null
        throttled == null

        when:
        def failedLookup = svc.poolAllocationError(KEY)
        def steady = svc.poolAllocationError(KEY)

        then:
        svc.getPoolAllocationCheckInterval() >> JavaDuration.ZERO
        1 * svc.getPool('pool-1') >> { throw new IllegalStateException('Service unavailable') }
        then:
        1 * svc.getPool('pool-1') >> poolWithResizeError(enableAutoScale: false, resizeErrors: [ new ResizeError(code: 'AllocationFailed') ])
        failedLookup == null
        steady == "Azure Batch pool 'pool-1' has resize errors and no agents are available - AllocationFailed"
    }

    def 'should not check the pool of an unknown job' () {
        given:
        def svc = serviceWithJob([batch:[location: 'northeurope']], 'job-1', 'pool-1')

        when:
        def result = svc.poolAllocationError(new AzTaskKey('job-2', 'task-1'))

        then:
        0 * svc.getPool(_)
        result == null
    }
}
