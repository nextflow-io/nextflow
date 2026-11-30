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

package nextflow.cli.module

import io.seqera.npr.client.RegistryClient
import io.seqera.npr.client.RegistryException
import io.seqera.npr.api.schema.v1.Module
import io.seqera.npr.api.schema.v1.ModuleRelease
import nextflow.cli.Launcher
import nextflow.exception.AbortOperationException
import nextflow.module.ModuleChecksum
import nextflow.module.ModuleInfo
import nextflow.module.ModuleSpec
import nextflow.module.ModuleStorage
import org.apache.commons.compress.archivers.tar.TarArchiveEntry
import org.apache.commons.compress.archivers.tar.TarArchiveOutputStream
import org.junit.Rule
import spock.lang.Specification
import spock.lang.TempDir
import test.OutputCapture

import java.nio.file.Files
import java.nio.file.Path
import java.util.zip.GZIPOutputStream

/**
 * Tests for CmdModuleInstall command
 *
 * @author Jorge Ejarque <jorge.ejarque@seqera.io>
 */
class CmdModuleInstallTest extends Specification {

    @Rule
    OutputCapture capture = new OutputCapture()

    @TempDir
    Path tempDir

    def 'should install module with latest version'() {
        given:
        def cmd = new CmdModuleInstall()
        cmd.launcher = Mock(Launcher) {
            getOptions() >> null
        }
        cmd.args = ['nf-core/fastqc']
        cmd.root = tempDir

        and:
        // Create mock module package
        def modulePackage = createModulePackage('nf-core', 'fastqc', '1.0.0')

        // Mock registry client
        def mockClient = Mock(RegistryClient)
        mockClient.getModule('nf-core/fastqc') >> new Module(
            name: 'nf-core/fastqc',
            latest: new ModuleRelease(version: '1.0.0')
        )
        mockClient.downloadModuleRelease('nf-core/fastqc', '1.0.0', _) >> { String name, String version, Path dest ->
            Files.write(dest, modulePackage)
            return dest
        }
        cmd.client = mockClient

        when:
        cmd.run()
        def output = capture.toString()

        then:
        output.contains('Installing')
        output.contains('nf-core/fastqc')
        output.contains('1.0.0')

        and:
        def moduleDir = tempDir.resolve('modules/nf-core/fastqc')
        Files.exists(moduleDir)
        Files.exists(moduleDir.resolve('main.nf'))
        Files.exists(moduleDir.resolve(ModuleStorage.MODULE_MANIFEST_FILE))
        Files.exists(moduleDir.resolve(ModuleInfo.MODULE_INFO_FILE))
    }

    def 'should reject -update-deps combined with -force'() {
        given:
        def cmd = new CmdModuleInstall()
        cmd.args = ['nf-core/fastqc']
        cmd.root = tempDir
        cmd.updateDeps = true
        cmd.force = true

        when:
        cmd.run()

        then:
        def e = thrown(AbortOperationException)
        e.message.contains('cannot be used together')
    }

    def 'should ignore -update-deps and install normally when the module is not installed'() {
        given:
        def cmd = new CmdModuleInstall()
        cmd.launcher = Mock(Launcher) {
            getOptions() >> null
        }
        cmd.args = ['nf-core/fastqc']
        cmd.root = tempDir
        cmd.updateDeps = true

        and:
        def modulePackage = createModulePackage('nf-core', 'fastqc', '1.0.0')
        def mockClient = Mock(RegistryClient)
        mockClient.getModule('nf-core/fastqc') >> new Module(
            name: 'nf-core/fastqc',
            latest: new ModuleRelease(version: '1.0.0')
        )
        mockClient.downloadModuleRelease('nf-core/fastqc', '1.0.0', _) >> { String name, String version, Path dest ->
            Files.write(dest, modulePackage)
            return dest
        }
        cmd.client = mockClient

        when:
        cmd.run()

        then: 'a normal install happens (the flag is a no-op for a not-yet-installed module)'
        Files.exists(tempDir.resolve('modules/nf-core/fastqc/main.nf'))
    }

    def 'should install module with specific version'() {
        given:
        def cmd = new CmdModuleInstall()
        cmd.launcher = Mock(Launcher) {
            getOptions() >> null
        }
        cmd.args = ['nf-core/fastqc']
        cmd.version = '2.0.0'
        cmd.root = tempDir

        and:
        def modulePackage = createModulePackage('nf-core', 'fastqc', '2.0.0')

        def mockClient = Mock(RegistryClient)
        mockClient.downloadModuleRelease(_, _, _) >> { String name, String version, Path dest ->
            Files.write(dest, modulePackage)
            return 'http://registry.com'
        }
        cmd.client = mockClient

        when:
        cmd.run()
        def output = capture.toString()

        then:
        output.contains('Installing')
        output.contains('nf-core/fastqc')
        output.contains('2.0.0')
        def moduleDir = tempDir.resolve('modules/nf-core/fastqc')
        Files.exists(moduleDir)
        Files.exists(moduleDir.resolve('main.nf'))
        Files.exists(moduleDir.resolve(ModuleStorage.MODULE_MANIFEST_FILE))
        Files.exists(moduleDir.resolve(ModuleInfo.MODULE_INFO_FILE))
        ModuleInfo.load(moduleDir, 'registryUrl') == "http://registry.com"

    }

    def 'should update existing module with force flag'() {
        given:
        // Pre-install version 1.0.0
        def moduleDir = tempDir.resolve('modules/nf-core/fastqc')
        Files.createDirectories(moduleDir)
        moduleDir.resolve('main.nf').text = 'process OLD { }'
        moduleDir.resolve('meta.yml').text = """
                                                    name: nf-core/fastqc
                                                    version: '1.0.0'
                                                    description: Test module
                                                    """.stripIndent()

        and:
        def cmd = new CmdModuleInstall()
        cmd.launcher = Mock(Launcher) {
            getOptions() >> null
        }
        cmd.args = ['nf-core/fastqc']
        cmd.version = '2.0.0'
        cmd.force = true
        cmd.root = tempDir

        and:
        def modulePackage = createModulePackage('nf-core', 'fastqc', '2.0.0')

        def mockClient = Mock(RegistryClient)
        mockClient.downloadModuleRelease('nf-core/fastqc', '2.0.0', _) >> { String name, String version, Path dest ->
            Files.write(dest, modulePackage)
            return 'registry'
        }
        cmd.client = mockClient

        when:
        cmd.run()
        def output = capture.toString()

        then:
        output.contains('Installing')
        output.contains('2.0.0')

        and:
        moduleDir.resolve('main.nf').text.contains('FASTQC')  // New content
    }

    def 'should fail when module already installed without force'() {
        given:
        // Pre-install the module
        def moduleDir = tempDir.resolve('modules/nf-core/fastqc')
        Files.createDirectories(moduleDir)
        moduleDir.resolve('main.nf').text = 'process FASTQC { }'
        moduleDir.resolve('meta.yml').text = """
                                                    name: nf-core/fastqc
                                                    version: '1.0.0'
                                                    description: Test module
                                                    """.stripIndent()
        ModuleChecksum.save(moduleDir, 'wrong-checksum')

        and:
        def cmd = new CmdModuleInstall()
        cmd.launcher = Mock(Launcher) {
            getOptions() >> null
        }
        cmd.args = ['nf-core/fastqc']
        cmd.version = '2.0.0'
        cmd.root = tempDir

        def mockClient = Mock(RegistryClient)
        mockClient.getModule('nf-core/fastqc') >> new Module(
            name: 'nf-core/fastqc',
            latest: new ModuleRelease(version: '2.0.0')
        )
        cmd.client = mockClient

        when:
        cmd.run()

        then:
        def e = thrown(AbortOperationException)
        e.message.contains('already installed') || e.message.contains('-force')
    }

    def 'should handle module with scope in name'() {
        given:
        def cmd = new CmdModuleInstall()
        cmd.launcher = Mock(Launcher) {
            getOptions() >> null
        }
        cmd.args = ['myorg/custom-module']
        cmd.root = tempDir

        and:
        def modulePackage = createModulePackage('myorg', 'custom-module', '1.0.0')

        def mockClient = Mock(RegistryClient)
        mockClient.getModule('myorg/custom-module') >> new Module(
            name: 'myorg/custom-module',
            latest: new ModuleRelease(version: '1.0.0')
        )
        mockClient.downloadModuleRelease('myorg/custom-module', '1.0.0', _) >> { String name, String version, Path dest ->
            Files.write(dest, modulePackage)
            return dest
        }
        cmd.client = mockClient

        when:
        cmd.run()

        then:
        def moduleDir = tempDir.resolve('modules/myorg/custom-module')
        Files.exists(moduleDir)
        Files.exists(moduleDir.resolve('main.nf'))
    }

    def 'should create modules directory if it does not exist'() {
        given:
        def cmd = new CmdModuleInstall()
        cmd.launcher = Mock(Launcher) {
            getOptions() >> null
        }
        cmd.args = ['nf-core/fastqc']
        cmd.root = tempDir

        and:
        def modulePackage = createModulePackage('nf-core', 'fastqc', '1.0.0')

        def mockClient = Mock(RegistryClient)
        mockClient.getModule('nf-core/fastqc') >> new Module(
            name: 'nf-core/fastqc',
            latest: new ModuleRelease(version: '1.0.0')
        )
        mockClient.downloadModuleRelease('nf-core/fastqc', '1.0.0', _) >> { String name, String version, Path dest ->
            Files.write(dest, modulePackage)
            return dest
        }
        cmd.client = mockClient

        when:
        cmd.run()

        then:
        Files.exists(tempDir.resolve('modules'))
        Files.exists(tempDir.resolve('modules/nf-core'))
        Files.exists(tempDir.resolve('modules/nf-core/fastqc'))
    }

    def 'should create checksum file after installation'() {
        given:
        def cmd = new CmdModuleInstall()
        cmd.launcher = Mock(Launcher) {
            getOptions() >> null
        }
        cmd.args = ['nf-core/fastqc']
        cmd.root = tempDir

        and:
        def modulePackage = createModulePackage('nf-core', 'fastqc', '1.0.0')

        def mockClient = Mock(RegistryClient)
        mockClient.getModule('nf-core/fastqc') >> new Module(
            name: 'nf-core/fastqc',
            latest: new ModuleRelease(version: '1.0.0')
        )
        mockClient.downloadModuleRelease('nf-core/fastqc', '1.0.0', _) >> { String name, String version, Path dest ->
            Files.write(dest, modulePackage)
            return dest
        }
        cmd.client = mockClient

        when:
        cmd.run()

        then:
        def moduleDir = tempDir.resolve('modules/nf-core/fastqc')
        Files.exists(moduleDir.resolve('.module-info'))

        and:
        def checksum = ModuleChecksum.load(moduleDir)
        checksum != null
        !checksum.isEmpty()
    }

    def 'should fail with no arguments'() {
        given:
        def cmd = new CmdModuleInstall()
        cmd.launcher = Mock(Launcher) {
            getOptions() >> null
        }
        cmd.args = []
        cmd.root = tempDir

        when:
        cmd.run()

        then:
        thrown(AbortOperationException)
    }

    def 'should fail with too many arguments'() {
        given:
        def cmd = new CmdModuleInstall()
        cmd.launcher = Mock(Launcher) {
            getOptions() >> null
        }
        cmd.args = ['nf-core/fastqc', 'extra-arg']
        cmd.root = tempDir

        when:
        cmd.run()

        then:
        thrown(AbortOperationException)
    }

    def 'should fail with invalid module reference'() {
        given:
        def cmd = new CmdModuleInstall()
        cmd.launcher = Mock(Launcher) {
            getOptions() >> null
        }
        cmd.args = ['invalid-module-name']  // Missing scope
        cmd.root = tempDir

        when:
        cmd.run()

        then:
        thrown(AbortOperationException)
    }

    def 'should report an installed pipeline'() {
        given:
        installPipeline('3.14.0')
        def cmd = new CmdModuleInstall()
        cmd.launcher = Mock(Launcher) {
            getOptions() >> null
        }
        cmd.args = ['nf-core/rnaseq']
        cmd.root = tempDir
        def client = Mock(RegistryClient)
        cmd.client = client

        when:
        cmd.run()

        then:
        0 * client._
        capture.toString().contains('Pipeline nf-core/rnaseq@3.14.0 installed')
    }

    def 'should reject -update-deps for a pipeline'() {
        given:
        installPipeline('3.14.0')
        def cmd = new CmdModuleInstall()
        cmd.launcher = Mock(Launcher) {
            getOptions() >> null
        }
        cmd.args = ['nf-core/rnaseq']
        cmd.root = tempDir
        cmd.updateDeps = true
        cmd.client = Mock(RegistryClient)

        when:
        cmd.run()

        then:
        def e = thrown(AbortOperationException)
        e.message == 'nf-core/rnaseq is a pipeline -- -update-deps applies to modules only'
    }

    def 'should report a missing version of an existing module'() {
        given:
        def cmd = new CmdModuleInstall()
        cmd.launcher = Mock(Launcher) {
            getOptions() >> null
        }
        cmd.args = ['nf-core/fastqc']
        cmd.version = '9.9.9'
        cmd.root = tempDir
        def client = Mock(RegistryClient)
        cmd.client = client

        when:
        cmd.run()

        then:
        client.downloadModuleRelease('nf-core/fastqc', '9.9.9', _) >> { throw new RegistryException('Unable to GET /v1/modules/nf-core%2Ffastqc/9.9.9 from any configured registry', 404) }
        client.getModule('nf-core/fastqc') >> new Module()
        0 * client.getPipeline(_)
        def e = thrown(AbortOperationException)
        e.message == 'Version 9.9.9 of `nf-core/fastqc` not found in the registry -- Unable to GET /v1/modules/nf-core%2Ffastqc/9.9.9 from any configured registry'
    }

    private void installPipeline(String version) {
        def dir = Files.createDirectories(tempDir.resolve('modules/nf-core/rnaseq'))
        dir.resolve('main.nf').text = 'workflow { }'
        ModuleInfo.save(dir, [kind: ModuleSpec.KIND_PIPELINE, version: version, checksum: ModuleChecksum.computePipeline(dir)])
        ModuleChecksum.clearPipeline(dir)
    }

    // Helper method to create a module package (tar.gz)
    private byte[] createModulePackage(String scope, String name, String version) {
        def baos = new ByteArrayOutputStream()

        // Create tar.gz with module files
        def mainNfContent = """
            process ${name.toUpperCase().replaceAll('-', '_')} {
                input:
                path reads

                output:
                path "*.html"

                script:
                \"\"\"
                echo "Running ${name}"
                \"\"\"
            }
        """.stripIndent()
        new GZIPOutputStream(baos).withCloseable { gzos ->
            new TarArchiveOutputStream(gzos).withCloseable { tos ->
                // Add main.nf
                addTarEntry(tos, 'main.nf', mainNfContent.bytes)

                // Add meta.yml
                def metaContent = """
                    name: ${scope}/${name}
                    version: ${version}
                    description: Test module
                """.stripIndent()
                addTarEntry(tos, 'meta.yml', metaContent.bytes)
            }
        }

        return baos.toByteArray()
    }

    private void addTarEntry(TarArchiveOutputStream tos, String name, byte[] content) {
        def entry = new TarArchiveEntry(name)
        entry.setSize(content.length)
        tos.putArchiveEntry(entry)
        tos.write(content)
        tos.closeArchiveEntry()
    }
}
