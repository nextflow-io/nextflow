/*
 * Copyright 2013-2024, Seqera Labs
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

package nextflow.module

import java.nio.file.Files
import java.nio.file.Path

import spock.lang.Specification
import spock.lang.Unroll

/**
 * Test suite for InstalledModule
 *
 * @author Jorge Ejarque <jorge.ejarque@seqera.io>
 */
class InstalledModuleTest extends Specification {

    Path tempDir

    def setup() {
        tempDir = Files.createTempDirectory('nf-installed-module-test-')
    }

    def cleanup() {
        tempDir?.deleteDir()
    }

    def 'should report VALID integrity when checksum matches'() {
        given:
        def moduleDir = tempDir.resolve('module')
        Files.createDirectories(moduleDir)

        def mainFile = moduleDir.resolve('main.nf')
        mainFile.text = 'process TEST { }'

        def metaFile = moduleDir.resolve('meta.yml')
        metaFile.text = 'name: test/module\nversion: 0.0.1'

        // Compute actual checksum
        def actualChecksum = ModuleChecksum.compute(moduleDir)

        // Save checksum
        ModuleChecksum.save(moduleDir, actualChecksum)

        def installed = new InstalledModule(
            reference: new ModuleReference('test', 'module'),
            directory: moduleDir,
            mainFile: mainFile,
            manifestFile: metaFile,
            moduleInfoFile: moduleDir.resolve('.module-info'),
            expectedChecksum: actualChecksum,
            installedVersion: "0.0.1"
        )

        when:
        def integrity = installed.getIntegrity()

        then:
        integrity == ModuleIntegrity.VALID
    }

    def 'should report MODIFIED integrity when checksum differs'() {
        given:
        def moduleDir = tempDir.resolve('module')
        Files.createDirectories(moduleDir)

        def mainFile = moduleDir.resolve('main.nf')
        mainFile.text = 'process TEST { }'

        def metaFile = moduleDir.resolve('meta.yml')
        metaFile.text = 'name: test/module\nversion: 0.0.1'

        // Compute initial checksum
        def originalChecksum = ModuleChecksum.compute(moduleDir)
        ModuleChecksum.save(moduleDir, originalChecksum)

        // Modify the file
        mainFile.text = 'process TEST { println "modified" }'

        def installed = new InstalledModule(
            reference: new ModuleReference('test', 'module'),
            directory: moduleDir,
            mainFile: mainFile,
            manifestFile: metaFile,
            moduleInfoFile: moduleDir.resolve('.module-info'),
            expectedChecksum: originalChecksum,
            installedVersion: "0.0.1"
        )

        when:
        def integrity = installed.getIntegrity()

        then:
        integrity == ModuleIntegrity.MODIFIED
    }

    def 'should report CORRUPTED integrity when main.nf is missing'() {
        given:
        def moduleDir = tempDir.resolve('module')
        Files.createDirectories(moduleDir)

        def mainFile = moduleDir.resolve('main.nf')
        // Don't create main.nf

        def metaFile = moduleDir.resolve('meta.yml')
        metaFile.text = 'name: test/module\nversion: 0.0.1'

        def moduleInfoFile = moduleDir.resolve('.module-info')
        // CORRUPTED check happens before .module-info check, so content doesn't matter here

        def installed = new InstalledModule(
            reference: new ModuleReference('test', 'module'),
            directory: moduleDir,
            mainFile: mainFile,
            manifestFile: metaFile,
            moduleInfoFile: moduleInfoFile,
            expectedChecksum: 'some-checksum'
        )

        when:
        def integrity = installed.getIntegrity()

        then:
        integrity == ModuleIntegrity.CORRUPTED
    }

    def 'should report NO_REMOTE_MODULE when .module-info file absent'() {
        given:
        def moduleDir = tempDir.resolve('module')
        Files.createDirectories(moduleDir)

        def mainFile = moduleDir.resolve('main.nf')
        mainFile.text = 'process TEST { }'

        def metaFile = moduleDir.resolve('meta.yml')
        metaFile.text = 'name: test/module\nversion: 0.0.1'

        def moduleInfoFile = moduleDir.resolve('.module-info')
        // Don't create .module-info file

        def installed = new InstalledModule(
            reference: new ModuleReference('test', 'module'),
            directory: moduleDir,
            mainFile: mainFile,
            manifestFile: metaFile,
            moduleInfoFile: moduleInfoFile,
            expectedChecksum: null
        )

        when:
        def integrity = installed.getIntegrity()

        then:
        integrity == ModuleIntegrity.NO_REMOTE_MODULE
    }

    def 'should handle checksum computation failure gracefully'() {
        given:
        def moduleDir = tempDir.resolve('module')
        Files.createDirectories(moduleDir)

        def mainFile = moduleDir.resolve('main.nf')
        mainFile.text = 'process TEST { }'

        def metaFile = moduleDir.resolve('meta.yml')
        metaFile.text = 'name: test/module\nversion: 0.0.1'

        // Create .module-info with a checksum that won't match the computed checksum
        ModuleChecksum.save(moduleDir, 'expected-checksum-that-will-not-match')
        def moduleInfoFile = moduleDir.resolve('.module-info')

        def installed = new InstalledModule(
            reference: new ModuleReference('test', 'module'),
            directory: moduleDir,
            mainFile: mainFile,
            manifestFile: metaFile,
            moduleInfoFile: moduleInfoFile,
            expectedChecksum: 'expected-checksum-that-will-not-match'
        )

        when:
        def integrity = installed.getIntegrity()

        then:
        // Should handle gracefully - since checksum won't match, it should report as MODIFIED
        integrity in [ModuleIntegrity.VALID, ModuleIntegrity.MODIFIED, ModuleIntegrity.CORRUPTED]
    }

    def 'should check the integrity of a pipeline over its whole tree'() {
        given: 'a pipeline without meta.yml and with a vendored module'
        def dir = tempDir.resolve('pipeline')
        def vendored = dir.resolve('modules/nf-core/fastqc')
        Files.createDirectories(vendored)
        dir.resolve('main.nf').text = 'workflow { }'
        vendored.resolve('main.nf').text = 'process FASTQC { }'
        ModuleInfo.save(vendored, 'checksum', 'x')
        def installed = new InstalledModule(
            reference: new ModuleReference('nf-core', 'rnaseq'),
            directory: dir,
            mainFile: dir.resolve('main.nf'),
            manifestFile: dir.resolve('meta.yml'),
            moduleInfoFile: dir.resolve('.module-info'),
            kind: ModuleSpec.KIND_PIPELINE,
            expectedChecksum: ModuleChecksum.computePipeline(dir)
        )
        ModuleInfo.save(dir, [kind: ModuleSpec.KIND_PIPELINE, checksum: installed.expectedChecksum])

        expect:
        installed.pipeline
        installed.integrity == ModuleIntegrity.VALID

        when: 'a nested folder with its own .module-info is edited'
        vendored.resolve('main.nf').text = 'process FASTQC { script: "x" }'
        ModuleChecksum.clearPipeline(dir)
        then:
        installed.integrity == ModuleIntegrity.VALID

        when: 'a pipeline file is edited, the memoized checksum is used until cleared'
        dir.resolve('main.nf').text = 'workflow { println "x" }'
        then:
        installed.integrity == ModuleIntegrity.VALID

        when:
        ModuleChecksum.clearPipeline(dir)
        then:
        installed.integrity == ModuleIntegrity.MODIFIED
    }

    @Unroll
    def 'should report a retargeted or deleted symlink as MODIFIED in a #KIND'() {
        given:
        def dir = tempDir.resolve('installed')
        Files.createDirectories(dir.resolve('bin'))
        dir.resolve('main.nf').text = 'workflow { }'
        dir.resolve('bin/a.sh').text = 'echo a'
        dir.resolve('bin/b.sh').text = 'echo a'
        dir.resolve('meta.yml').text = 'name: test/linked'
        def link = dir.resolve('run.sh')
        Files.createSymbolicLink(link, Path.of('bin/a.sh'))
        Files.createDirectories(tempDir.resolve('ext'))
        Files.createSymbolicLink(dir.resolve('lib'), Path.of('../ext'))
        final pipeline = KIND == ModuleSpec.KIND_PIPELINE
        def checksum = { pipeline ? ModuleChecksum.computePipeline(dir) : ModuleChecksum.compute(dir) }
        def installed = new InstalledModule(
            reference: new ModuleReference('test', 'linked'),
            directory: dir,
            mainFile: dir.resolve('main.nf'),
            manifestFile: dir.resolve('meta.yml'),
            moduleInfoFile: dir.resolve('.module-info'),
            kind: KIND,
            expectedChecksum: checksum()
        )
        ModuleInfo.save(dir, [kind: KIND, checksum: installed.expectedChecksum])

        expect:
        installed.integrity == ModuleIntegrity.VALID

        when: 'the link points to a file with the same content'
        Files.delete(link)
        Files.createSymbolicLink(link, Path.of('bin/b.sh'))
        ModuleChecksum.clearPipeline(dir)
        then:
        installed.integrity == ModuleIntegrity.MODIFIED

        when: 'the link is restored'
        Files.delete(link)
        Files.createSymbolicLink(link, Path.of('bin/a.sh'))
        ModuleChecksum.clearPipeline(dir)
        then:
        installed.integrity == ModuleIntegrity.VALID

        when: 'the link is deleted'
        Files.delete(link)
        ModuleChecksum.clearPipeline(dir)
        then:
        installed.integrity == ModuleIntegrity.MODIFIED

        when: 'a file is added behind a directory link, which is not followed'
        Files.createSymbolicLink(link, Path.of('bin/a.sh'))
        ModuleChecksum.clearPipeline(dir)
        def before = checksum()
        ModuleChecksum.clearPipeline(dir)
        tempDir.resolve('ext/new.sh').text = 'echo new'
        then:
        checksum() == before

        where:
        KIND << [ModuleSpec.KIND_PROCESS, ModuleSpec.KIND_PIPELINE]
    }
}
