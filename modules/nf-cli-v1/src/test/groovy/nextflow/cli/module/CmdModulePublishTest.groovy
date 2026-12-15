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

import io.seqera.npr.api.schema.v1.CreatePipelineReleaseRequest
import io.seqera.npr.api.schema.v1.CreatePipelineReleaseResponse
import io.seqera.npr.api.schema.v1.ModuleRelease
import io.seqera.npr.client.RegistryClient
import io.seqera.npr.client.RegistryException
import nextflow.cli.Launcher
import nextflow.config.Manifest
import nextflow.exception.AbortOperationException
import nextflow.module.ModuleValidator
import spock.lang.Specification
import spock.lang.TempDir

import java.nio.file.Files
import java.nio.file.Path

/**
 * Tests for CmdModulePublish command
 *
 * @author Jorge Ejarque <jorge.ejarque@seqera.io>
 */
class CmdModulePublishTest extends Specification {

    @TempDir
    Path tempDir

    def 'should validate module structure' () {
        given:
        def moduleDir = tempDir.resolve('my-module')
        Files.createDirectories(moduleDir)

        // Create required files
        moduleDir.resolve('main.nf').text = 'process TEST { }'
        moduleDir.resolve('README.md').text = '# Test Module'
        moduleDir.resolve('meta.yml').text = '''\
            name: test/module
            version: 1.0.0
            description: Test module
            license: MIT
            '''.stripIndent()

        and:
        def cmd = new CmdModulePublish()
        cmd.dryRun = true
        cmd.args = [moduleDir.toString()]

        when:
        def errors = ModuleValidator.validateStructure(moduleDir)

        then:
        errors.isEmpty()
    }

    def 'should detect missing required files' () {
        given:
        def moduleDir = tempDir.resolve('my-module')
        Files.createDirectories(moduleDir)

        // Only create main.nf, missing meta.yml and README.md
        moduleDir.resolve('main.nf').text = 'process TEST { }'

        and:
        def cmd = new CmdModulePublish()

        when:
        def errors = ModuleValidator.validateStructure(moduleDir)

        then:
        errors.size() == 2
        errors.any { it.contains('meta.yml') }
        errors.any { it.contains('README.md') }
    }

    def 'should detect oversized module' () {
        given:
        def moduleDir = tempDir.resolve('my-module')
        Files.createDirectories(moduleDir)

        // Create required files
        moduleDir.resolve('main.nf').text = 'process TEST { }'
        moduleDir.resolve('README.md').text = '# Test Module'
        moduleDir.resolve('meta.yml').text = '''\
            name: test/module
            version: 1.0.0
            description: Test module
            license: MIT
            '''.stripIndent()

        // Create a large file (>1MB)
        def largeFile = moduleDir.resolve('large-file.txt')
        def content = 'x' * (1024 * 1024 + 1000) // 1MB + 1000 bytes
        Files.writeString(largeFile, content)

        and:
        def cmd = new CmdModulePublish()

        when:
        def errors = ModuleValidator.validateStructure(moduleDir)

        then:
        errors.size() == 1
        errors[0].contains('1MB limit')
    }

    def 'should succeed in dry-run mode without authentication' () {
        given:
        def moduleDir = tempDir.resolve('my-module')
        Files.createDirectories(moduleDir)

        // Create required files
        moduleDir.resolve('main.nf').text = '''\
            process TEST {
                script:
                "echo 'hello!'"
            }
            '''
        moduleDir.resolve('README.md').text = '# Test Module'
        moduleDir.resolve('meta.yml').text = '''\
            name: test/module
            version: 1.0.0
            description: Test module
            license: MIT
            '''.stripIndent()

        and:
        def cmd = new CmdModulePublish()
        def launcher = new Launcher()
        launcher.options = [:]
        cmd.launcher = launcher
        cmd.args = [moduleDir.toString()]
        cmd.dryRun = true

        when:
        cmd.run()

        then:
        noExceptionThrown()
    }

    def 'should report missing local path' () {
        given:
        def cmd = new CmdModulePublish(args: ['./modules/nf-core/missing'], dryRun: true)

        when:
        cmd.run()

        then:
        def e = thrown(AbortOperationException)
        e.message == 'Module path not found: ./modules/nf-core/missing'
    }

    private String permissiveSchema() {
        final p = tempDir.resolve('schema.json')
        p.text = '{"$schema":"https://json-schema.org/draft/2020-12/schema","type":"object",' +
            '"properties":{"name":{"type":"string"},"description":{"type":"string"}},"required":["name","description"]}'
        return p.toString()
    }

    private Path workflowModuleWithDep(String depRef) {
        final dir = tempDir.resolve('wf-module')
        Files.createDirectories(dir)
        final depName = depRef.contains('@') ? depRef.substring(0, depRef.lastIndexOf('@')) : depRef
        dir.resolve('main.nf').text = "include { DEP } from '${depName}'\n\nworkflow FOO {\n  take:\n  ch_in\n  emit:\n  ch_in\n}\n"

        dir.resolve('README.md').text = '# wf'
        dir.resolve('meta.yml').text = """\
            name: test/wf
            version: 1.0.0
            kind: Workflow
            description: Test workflow module
            requires:
              modules:
                - ${depRef}
            """.stripIndent()
        return dir
    }

    private CmdModulePublish publishCmd(Path dir, RegistryClient client) {
        final launcher = new Launcher()
        launcher.options = [:]
        final cmd = new CmdModulePublish()
        cmd.launcher = launcher
        cmd.args = [dir.toString()]
        cmd.schema = permissiveSchema()
        cmd.dryRun = true
        cmd.client = client
        return cmd
    }

    def 'should pass publish validation when a declared dependency exists in the registry' () {
        given:
        def dir = workflowModuleWithDep('nf-core/dep@1.2.0')
        def cmd = publishCmd(dir, Mock(RegistryClient) {
            getModuleRelease('nf-core/dep', '1.2.0') >> new ModuleRelease(version: '1.2.0')
        })

        when:
        cmd.run()

        then:
        noExceptionThrown()
    }

    def 'should fail publish validation when a declared dependency is not in the registry' () {
        given:
        def dir = workflowModuleWithDep('nf-core/dep@1.2.0')
        def cmd = publishCmd(dir, Mock(RegistryClient) {
            getModuleRelease(_, _) >> { throw new RuntimeException('not found') }
        })

        when:
        cmd.run()

        then:
        def e = thrown(AbortOperationException)
        e.message.contains('nf-core/dep@1.2.0')
        e.message.contains('not found in the registry')
    }

    private Path pipelineDir(String manifest) {
        final dir = Files.createDirectories(tempDir.resolve('pipe'))
        dir.resolve('nextflow.config').text = "manifest {\n${manifest}\n}\n"
        dir.resolve('main.nf').text = 'workflow {}'
        dir.resolve('README.md').text = '# Hello'
        return dir
    }

    private CmdModulePublish pipelinePublishCmd(Path dir, RegistryClient client = null) {
        final launcher = new Launcher()
        launcher.options = [:]
        final cmd = new CmdModulePublish(args: [dir.toString()], client: client)
        cmd.launcher = launcher
        return cmd
    }

    def 'should publish a pipeline in two steps, retrying the upload once' () {
        given:
        def dir = pipelineDir("name = 'acme/hello'\nversion = '1.0.0'\ndescription = 'Hello'")
        def client = Mock(RegistryClient)

        when:
        pipelinePublishCmd(dir, client).run()

        then:
        1 * client.createPipelineRelease('acme/hello', { CreatePipelineReleaseRequest r ->
            r.version == '1.0.0' && r.description == 'Hello' && r.checksum ==~ /sha256:[0-9a-f]{64}/ && r.size > 0 && !r.repositoryUrl
        }) >> new CreatePipelineReleaseResponse().releaseId(7L)
        1 * client.uploadPipelineRelease(7L, _) >> { throw new RegistryException('Timeout', 504) }
        1 * client.uploadPipelineRelease(7L, _) >> null
    }

    def 'should not retry an upload the registry rejects' () {
        given:
        def dir = pipelineDir("name = 'acme/hello'\nversion = '1.0.0'\ndescription = 'Hello'")
        def client = Mock(RegistryClient)

        when:
        pipelinePublishCmd(dir, client).run()

        then:
        1 * client.createPipelineRelease(*_) >> new CreatePipelineReleaseResponse().releaseId(7L)
        1 * client.uploadPipelineRelease(7L, _) >> { throw new RegistryException('Bad bundle', 400) }
        def e = thrown(AbortOperationException)
        e.message.startsWith('Upload of pipeline acme/hello@1.0.0 failed: Bad bundle')
    }

    def 'should validate a pipeline without uploading in dry-run mode' () {
        given:
        def dir = pipelineDir("name = 'acme/hello'\nversion = '1.0.0'\ndescription = 'Hello'")
        def client = Mock(RegistryClient)
        def cmd = pipelinePublishCmd(dir, client)
        cmd.dryRun = true

        when:
        cmd.run()

        then:
        0 * client._
    }

    def 'should reject an invalid pipeline' () {
        given:
        def dir = pipelineDir(MANIFEST)
        if( MAIN != null )
            dir.resolve('main.nf').text = MAIN

        when:
        pipelinePublishCmd(dir).run()

        then:
        def e = thrown(AbortOperationException)
        e.message.startsWith(ERROR)

        where:
        MANIFEST                                                     | MAIN                | ERROR
        "version = '1.0.0'"                                          | null                | 'Pipeline name must be set in `manifest.name`'
        "name = 'hello'\nversion = '1.0.0'"                          | null                | 'Pipeline name must be set in `manifest.name`'
        "name = 'acme/hello'"                                        | null                | 'Pipeline version must be set in `manifest.version`'
        "name = 'acme/hello'\nversion = '1.0.0-rc-1'"                 | null                | 'Pipeline version must be set in `manifest.version`'
        "name = 'acme/hello'\nversion = '1.0.0'"                      | null                | 'Pipeline description must be set in `manifest.description`'
        "name = 'acme/hello'\nversion = '1.0.0'\ndescription = 'Hi'"  | 'workflow hello {}' | 'Pipeline `main.nf` is missing'
        "name = 'acme/hello'\nversion = '1.0.0'\ndescription = 'Hi'"  | 'workflow {'        | 'Pipeline `main.nf` is missing'
    }

    def 'should require a README' () {
        given:
        def dir = pipelineDir("name = 'acme/hello'\nversion = '1.0.0'\ndescription = 'Hi'")
        Files.delete(dir.resolve('README.md'))

        when:
        pipelinePublishCmd(dir).run()

        then:
        def e = thrown(AbortOperationException)
        e.message.startsWith('Pipeline `README.md` is missing')
    }

    def 'should send the license, authors and maintainers from the manifest' () {
        given:
        def dir = pipelineDir("""
            name = 'acme/hello'
            version = '1.0.0'
            description = 'Hello'
            license = 'MIT'
            contributors = [
                [name: 'Ana', github: 'ana', contribution: ['author', 'maintainer']],
                [name: 'Bo Li', contribution: ['author']],
                [name: 'Cy', github: '@cy', contribution: ['maintainer']],
                [name: 'Di', contribution: ['contributor']]
            ]
            """)
        def client = Mock(RegistryClient)

        when:
        pipelinePublishCmd(dir, client).run()

        then:
        1 * client.createPipelineRelease('acme/hello', { CreatePipelineReleaseRequest r ->
            r.license == 'MIT' && r.authors == ['@ana', 'Bo Li'] && r.maintainers == ['@ana', '@cy']
                && !r.keywords
        }) >> new CreatePipelineReleaseResponse().releaseId(7L)
        1 * client.uploadPipelineRelease(7L, _)
    }

    def 'should read a list or a comma-separated string' () {
        expect:
        CmdModulePublish.listOf(['a', ' b ', '']) == ['a', 'b']
        CmdModulePublish.listOf('a, b') == ['a', 'b']
        CmdModulePublish.listOf(null) == null
        CmdModulePublish.listOf([]) == null
    }

    def 'should take the authors from manifest.author when no contributor is an author' () {
        expect:
        CmdModulePublish.people(new Manifest(author: 'Ana, Bo Li'), Manifest.ContributionType.AUTHOR) == ['Ana', 'Bo Li']
        CmdModulePublish.people(new Manifest(author: 'Ana'), Manifest.ContributionType.MAINTAINER) == null
        CmdModulePublish.people(new Manifest([:]), Manifest.ContributionType.AUTHOR) == null
    }

    def 'should check that a scope/name argument is the published name' () {
        given:
        def dir = Files.createDirectories(tempDir.resolve('modules/acme/hello'))
        dir.resolve('main.nf').text = KIND == 'pipeline' ? 'workflow {}' : "process HELLO {\n    script:\n    'echo hi'\n}\n"
        dir.resolve('README.md').text = '# Hello'
        if( KIND == 'pipeline' )
            dir.resolve('nextflow.config').text = "manifest {\nname = '${NAME}'\nversion = '1.0.0'\ndescription = 'Hi'\n}\n"
        else
            dir.resolve('meta.yml').text = "name: ${NAME}\nversion: 1.0.0\ndescription: Hi\nlicense: MIT\n"
        def cmd = pipelinePublishCmd(dir)
        cmd.args = ['acme/hello']
        cmd.root = tempDir
        cmd.schema = permissiveSchema()
        cmd.dryRun = true

        when:
        def error = null
        try { cmd.run() } catch( AbortOperationException e ) { error = e.message }

        then:
        error == ERROR

        where:
        KIND       | NAME         | ERROR
        'pipeline' | 'acme/other' | 'The name in `manifest.name` (acme/other) does not match acme/hello'
        'module'   | 'acme/other' | 'The name in `meta.yml` (acme/other) does not match acme/hello'
        'pipeline' | 'acme/hello' | null
        'module'   | 'acme/hello' | null
    }

    def 'should publish a folder path under its own name' () {
        given:
        def dir = pipelineDir("name = 'acme/other'\nversion = '1.0.0'\ndescription = 'Hi'")
        def cmd = pipelinePublishCmd(dir, Mock(RegistryClient))
        cmd.dryRun = true

        when:
        cmd.run()

        then:
        noExceptionThrown()
    }
}
