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

package nextflow.cli


import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.StandardCopyOption

import io.seqera.npr.api.schema.v1.Pipeline
import io.seqera.npr.api.schema.v1.PipelineArtifact
import io.seqera.npr.api.schema.v1.PipelineRelease
import io.seqera.npr.api.schema.v1.PipelineReleaseStatus
import io.seqera.npr.api.schema.v1.PipelineReleaseSummary
import io.seqera.npr.api.schema.v1.ListPipelineReleasesResponse
import io.seqera.npr.client.RegistryClient
import io.seqera.npr.client.RegistryException
import nextflow.NextflowMeta
import nextflow.SysEnv
import nextflow.config.ConfigMap
import nextflow.exception.AbortOperationException
import nextflow.module.PipelineBundle
import nextflow.plugin.Plugins
import nextflow.scm.AssetManager
import nextflow.scm.RegistryRepositoryProvider
import nextflow.util.VersionNumber
import org.eclipse.jgit.api.Git
import org.eclipse.jgit.lib.Repository
import org.junit.Rule
import spock.lang.Specification
import spock.lang.Unroll
import test.TemporaryPath

/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class CmdRunTest extends Specification {

    @Rule
    TemporaryPath tempDir = new TemporaryPath()

    private File savedRoot

    def setup() {
        savedRoot = AssetManager.root
    }

    def cleanup() {
        AssetManager.root = savedRoot
    }

    @Unroll
    def 'should parse cmd param=#STR' () {
        setup:
        SysEnv.push(NXF_SYNTAX_PARSER: 'v1')

        expect:
        CmdRun.parseParamValue(STR)  == EXPECTED

        cleanup:
        SysEnv.pop()

        where:
        STR         | EXPECTED
        null        | null
        'true'      | true
        'false'     | false
        'foo'       | 'foo'
        '10'        | 10i
        '-10'       | -10i
        '20.00'     | 20i
        '-20.00'    | -20i
        '3000000000'| 3000000000l
        '20.33'     | 20.33d
        '-20.33'    | -20.33d
        '-foo'      | '-foo'
        '--foo'     | '--foo'
        '20x0'      | '20x0'
        '20.d'      | '20.d'
        '20d'       | '20d'
        '20..0'     | '20..0'
        '20..'      | '20..'
        '..20'      | '..20'
    }

    def 'should not detect params type' () {
        given:
        SysEnv.push(NXF_DISABLE_PARAMS_TYPE_DETECTION: 'true')

        expect:
        CmdRun.parseParamValue('true')  == 'true'
        CmdRun.parseParamValue('1000')  == '1000'
        CmdRun.parseParamValue('hola')  == 'hola'

        cleanup:
        SysEnv.pop()
    }

    def 'should parse nested params' () {
        when:
        CmdRun.addParam(PARAMS, KEY, VALUE)
        then:
        PARAMS == EXPECTED

        where:
        PARAMS          | KEY       | VALUE     | EXPECTED
        [:]             | 'foo'     | '1'       | [foo: '1']
        [foo: 1]        | 'bar'     | '2'       | [foo: 1, bar: '2']
        [:]             | 'x.y.z'   | 'Hola'    | [x: [y: [z: 'Hola']]]
        [a: [p:1], x:3] | 'a.q'     | '2'       | [a: [p:1, q: '2'], x:3]
        [:]             | /x\.y\.z/ | 'Hola'    | ['x.y.z': 'Hola']
        [:]             | /x.y\.z/  | 'Hola'    | ['x': ['y.z': 'Hola']]
    }

    def 'should convert cli params from kebab case to camel case' () {

        when:
        def params = [:]
        CmdRun.addParam(params, 'alphaBeta', '1')
        CmdRun.addParam(params, 'alpha-beta', '10')
        then:
        params['alphaBeta'] == '10'
        !params.containsKey('alpha-beta')

        when:
        params = [:]
        CmdRun.addParam(params, 'aaa-bbb-ccc', '1')
        CmdRun.addParam(params, 'aaaBbbCcc', '10')
        then:
        params['aaaBbbCcc'] == '10'
        !params.containsKey('aaa-bbb-ccc')

    }

    def 'should convert kebab case to camel case' () {

        expect:
        CmdRun.kebabToCamelCase('a') == 'a'
        CmdRun.kebabToCamelCase('A') == 'A'
        CmdRun.kebabToCamelCase('a-b-c-') == 'aBC'
        CmdRun.kebabToCamelCase('aa-bb-cc') == 'aaBbCc'
        CmdRun.kebabToCamelCase('alpha-beta-delta') == 'alphaBetaDelta'
        CmdRun.kebabToCamelCase('Alpha-Beta-delta') == 'AlphaBetaDelta'
    }

    @Unroll
    def 'should check run name #STR' () {
        expect:
        CmdRun.matchRunName(STR) == EXPECTED
        where:
        EXPECTED    | STR
        true        | 'foo'
        true        | 'f00'
        true        | 'f-00'
        true        | 'f-a-b'
        true        | 'f-0-1'
        true        | 'foo-bar'
        true        | 'a' * 80
        and:
        true        | 'f_00'
        true        | 'f_a_b'
        true        | 'f_0_1'
        true        | 'foo_bar'
        and:
        false       | '0foo'
        false       | '-foo'
        false       | 'foo--bar'
        false       | 'foo__bar'
        false       | 'foo_-bar'
        false       | 'a' * 81

    }


    def 'should parse params file' () {
        given:
        def folder = Files.createTempDirectory('test')
        def JSON = '{"abc": 1, "xyz": 2}'
        def YAML = '''
                    ---
                    foo: 1
                    bar: 2
                    foo-bar: 3
                    '''.stripIndent()

        when:
        def file = folder.resolve('params.json')
        file.text = JSON
        and:
        def cmd = new CmdRun(paramsFile: file.toString())
        def params = cmd.parsedParams()
        then:
        params.abc == 1
        params.xyz == 2
        and:
        cmd.hasParams()

        when:
        file = folder.resolve('params.yaml')
        file.text = YAML
        and:
        cmd = new CmdRun(paramsFile: file.toString())
        params = cmd.parsedParams()
        then:
        params.foo == 1
        params.bar == 2
        params.fooBar == 3
        and:
        cmd.hasParams()

        when:
        cmd = new CmdRun(sysEnv: [NXF_PARAMS_FILE: file.toString()])
        params = cmd.parsedParams()
        then:
        params.foo == 1
        params.bar == 2
        params.fooBar == 3
        and:
        cmd.hasParams()

        when:
        cmd = new CmdRun(sysEnv: [NXF_PARAMS_FILE: '/missing/path.yml'])
        cmd.parsedParams()
        then:
        def e = thrown(AbortOperationException)
        e.message == 'Specified params file does not exist: /missing/path.yml'

        cleanup:
        folder?.delete()
    }

    def 'should parse json file' () {
        given:
        def folder = Files.createTempDirectory('test')
        def json = folder.resolve('params.json')
        json.text = '''\
            {
                "alpha": "This is alpha",
                "delta": "${launchDir}/more",
                "gamma": "$should_not_replace",
                "omega": "${baseDir}/end"
            }
            '''.stripIndent()
        when:
        def cmd = new CmdRun(paramsFile: json.toString())
        and:
        def result = cmd.parsedParams( [baseDir: '/BASE/DIR', launchDir: '/WORK/DIR'] )
        then:
        result.alpha == 'This is alpha'
        result.delta == '/WORK/DIR/more'
        result.gamma == '$should_not_replace'
        result.omega == '/BASE/DIR/end'

        cleanup:
        folder.deleteDir()
    }


    def 'should parse yaml file' () {
        given:
        def folder = Files.createTempDirectory('test')
        def json = folder.resolve('params.yaml')
        json.text = '''\
            alpha: "This is alpha"
            delta:
                beta: "${launchDir}/more"
                gamma: "$should_not_replace"
                omega: "${baseDir}/end"
            '''.stripIndent()
        when:
        def cmd = new CmdRun(paramsFile: json.toString())
        and:
        def result = cmd.parsedParams( [baseDir: '/BASE/DIR', launchDir: '/WORK/DIR'] )
        then:
        result.alpha == 'This is alpha'
        result.delta.beta == '/WORK/DIR/more'
        result.delta.gamma == '$should_not_replace'
        result.delta.omega == '/BASE/DIR/end'

        cleanup:
        folder.deleteDir()
    }

    def 'should check has params' () {
        expect:
        !new CmdRun().hasParams()
        and:
        new CmdRun(params: [foo:'x']).hasParams()
        new CmdRun(paramsFile: '/some/file.yml').hasParams()
        new CmdRun(sysEnv:[NXF_PARAMS_FILE: '/some/file.yml']).hasParams()
    }

    def 'should replace values' () {
        expect:
        // only dollar are ignored
        new CmdRun().replaceVars0('some $xxx there', [xxx:'here']) == 'some $xxx there'

        and:
        // dollar wrapped with {} are interpreted as vars
        new CmdRun().replaceVars0('some ${xxx} ${xxx}', [xxx:'here']) == 'some here here'

        and:
        def text = '''\
            alpha: "${baseDir}/hello"
            delta: "${launchDir}/world"
            gamma: "${012345}"
            omega: "${unknown}"
            '''.stripIndent()

        new CmdRun().replaceVars0(text, [baseDir:'/HOME', launchDir: '/WORK' ] ) == '''\
            alpha: "/HOME/hello"
            delta: "/WORK/world"
            gamma: "${012345}"
            omega: "${unknown}"
            '''.stripIndent()
    }

    def 'should validate dont kill jobs' () {
        when:
        def cmd = new CmdRun()
        then:
        cmd.getDisableJobsCancellation() == false

        when:
        cmd = new CmdRun(disableJobsCancellation: true)
        then:
        cmd.getDisableJobsCancellation() == true

        when:
        cmd = new CmdRun(sysEnv: [NXF_DISABLE_JOBS_CANCELLATION: true])
        then:
        cmd.getDisableJobsCancellation() == true
    }

    @Unroll
    def 'should guss is repo' () {
        expect:
        CmdRun.guessIsRepo(PATH) == EXPECTED

        where:
        EXPECTED    | PATH
        true        | 'http://github.com/foo'
        true        | 'foo/bar'
        and:
        false       | 'script.nf'
        false       | '/some/path'
        false       | '../some/path'
    }

    @Unroll
    def 'should detect moduleBinaries' () {
        given:
        NextflowMeta.instance.moduleBinaries(INITIAL)
        CmdRun.detectModuleBinaryFeature(new ConfigMap(CONFIG))

        expect:
        NextflowMeta.instance.isModuleBinariesEnabled() == EXPECTED

        cleanup:
        NextflowMeta.instance.moduleBinaries(false)

        where:
        INITIAL | CONFIG                                          | EXPECTED
        true    | [nextflow: [enable: [ moduleBinaries: true ]]]  | true
        false   | [nextflow: [enable: [ moduleBinaries: true ]]]  | true
        false   | [nextflow: [enable: [ moduleBinaries: false ]]] | false
        true    | [nextflow: [enable: [ moduleBinaries: false ]]] | true
        false   | [:]                                             | false
        true    | [:]                                             | true
    }

    @Unroll
    def 'should detect strict mode' () {
        given:
        SysEnv.push(NXF_SYNTAX_PARSER: 'v1')
        NextflowMeta.instance.strictMode(INITIAL)
        CmdRun.detectStrictFeature(new ConfigMap(CONFIG), ENV)

        expect:
        NextflowMeta.instance.isStrictModeEnabled() == EXPECTED

        cleanup:
        NextflowMeta.instance.strictMode(false)
        SysEnv.pop()

        where:
        INITIAL | CONFIG                                  | ENV                        | EXPECTED
        true    | [nextflow: [enable: [ strict: true ]]]  | [:]                        | true
        false   | [nextflow: [enable: [ strict: true ]]]  | [:]                        | true
        false   | [nextflow: [enable: [ strict: false ]]] | [:]                        | false
        true    | [nextflow: [enable: [ strict: false ]]] | [:]                        | true
        false   | [:]                                     | [:]                        | false
        true    | [:]                                     | [:]                        | true
        true    | [nextflow: [enable: [ strict: true ]]]  | [NXF_ENABLE_STRICT: true ] | true
        false   | [nextflow: [enable: [ strict: true ]]]  | [NXF_ENABLE_STRICT: true ] | true
        false   | [nextflow: [enable: [ strict: false ]]] | [NXF_ENABLE_STRICT: true ] | false
        true    | [nextflow: [enable: [ strict: false ]]] | [NXF_ENABLE_STRICT: true ] | true
        false   | [:]                                     | [NXF_ENABLE_STRICT: true ] | true
        true    | [:]                                     | [NXF_ENABLE_STRICT: true ] | true

    }

    def 'should validate Nextflow version against version required by pipeline'() {

        given:
        def cmd = Spy(new CmdRun())

        when:
        cmd.checkVersion([manifest: [nextflowVersion: '>= 1.0']])
        then:
        1 * cmd.getCurrentVersion() >> new VersionNumber('1.1')
        0 * cmd.showVersionWarning(_)

        when:
        cmd.checkVersion([manifest: [nextflowVersion: '>= 1.2']])
        then:
        1 * cmd.getCurrentVersion() >> new VersionNumber('1.1')
        1 * cmd.showVersionWarning('>= 1.2')

        when:
        cmd.checkVersion([manifest: [nextflowVersion: '! >= 1.2']])
        then:
        1 * cmd.getCurrentVersion() >> new VersionNumber('1.1')
        1 * cmd.showVersionError('>= 1.2')
        thrown(AbortOperationException)

        when:
        cmd.checkVersion([:])
        then:
        0 * cmd.getCurrentVersion()
        0 * cmd.showVersionWarning(_)
        0 * cmd.showVersionError(_)
    }

    def 'should allow local scm clone in offline mode' () {
        given: 'a source git repo with a main.nf'
        def folder = tempDir.getRoot()
        def sourceDir = folder.resolve('source-repo')
        Files.createDirectories(sourceDir)
        sourceDir.resolve('main.nf').text = "println 'Hello'"
        def git = Git.init().setDirectory(sourceDir.toFile()).call()
        git.add().addFilepattern('.').call()
        git.commit().setSign(false).setMessage('init').call()
        git.close()

        and: 'a bare clone of it'
        def bareDir = folder.resolve('my-pipeline.git')
        Git.cloneRepository()
            .setURI(sourceDir.toUri().toString())
            .setDirectory(bareDir.toFile())
            .setBare(true)
            .call()
            .close()

        and: 'AssetManager root points to a temp directory'
        AssetManager.root = folder.resolve('assets').toFile()

        when: 'running in offline mode with a file: URL'
        def cmd = new CmdRun(offline: true)
        def scriptFile = cmd.getScriptFile0("file:${bareDir}")

        then: 'the pipeline is cloned and returned successfully'
        scriptFile != null
        scriptFile.main.text.contains("println 'Hello'")
    }

    def 'should block remote repo clone in offline mode' () {
        given:
        def folder = tempDir.getRoot()
        AssetManager.root = folder.resolve('assets').toFile()

        when: 'running in offline mode with a remote repo name'
        def cmd = new CmdRun(offline: true)
        cmd.getScriptFile0('nextflow-io/hello')

        then: 'an AbortOperationException is thrown'
        def e = thrown(AbortOperationException)
        e.message.contains('automatic download from remote repositories is disabled')
    }

    def 'should run a registry release from its pinned commit' () {
        given: 'a bare repo with two commits'
        def folder = tempDir.getRoot()
        def sourceDir = folder.resolve('source-repo')
        Files.createDirectories(sourceDir)
        def git = Git.init().setDirectory(sourceDir.toFile()).call()
        sourceDir.resolve('main.nf').text = "println 'v1'"
        git.add().addFilepattern('.').call()
        def v1 = git.commit().setSign(false).setMessage('v1').call().name()
        sourceDir.resolve('main.nf').text = "println 'v2'"
        git.add().addFilepattern('.').call()
        git.commit().setSign(false).setMessage('v2').call()
        git.close()
        def bareDir = folder.resolve('hello.git')
        Git.cloneRepository().setURI(sourceDir.toUri().toString()).setDirectory(bareDir.toFile()).setBare(true).call().close()
        AssetManager.root = folder.resolve('assets').toFile()

        and: 'a registry release pinned to the first commit'
        def client = Mock(RegistryClient)
        def release = new PipelineRelease().version('1.0.0').gitRevision('1.0.0').commitId(v1)
        client.getPipeline('acme/hello') >> new Pipeline().repositoryUrl("file:${bareDir}".toString()).latest(release)
        client.getPipelineRelease('acme/hello', '1.0.0') >> release
        client.listPipelineReleases('acme/hello') >> new ListPipelineReleasesResponse().releases([new PipelineReleaseSummary().version('1.0.0').status(PipelineReleaseStatus.PUBLISHED)])

        when:
        def cmd = runCmd(registryClient: client, hubProvider: 'registry.nextflow.io')
        def scriptFile = cmd.getScriptFile0('acme/hello')

        then: 'the release is cached under its registry name'
        scriptFile.main.text.contains("println 'v1'")
        scriptFile.revisionInfo.commitId == v1
        scriptFile.projectName == 'acme/hello'
        folder.resolve('assets/.repos/acme/hello/bare').exists()

        when: 'it runs offline by its registry name'
        cmd = runCmd(hubProvider: 'registry.nextflow.io', offline: true, revision: v1)
        scriptFile = cmd.getScriptFile0('acme/hello')

        then:
        scriptFile.main.text.contains("println 'v1'")

        when: 'it runs offline with a registry version that is not a Git tag'
        scriptFile = runCmd(hubProvider: 'registry.nextflow.io', offline: true, revision: '1.0.0').getScriptFile0('acme/hello')

        then: 'the version is a tag of the registry repository'
        scriptFile.revisionInfo.commitId == v1

        when: 'it runs offline without a revision'
        scriptFile = runCmd(hubProvider: 'registry.nextflow.io', offline: true).getScriptFile0('acme/hello')

        then: 'it runs the latest version it ran before'
        scriptFile.revisionInfo.commitId == v1
    }

    def 'should get a new registry version with pull -all and run it offline' () {
        given: 'a Git repository with release 1.0.0'
        def folder = tempDir.getRoot()
        AssetManager.root = folder.resolve('assets').toFile()
        def source = Files.createDirectories(folder.resolve('src'))
        def git = Git.init().setDirectory(source.toFile()).call()
        source.resolve('main.nf').text = "println '1.0.0'"
        git.add().addFilepattern('.').call()
        def c1 = git.commit().setSign(false).setMessage('1.0.0').call().name()
        def releases = [new PipelineRelease().version('1.0.0').gitRevision('v1.0.0').commitId(c1)]
        def client = Mock(RegistryClient)
        client.getPipeline('acme/next') >> { new Pipeline().repositoryUrl("file:${source}".toString()).latest(releases.last()) }
        client.getPipelineRelease('acme/next', _) >> { args -> releases.find { it.version == args[1] } }
        client.listPipelineReleases('acme/next') >> { new ListPipelineReleasesResponse().releases(releases.collect { new PipelineReleaseSummary().version(it.version).status(PipelineReleaseStatus.PUBLISHED) }) }

        when: 'the latest version runs'
        def main = runCmd(registryClient: client, hubProvider: 'registry.nextflow.io').getScriptFile0('acme/next').main.text

        then:
        main == "println '1.0.0'"

        when: 'release 2.0.0 is published, and `pull -all` runs in a new process'
        source.resolve('main.nf').text = "println '2.0.0'"
        git.add().addFilepattern('.').call()
        releases << new PipelineRelease().version('2.0.0').gitRevision('v2.0.0').commitId(git.commit().setSign(false).setMessage('2.0.0').call().name())
        git.close()
        RegistryRepositoryProvider.forget()
        RegistryRepositoryProvider.register('registry.nextflow.io', client)
        def pull = new CmdPull(all: true)
        pull.launcher = Mock(Launcher) { getOptions() >> null }
        pull.run()

        then: 'an offline run without a version gets it'
        runCmd(hubProvider: 'registry.nextflow.io', offline: true).getScriptFile0('acme/next').main.text == "println '2.0.0'"

        cleanup:
        RegistryRepositoryProvider.forget()
        // `pull` starts the plugin system, which other specs start again
        Plugins.stop()
    }

    def 'should fetch an older registry version only when requested' () {
        given: 'a Git repository with releases 1.0.0 and 2.0.0'
        def folder = tempDir.getRoot()
        AssetManager.root = folder.resolve('assets').toFile()
        def source = Files.createDirectories(folder.resolve('src'))
        def git = Git.init().setDirectory(source.toFile()).call()
        def releases = ['1.0.0', '2.0.0'].collect { v ->
            source.resolve('main.nf').text = "println '${v}'"
            git.add().addFilepattern('.').call()
            new PipelineRelease().version(v).gitRevision("v${v}").commitId(git.commit().setSign(false).setMessage(v).call().name())
        }
        git.close()
        def client = Mock(RegistryClient)
        client.getPipeline('acme/next') >> new Pipeline().repositoryUrl("file:${source}".toString()).latest(releases.last())
        client.getPipelineRelease('acme/next', _) >> { args -> releases.find { it.version == args[1] } }
        client.listPipelineReleases('acme/next') >> new ListPipelineReleasesResponse().releases(releases.collect { new PipelineReleaseSummary().version(it.version).status(PipelineReleaseStatus.PUBLISHED) })
        def tags = { Git.open(RegistryRepositoryProvider.repository('acme/next').toFile()).withCloseable { it.tagList().call()*.name.collect { Repository.shortenRefName(it) } } }

        when: 'the latest version runs'
        def main = runCmd(registryClient: client, hubProvider: 'registry.nextflow.io').getScriptFile0('acme/next').main.text

        then: 'only the latest version is fetched'
        main == "println '2.0.0'"
        tags() == ['2.0.0']

        when: 'the older version runs in a new process'
        RegistryRepositoryProvider.forget()
        main = runCmd(registryClient: client, hubProvider: 'registry.nextflow.io', revision: '1.0.0').getScriptFile0('acme/next').main.text

        then: 'the older version is added next to the latest'
        main == "println '1.0.0'"
        tags() == ['1.0.0', '2.0.0']

        cleanup:
        RegistryRepositoryProvider.forget()
    }

    def 'should fail offline for an uncached registry pipeline' () {
        given:
        AssetManager.root = tempDir.getRoot().resolve('assets').toFile()

        when:
        runCmd(hubProvider: 'registry.nextflow.io', offline: true).getScriptFile0('acme/hello')

        then:
        def e = thrown(AbortOperationException)
        e.message == 'Unknown project `acme/hello:latest` -- NOTE: automatic download from remote repositories is disabled'
    }

    def 'should look up the registry only for a registry address' () {
        given:
        def client = Mock(RegistryClient)
        def cmd = runCmd(registryClient: client, hubProvider: HUB)

        when:
        def result = cmd.registryLookup(NAME)

        then:
        (LOOKUP ? 1 : 0) * client.getPipeline('nf-core/rnaseq') >> new Pipeline().repositoryUrl('https://github.com/nf-core/rnaseq')
            .latest(new PipelineRelease().version('3.14.0').commitId('abc123'))
        (result != null) == LOOKUP

        where:
        NAME             | HUB                    | LOOKUP
        'nf-core/rnaseq' | null                   | false
        'nf-core/rnaseq' | 'registry.nextflow.io' | true
    }

    def 'should not fall back to Git for a registry address' () {
        given:
        def client = Mock(RegistryClient)
        client.getPipeline('nf-core/rnaseq') >> { throw new RegistryException('Not found', 404) }

        when:
        runCmd(registryClient: client, hubProvider: 'registry.nextflow.io').registryLookup('nf-core/rnaseq')

        then:
        def e = thrown(AbortOperationException)
        e.message.contains('not found in the registry')
    }

    def 'should run a bundle release, offline too' () {
        given:
        def folder = tempDir.getRoot()
        AssetManager.root = folder.resolve('assets').toFile()
        def src = folder.resolve('src')
        Files.createDirectories(src)
        src.resolve('main.nf').text = "println 'bundle'"
        src.resolve('bin').toFile().mkdirs()
        src.resolve('bin/run.sh').text = 'echo'
        src.resolve('bin/run.sh').toFile().setExecutable(true)
        def bundle = folder.resolve('p.tar.gz')
        def checksum = PipelineBundle.create(src, bundle)
        def client = Mock(RegistryClient)
        def release = new PipelineRelease().version('1.0.0').artifact(new PipelineArtifact().checksum(checksum))
        client.getPipeline('acme/hello') >> new Pipeline().latest(release)
        client.getPipelineRelease('acme/hello', '1.0.0') >> release
        client.listPipelineReleases('acme/hello') >> new ListPipelineReleasesResponse().releases([new PipelineReleaseSummary().version('1.0.0').status(PipelineReleaseStatus.PUBLISHED)])
        client.downloadPipelineRelease('acme/hello', '1.0.0', _ as Path) >> { args -> Files.copy(bundle, args[2] as Path, StandardCopyOption.REPLACE_EXISTING); null }

        when:
        def scriptFile = runCmd(registryClient: client, hubProvider: 'registry.nextflow.io').getScriptFile0('acme/hello')

        then:
        scriptFile.main.text == "println 'bundle'"
        Files.isExecutable(scriptFile.main.parent.resolve('bin/run.sh'))

        when:
        def offline = runCmd(hubProvider: 'registry.nextflow.io', offline: true, revision: '1.0.0').getScriptFile0('acme/hello')

        then: 'the same bundle gives the same commit'
        offline.revisionInfo.commitId == scriptFile.revisionInfo.commitId
    }

    /** A run command with a launcher, so that it can read the registry config */
    private CmdRun runCmd(Map opts = [:]) {
        final cmd = new CmdRun(opts)
        cmd.launcher = Mock(Launcher) { getOptions() >> null }
        return cmd
    }

    private static <T extends CmdRun> T withFakeEnv(T cmd) {
        final field = CmdRun.getDeclaredField('sysEnv')
        field.setAccessible(true)
        field.set(cmd, [FAKE_SECRET: 's3cr3t-canary'])
        return cmd
    }

    def 'should not render the environment in the iteration name #CMD' () {
        expect:
        CMD.toString() == EXPECTED
        "$CMD".toString() == EXPECTED
        and:
        !specificationContext.currentIteration.displayName.contains('s3cr3t-canary')
        !specificationContext.currentIteration.displayName.contains('sysEnv')

        where:
        CMD                                                        | EXPECTED
        withFakeEnv(new CmdRun(args: ['hello'], params: [foo: 1])) | 'CmdRun[name=run]'
    }

}
