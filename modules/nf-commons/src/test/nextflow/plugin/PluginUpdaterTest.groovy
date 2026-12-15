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

package nextflow.plugin

import nextflow.util.CacheHelper

import java.nio.file.FileVisitResult
import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.SimpleFileVisitor
import java.nio.file.attribute.BasicFileAttributes
import java.util.zip.ZipEntry
import java.util.zip.ZipOutputStream

import nextflow.BuildInfo
import nextflow.SysEnv
import nextflow.config.RegistryConfig
import com.github.zafarkhaja.semver.Version
import org.pf4j.Plugin
import org.pf4j.DefaultPluginDescriptor
import org.pf4j.PluginRuntimeException
import org.pf4j.PluginState
import org.pf4j.PluginWrapper
import org.pf4j.update.DefaultUpdateRepository
import org.pf4j.update.PluginInfo
import org.pf4j.update.UpdateRepository
import com.github.tomakehurst.wiremock.junit.WireMockRule
import org.junit.Rule
import spock.lang.Specification
import spock.lang.Unroll

import static com.github.tomakehurst.wiremock.client.WireMock.*
/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class PluginUpdaterTest extends Specification {

    @Rule
    WireMockRule wiremock = new WireMockRule(0)

    private static final String PLUGIN_ID = 'my-plugin'

    static class FooPlugin extends Plugin {
        FooPlugin(PluginWrapper wrapper) {
            super(wrapper)
        }
    }

    static class MockPlugin {
        String version
        Path path
        Path zip
    }

    /**
     * Prefetch repository that only knows the metadata it was asked for,
     * like {@link HttpPluginRepository}.
     */
    static class LazyRepository implements PrefetchUpdateRepository {
        @Delegate(excludes = ['getPlugins', 'getPlugin', 'refresh'])
        DefaultUpdateRepository index
        Map<String, PluginInfo> plugins = [:]
        List<String> fetched = []
        List<List<PluginRef>> prefetched = []

        void prefetch(List<PluginRef> refs) {
            prefetched << refs
            refs.each { getPlugin(it.id) }
        }

        Map<String, PluginInfo> getPlugins() { plugins }

        PluginInfo getPlugin(String id) {
            if( !plugins.containsKey(id) && index.getPlugin(id) ) {
                fetched << id
                plugins.put(id, index.getPlugin(id))
            }
            return plugins.get(id)
        }

        void refresh() {}
    }

    // ---------------------------

    def 'should install a plugin' () {
        given:
        def PLUGIN = 'my-plugin-1.0.0'
        def folder = Files.createTempDirectory('test')
        and:
        def remote = remoteRepository(folder.resolve('repo'), ['1.0.0', '2.0.0'])
        and:
        def local = localCache(folder.resolve('plugins'), [])
        def manager = new LocalPluginManager(local)
        def updater = jsonUpdater(manager, local, remote)

        when:
        updater.installPlugin( PLUGIN_ID, '1.0.0' )

        then:
        manager.getPlugin(PLUGIN_ID).plugin.class == FooPlugin.class
        manager.getPlugin(PLUGIN_ID).descriptor.getPluginId() == PLUGIN_ID
        manager.getPlugin(PLUGIN_ID).descriptor.getVersion() == '1.0.0'
        and:
        local.resolve(PLUGIN).exists()
        local.resolve(PLUGIN).isDirectory()
        local.resolve(PLUGIN).resolve('MANIFEST.MF').isFile()
        and:
        manager.localRoot.resolve(PLUGIN).exists()
        manager.localRoot.resolve(PLUGIN).isLink()
        manager.localRoot.resolve(PLUGIN).resolve('MANIFEST.MF').text == local.resolve(PLUGIN).resolve('MANIFEST.MF').text

        cleanup:
        folder?.deleteDir()
    }

    def 'should install namespaced plugins next to unscoped ones' () {
        given:
        def folder = Files.createTempDirectory('test')
        def repo = Files.createDirectory(folder.resolve('repo'))
        def foo1 = createPlugin(repo, '1.0.0', 'org1/nf-foo'); foo1.zip = zipDir(foo1.path)
        def foo2 = createPlugin(repo, '1.0.0', 'org2/nf-foo'); foo2.zip = zipDir(foo2.path)
        def bar = createPlugin(repo, '1.0.0'); bar.zip = zipDir(bar.path)
        def index = repo.resolve('plugins.json')
        index.text = """
            [{ "id": "org1/nf-foo", "releases": [ {"version": "1.0.0", "date": "Jun 25, 2020 9:58:35 PM", "url": "file:${foo1.zip}"} ]},
             { "id": "org2/nf-foo", "releases": [ {"version": "1.0.0", "date": "Jun 25, 2020 9:58:35 PM", "url": "file:${foo2.zip}"} ]},
             { "id": "${PLUGIN_ID}", "releases": [ {"version": "1.0.0", "date": "Jun 25, 2020 9:58:35 PM", "url": "file:${bar.zip}"} ]}]
            """
        and:
        def local = localCache(folder.resolve('plugins'), [])
        def manager = new LocalPluginManager(local)
        def updater = jsonUpdater(manager, local, index.toUri().toURL())

        when:
        def ok1 = updater.installPlugin('org1/nf-foo', '1.0.0')
        def ok2 = updater.installPlugin('org2/nf-foo', '1.0.0')
        def ok3 = updater.installPlugin(PLUGIN_ID, '1.0.0')

        then:
        ok1 && ok2 && ok3
        manager.getPlugin('org1/nf-foo').pluginState == PluginState.STARTED
        manager.getPlugin('org2/nf-foo').pluginState == PluginState.STARTED
        local.resolve('org1~nf-foo-1.0.0').resolve('MANIFEST.MF').isFile()
        local.resolve('org2~nf-foo-1.0.0').resolve('MANIFEST.MF').isFile()
        manager.localRoot.resolve('org1~nf-foo-1.0.0').isLink()
        manager.localRoot.resolve('org2~nf-foo-1.0.0').isLink()
        local.resolve("${PLUGIN_ID}-1.0.0").isDirectory()
        manager.getPlugin('org1/nf-foo').descriptor.pluginId == 'org1/nf-foo'
        manager.getPlugin('org2/nf-foo').descriptor.pluginId == 'org2/nf-foo'
        manager.localRoot.resolve("${PLUGIN_ID}-1.0.0").isLink()

        cleanup:
        folder?.deleteDir()
    }

    @Unroll
    def 'should use a flat lock file name' () {
        expect:
        new PluginUpdater(new CustomPluginManager()).lockFile(ID, '1.0.0').name == EXPECTED
        where:
        ID              | EXPECTED
        'myorg/nf-foo'  | 'nextflow-plugin-myorg~nf-foo-1.0.0.lock'
        'nf-foo'        | 'nextflow-plugin-nf-foo-1.0.0.lock'
    }

    def 'should install a namespaced plugin from another repository when the registry refuses it' () {
        given:
        def folder = Files.createTempDirectory('test')
        def repo = Files.createDirectory(folder.resolve('repo'))
        def plugin = createPlugin(repo, '1.0.0', 'myorg/nf-foo'); plugin.zip = zipDir(plugin.path)
        def index = repo.resolve('plugins.json')
        index.text = """
            [{ "id": "myorg/nf-foo", "releases": [ {"version": "1.0.0", "date": "Jun 25, 2020 9:58:35 PM", "url": "file:${plugin.zip}"} ]}]
            """
        wiremock.stubFor(get(urlPathEqualTo('/v1/plugins/dependencies')).willReturn(aResponse().withStatus(400).withBody("Plugin id 'myorg/nf-foo' is invalid")))
        and:
        def local = localCache(folder.resolve('plugins'), [])
        def manager = new LocalPluginManager(local)
        def updater = new PluginUpdater(manager, local, new URL("http://localhost:${wiremock.port()}/"), false)
        updater.addRepository(new DefaultUpdateRepository('extra', index.toUri().toURL()))
        updater.prefetchMetadata([new PluginRef('myorg/nf-foo', '1.0.0')])

        when:
        def installed = updater.installPlugin('myorg/nf-foo', '1.0.0')

        then:
        installed
        manager.getPlugin('myorg/nf-foo').pluginState == PluginState.STARTED
        local.resolve('myorg~nf-foo-1.0.0').isDirectory()

        when: 'the other repository has the plugin but not the version'
        updater.installPlugin('myorg/nf-foo', '>=2.0.0')
        then: 'the registry refusal is not given as the reason'
        def e = thrown(IllegalStateException)
        e.message == 'Cannot find version of myorg/nf-foo plugin matching >=2.0.0'

        cleanup:
        folder?.deleteDir()
    }

    def 'should install a namespaced plugin from the second registry when the first refuses it' () {
        given:
        def folder = Files.createTempDirectory('test')
        def repo = Files.createDirectory(folder.resolve('repo'))
        def plugin = createPlugin(repo, '1.0.0', 'myorg/nf-foo'); plugin.zip = zipDir(plugin.path)
        wiremock.stubFor(get(urlPathEqualTo('/v1/plugins/dependencies')).willReturn(aResponse().withStatus(400).withBody("Plugin id 'myorg/nf-foo' is invalid")))
        wiremock.stubFor(get(urlPathEqualTo('/new/v1/plugins/dependencies')).willReturn(aResponse().withStatus(200).withBody("""
            { "plugins": [ { "id": "myorg/nf-foo", "releases": [ { "version": "1.0.0", "url": "file:${plugin.zip}", "date": "2025-03-21T10:40:36Z" } ] } ] }
            """)))
        and:
        def local = localCache(folder.resolve('plugins'), [])
        def manager = new LocalPluginManager(local)
        def updater = new PluginUpdater(manager, local, new URL("http://localhost:${wiremock.port()}/"), false)
        updater.addRepository(new HttpPluginRepository('new', URI.create("http://localhost:${wiremock.port()}/new/")))
        updater.prefetchMetadata([new PluginRef('myorg/nf-foo', '1.0.0')])

        when:
        def installed = updater.installPlugin('myorg/nf-foo', '1.0.0')

        then:
        installed
        manager.getPlugin('myorg/nf-foo').pluginState == PluginState.STARTED
        local.resolve('myorg~nf-foo-1.0.0').isDirectory()

        cleanup:
        folder?.deleteDir()
    }

    def 'should install a plugin depending on a non-core plugin' () {
        given:
        def folder = Files.createTempDirectory('test')
        def repo = Files.createDirectory(folder.resolve('repo'))
        and:
        // the dependency is a registry plugin, NOT one of the nextflow core plugins
        def dep = createPlugin(repo, '0.7.1', 'dep-plugin')
        dep.zip = zipDir(dep.path)
        and:
        def main = createPlugin(repo, '1.0.0', PLUGIN_ID, 'dep-plugin@0.7.1')
        main.zip = zipDir(main.path)
        and:
        def index = repo.resolve('plugins.json')
        index.text = """
            [{ "id": "dep-plugin", "description": "Test dependency", "releases": [
                 {"version": "0.7.1", "date": "Jun 25, 2020 9:58:35 PM", "url": "file:${dep.zip}"} ]},
             { "id": "$PLUGIN_ID", "description": "Test plugin", "releases": [
                 {"version": "1.0.0", "date": "Jun 25, 2020 9:58:35 PM", "url": "file:${main.zip}"} ]}]
            """
        and:
        def local = Files.createDirectory(folder.resolve('plugins'))
        def manager = new LocalPluginManager(local)
        def updater = jsonUpdater(manager, local, index.toUri().toURL())

        when:
        updater.installPlugin(PLUGIN_ID, '1.0.0')

        then:
        noExceptionThrown()
        and:
        manager.getPlugin('dep-plugin').descriptor.version == '0.7.1'
        manager.getPlugin(PLUGIN_ID).descriptor.version == '1.0.0'

        cleanup:
        folder?.deleteDir()
    }

    def 'should install registry plugins alongside locally built plugins in dev mode' () {
        given:
        def folder = Files.createTempDirectory('test')
        def repo = Files.createDirectory(folder.resolve('repo'))
        and:
        // a locally built plugin, using the dev build layout
        def devRoot = folder.resolve('dev')
        def devManifest = devRoot.resolve('dev-plugin/build/classes/groovy/main/META-INF/MANIFEST.MF')
        devManifest.parent.mkdirs()
        devManifest.text = """\
                Manifest-Version: 1.0
                Plugin-Class: ${FooPlugin.class.getName()}
                Plugin-Id: dev-plugin
                Plugin-Version: 1.0.0
                """.stripIndent()
        devManifest.parent.resolveSibling('dev-marker.txt').text = 'dev'
        and:
        // a registry plugin that depends on the locally built plugin
        def main = createPlugin(repo, '1.0.0', PLUGIN_ID, 'dev-plugin@>=1.0.0')
        Files.createDirectory(main.path.resolve('classes')).resolve('marker.txt').text = 'registry'
        main.zip = zipDir(main.path)
        def index = repo.resolve('plugins.json')
        index.text = """
            [{ "id": "$PLUGIN_ID", "description": "Test plugin", "releases": [
                 {"version": "1.0.0", "date": "Jun 25, 2020 9:58:35 PM", "url": "file:${main.zip}"} ]}]
            """
        and:
        def store = Files.createDirectory(folder.resolve('plugins'))
        System.setProperty('pf4j.mode', 'development')
        def manager = new DevPluginManager(devRoot)
        manager.loadPlugins()
        def updater = jsonUpdater(manager, store, index.toUri().toURL())

        expect:
        // the locally built plugin is used regardless of the requested version
        updater.isAlreadyInstalled(PluginRef.parse('dev-plugin@9.9.9'))
        !updater.isAlreadyInstalled(PluginRef.parse("$PLUGIN_ID@1.0.0"))

        when:
        updater.prepareAndStart('dev-plugin', null)
        updater.prepareAndStart(PLUGIN_ID, '1.0.0')

        then:
        manager.getPlugin('dev-plugin').pluginPath == devRoot.resolve('dev-plugin')
        manager.getPlugin('dev-plugin').pluginState == PluginState.STARTED
        manager.getPlugin('dev-plugin').pluginClassLoader.getResource('dev-marker.txt') != null
        and:
        manager.getPlugin(PLUGIN_ID).pluginPath == store.resolve("$PLUGIN_ID-1.0.0")
        manager.getPlugin(PLUGIN_ID).pluginState == PluginState.STARTED
        manager.getPlugin(PLUGIN_ID).pluginClassLoader.getResource('marker.txt') != null

        cleanup:
        System.clearProperty('pf4j.mode')
        folder?.deleteDir()
    }

    def 'should not download core plugins in dev mode' () {
        given:
        def folder = Files.createTempDirectory('test')
        def repo = Files.createDirectory(folder.resolve('repo'))
        def devRoot = Files.createDirectory(folder.resolve('dev'))
        def store = Files.createDirectory(folder.resolve('plugins'))
        and:
        def core = createPlugin(repo, '1.0.0', PLUGIN_ID)
        core.zip = zipDir(core.path)
        def index = repo.resolve('plugins.json')
        index.text = """
            [{ "id": "$PLUGIN_ID", "description": "Test plugin", "releases": [
                 {"version": "1.0.0", "date": "Jun 25, 2020 9:58:35 PM", "url": "file:${core.zip}"} ]}]
            """
        and:
        System.setProperty('pf4j.mode', 'development')
        def manager = new DevPluginManager(devRoot)
        manager.loadPlugins()
        def updater = jsonUpdater(manager, store, index.toUri().toURL())
        updater.@defaultPlugins = new DefaultPlugins(plugins: [(PLUGIN_ID): new PluginRef(PLUGIN_ID, '1.0.0')])

        when:
        updater.prepareAndStart(PLUGIN_ID, '1.0.0')

        then:
        def e = thrown(UnsupportedOperationException)
        e.message.contains("Core plugin $PLUGIN_ID is not available in dev mode")
        and:
        !Files.exists(store.resolve("$PLUGIN_ID-1.0.0"))

        cleanup:
        System.clearProperty('pf4j.mode')
        folder?.deleteDir()
    }

    def 'should fetch metadata for a missing dependency of an installed plugin' () {
        given:
        def folder = Files.createTempDirectory('test')
        def repo = folder.resolve('repo'); repo.mkdirs()
        def dep = createPlugin(repo, '0.7.1', 'dep-plugin')
        dep.zip = zipDir(dep.path)
        def index = repo.resolve('plugins.json')
        index.text = """
            [{ "id": "dep-plugin", "description": "Test dependency", "releases": [
                 {"version": "0.7.1", "date": "Jun 25, 2020 9:58:35 PM", "url": "file:${dep.zip}"} ]}]
            """
        and:
        // the main plugin is installed, its dependency is not
        def local = Files.createDirectory(folder.resolve('plugins'))
        createPlugin(local, '1.0.0', PLUGIN_ID, "dep-plugin@${DEP_VERSION}")
        def manager = new LocalPluginManager(local)
        def updater = jsonUpdater(manager, local, index.toUri().toURL())
        def lazy = new LazyRepository(index: new DefaultUpdateRepository('test', index.toUri().toURL()))
        updater.setRepositories([lazy])

        when:
        // the prefetch is skipped because the requested plugin is already installed
        updater.prefetchMetadata([PluginRef.parse("${PLUGIN_ID}@1.0.0")])
        then:
        lazy.fetched == []

        when:
        updater.prepareAndStart(PLUGIN_ID, '1.0.0')
        then:
        lazy.fetched == ['dep-plugin']
        manager.getPlugin('dep-plugin').descriptor.version == '0.7.1'
        manager.getPlugin(PLUGIN_ID).descriptor.version == '1.0.0'

        cleanup:
        folder?.deleteDir()

        where:
        DEP_VERSION << ['0.7.1', '>=0.7.0']
    }

    def 'should fetch metadata for a pinned plugin that was not prefetched' () {
        given:
        def folder = Files.createTempDirectory('test')
        def repo = folder.resolve('repo'); repo.mkdirs()
        def plugin = createPlugin(repo, '1.0.0')
        plugin.zip = zipDir(plugin.path)
        def index = createRepositoryIndex(repo, [plugin])
        and:
        def local = Files.createDirectory(folder.resolve('plugins'))
        def manager = new LocalPluginManager(local)
        def updater = jsonUpdater(manager, local, index.toUri().toURL())
        def lazy = new LazyRepository(index: new DefaultUpdateRepository('test', index.toUri().toURL()))
        updater.setRepositories([lazy])

        when:
        // e.g. a core plugin dependency, which is pinned to the default version
        updater.installPlugin(PLUGIN_ID, '1.0.0')
        then:
        lazy.fetched == [PLUGIN_ID]
        manager.getPlugin(PLUGIN_ID).descriptor.version == '1.0.0'

        cleanup:
        folder?.deleteDir()
    }

    def 'should fetch metadata when updating a plugin that was not prefetched' () {
        given:
        def folder = Files.createTempDirectory('test')
        def repo = folder.resolve('repo'); repo.mkdirs()
        def plugin = createPlugin(repo, '2.0.0')
        plugin.zip = zipDir(plugin.path)
        def index = createRepositoryIndex(repo, [plugin])
        and:
        // version 1.0.0 is installed and started
        def local = Files.createDirectory(folder.resolve('plugins'))
        createPlugin(local, '1.0.0')
        def manager = new LocalPluginManager(local)
        def updater = jsonUpdater(manager, local, index.toUri().toURL())
        def lazy = new LazyRepository(index: new DefaultUpdateRepository('test', index.toUri().toURL()))
        updater.setRepositories([lazy])
        updater.installPlugin(PLUGIN_ID, '1.0.0')

        when:
        updater.updatePlugin(PLUGIN_ID, '2.0.0')
        then:
        lazy.fetched == [PLUGIN_ID]
        manager.getPlugin(PLUGIN_ID).descriptor.version == '2.0.0'

        cleanup:
        folder?.deleteDir()
    }

    def 'should detect already-installed pinned plugin from the on-disk store' () {
        given:
        def folder = Files.createTempDirectory('test')
        and:
        def remote = remoteRepository(folder.resolve('repo'), ['1.0.0'])
        and:
        def local = localCache(folder.resolve('plugins'), ['1.0.0'])
        def manager = new LocalPluginManager(local)
        def updater = jsonUpdater(manager, local, remote)

        expect:
        // at prefetch time the local plugins have NOT been loaded into the manager yet
        manager.getPlugin(PLUGIN_ID) == null
        and:
        // pinned + present in the store -> already installed, no remote metadata needed
        updater.isAlreadyInstalled(PluginRef.parse('my-plugin@1.0.0'))
        and:
        // pinned but a different version is not installed
        !updater.isAlreadyInstalled(PluginRef.parse('my-plugin@9.9.9'))
        and:
        // unpinned spec always needs remote metadata to resolve the latest release
        !updater.isAlreadyInstalled(PluginRef.parse('my-plugin'))

        cleanup:
        folder?.deleteDir()
    }

    def 'should update a plugin' () {
        given:
        def folder = Files.createTempDirectory('test')
        and:
        def remote = remoteRepository(folder.resolve('repo'), ['1.0.0', '2.0.0'])
        and:
        def local = localCache(folder.resolve('plugins'), [])
        and:
        def manager = new LocalPluginManager(local)
        def updater = jsonUpdater(manager, local, remote)

        when:
        updater.installPlugin(PLUGIN_ID, '1.0.0')
        then:
        manager.getPlugin(PLUGIN_ID).plugin.class == FooPlugin.class
        manager.getPlugin(PLUGIN_ID).descriptor.getPluginId() == PLUGIN_ID
        manager.getPlugin(PLUGIN_ID).descriptor.getVersion() == '1.0.0'
        and:
        local.resolve('my-plugin-1.0.0').exists()
        local.resolve('my-plugin-1.0.0').isDirectory()

        when:
        updater.updatePlugin( PLUGIN_ID, '2.0.0' )
        then:
        manager.localRoot.resolve('my-plugin-2.0.0').exists()
        !manager.localRoot.resolve('my-plugin-1.0.0').exists()
        and:
        local.resolve('my-plugin-1.0.0').exists()
        local.resolve('my-plugin-2.0.0').exists()
        and:
        manager.getPlugin(PLUGIN_ID).plugin.class == FooPlugin.class
        manager.getPlugin(PLUGIN_ID).descriptor.getPluginId() == PLUGIN_ID
        manager.getPlugin(PLUGIN_ID).descriptor.getVersion() == '2.0.0'

        cleanup:
        folder?.deleteDir()
    }


    def 'should not download existing plugin' () {
        given:
        def folder = Files.createTempDirectory('test')
        and:
        def remote = remoteRepository(folder.resolve('repo'), ['1.0.0', '2.0.0'])
        and:
        def local = localCache(folder.resolve('plugins'), [])
        and:
        def manager = new LocalPluginManager(local)
        def updater = jsonUpdater(manager, local, remote)

        when:
        updater.installPlugin(PLUGIN_ID, '1.0.0')
        then:
        manager.getPlugin(PLUGIN_ID).plugin.class == FooPlugin.class
        manager.getPlugin(PLUGIN_ID).descriptor.getPluginId() == PLUGIN_ID
        manager.getPlugin(PLUGIN_ID).descriptor.getVersion() == '1.0.0'
        and:
        local.resolve('my-plugin-1.0.0').exists()
        local.resolve('my-plugin-1.0.0').isDirectory()
        and:
        manager.localRoot.resolve('my-plugin-1.0.0').exists()
        manager.localRoot.resolve('my-plugin-1.0.0').isLink()

        when:
        updater.updatePlugin( PLUGIN_ID, '2.0.0' )
        then:
        manager.localRoot.resolve('my-plugin-2.0.0').exists()
        !manager.localRoot.resolve('my-plugin-1.0.0').exists()
        and:
        local.resolve('my-plugin-1.0.0').exists()
        local.resolve('my-plugin-2.0.0').exists()
        and:
        manager.getPlugin(PLUGIN_ID).plugin.class == FooPlugin.class
        manager.getPlugin(PLUGIN_ID).descriptor.getPluginId() == PLUGIN_ID
        manager.getPlugin(PLUGIN_ID).descriptor.getVersion() == '2.0.0'

        cleanup:
        folder?.deleteDir()
    }


    def 'resolve plugin version from range' () {
        given:
        def folder = Files.createTempDirectory('test')
        and:
        def remote = remoteRepository(folder.resolve('repo'), ['1.2.0', '1.2.3', '2.0.0'])
        and:
        def local = localCache(folder.resolve('plugins'), [])
        and:
        def manager = new LocalPluginManager(local)
        def updater = jsonUpdater(manager, local, remote)

        when:
        def success = updater.installPlugin(PLUGIN_ID, '~1.2.0')
        then:
        success
        and:
        manager.getPlugin(PLUGIN_ID).plugin.class == FooPlugin.class
        manager.getPlugin(PLUGIN_ID).descriptor.getPluginId() == PLUGIN_ID
        manager.getPlugin(PLUGIN_ID).descriptor.getVersion() == '1.2.3'
        and:
        local.resolve('my-plugin-1.2.3').exists()
        local.resolve('my-plugin-1.2.3').isDirectory()
        local.resolve('my-plugin-1.2.3').resolve('MANIFEST.MF').isFile()

        cleanup:
        folder?.deleteDir()
    }


    def 'in offline mode, should use already downloaded plugin' () {
        given:
        def folder = Files.createTempDirectory('test')
        and:
        def remote = remoteRepository(folder.resolve('repo'), ['1.2.0', '1.2.3', '2.0.0'])
        and:
        def local = localCache(folder.resolve('plugins'), ['1.2.1', '1.2.2'])
        and:
        def manager = new LocalPluginManager(local)
        def updater = new PluginUpdater(manager, local, remote, true)

        when:
        // 1.2.1 exists in local plugin cache
        def success = updater.installPlugin(PLUGIN_ID, '1.2.1')
        then:
        success
        manager.getPlugin(PLUGIN_ID).descriptor.version == '1.2.1'

        when:
        // 2.0.0 only exists in remote repo, should shouldn't resolve
        manager.unloadPlugin(PLUGIN_ID)
        updater.installPlugin(PLUGIN_ID, '2.0.0')
        then:
        def error = thrown(PluginRuntimeException.class)
        error.message == 'Plugin my-plugin with version @2.0.0 does not exist in the repository'

        cleanup:
        folder?.deleteDir()
    }


    def 'in offline mode, resolve plugin version from range' () {
        given:
        def folder = Files.createTempDirectory('test')
        and:
        def remote = remoteRepository(folder.resolve('repo'), ['1.2.0', '1.2.3', '2.0.0'])
        and:
        def local = localCache(folder.resolve('plugins'), ['1.2.1', '1.2.2'])
        and:
        def manager = new LocalPluginManager(local)
        def updater = new PluginUpdater(manager, local, remote, true)

        when:
        // should be able to find a match in range >=1.2.1 && <2.0.0
        def success = updater.installPlugin(PLUGIN_ID, '~1.2.1')
        then:
        success
        // version should be 1.2.2 (local) not 1.2.3 (remote)
        manager.getPlugin(PLUGIN_ID).descriptor.version == '1.2.2'

        when:
        // should not be able to find a match in range >=2.0.0 && <3.0.0
        manager.unloadPlugin(PLUGIN_ID)
        updater.installPlugin(PLUGIN_ID, '~2.0.0')
        then:
        def error = thrown(IllegalStateException.class)
        error.message == 'Cannot find version of my-plugin plugin matching ~2.0.0'

        cleanup:
        folder?.deleteDir()
    }


    def 'versions with ~ should behave like +' () {
        // this test checks our understanding on ~ semver rules is correct
        when:
        def condition = "~1.2"
        then:
        Version.parse("1.2.0").satisfies(condition)
        Version.parse("1.2.1").satisfies(condition)
        Version.parse("1.2.2").satisfies(condition)
        !Version.parse("1.3.0").satisfies(condition)

        when:
        condition = "~1.2.1"
        then:
        !Version.parse("1.2.0").satisfies(condition)
        Version.parse("1.2.1").satisfies(condition)
        Version.parse("1.2.2").satisfies(condition)
        !Version.parse("1.3.0").satisfies(condition)
    }


    def 'should find matching plugin' () {
        given:
        def folder = Files.createTempDirectory('test')
        def index = folder.resolve('plugins.json')
        index.text = """
            [
              { "id": "nf-foo", "releases": [
                  {"version": "1.4.0", "date": "Jun 25, 2020 9:58:35 PM", "url": "http://xyz"},
                  {"version": "1.5.0", "date": "Jun 25, 2020 9:58:35 PM", "url": "http://xyz", "requires": ">=${BuildInfo.version}"},
                  {"version": "1.5.1", "date": "Jun 25, 2020 9:58:35 PM", "url": "http://xyz", "requires": ">=${BuildInfo.version}"},
                  {"version": "2.0.1", "date": "Jun 25, 2020 9:58:35 PM", "url": "http://xyz", "requires": ">=${BuildInfo.version}"},
                  {"version": "3.0.0", "date": "Jun 25, 2020 9:58:35 PM", "url": "http://xyz", "requires": "99.01.0"} ]},
              { "id": "nf-bar", "releases": [] }
            ]
            """
        and:
        def updater = jsonUpdater(new CustomPluginManager(), folder, index.toUri().toURL())

        expect:
        updater.findNewestMatchingRelease('nf-foo', '1.5.0').version == '1.5.0'
        updater.findNewestMatchingRelease('nf-foo', '1.5.*').version == '1.5.1'
        updater.findNewestMatchingRelease('nf-foo', '>=2.0').version == '2.0.1'

        cleanup:
        folder?.deleteDir()
    }


    def 'should safely move plugin directory' () {
        given:
        def folder = Files.createTempDirectory('test')
        and:
        // create a plugin dir
        def source = Files.createDirectory(folder.resolve('plugin-1.0.0'))
        source.resolve('manifest.txt').text = 'Plugin-1.0.0'
        source.resolve('foo.txt').text = "I'm foo"
        source.resolve('bar.txt').text = "I'm bar"
        Files.createDirectory(source.resolve('alpha'))
        Files.createDirectory(source.resolve('alpha/beta'))
        source.resolve('alpha/one.txt').text = 'File 1'
        source.resolve('alpha/beta/two.txt').text = 'File 2'
        source.resolve('alpha/beta/three.txt').text = 'File 3'
        and:
        def target = folder.resolve('new-plugin-1.0')
        and:
        Files.createDirectory(target)
        target.resolve('foo').text = 'some content'
        and:
        def updater = new PluginUpdater(new CustomPluginManager())

        when:
        updater.safeMove0(source, target)

        then:
        Files.exists(target)
        and:
        target.resolve('manifest.txt').text == 'Plugin-1.0.0'
        target.resolve('alpha/one.txt').text == 'File 1'
        target.resolve('alpha/beta/three.txt').text == 'File 3'
        and:
        !Files.exists(source)

        cleanup:
        folder.deleteDir()
    }


    def 'should move plugin directory' () {
        given:
        def folder = Files.createTempDirectory('test')
        and:
        // create a plugin dir
        def source = Files.createDirectory(folder.resolve('plugin-1.0.0'))
        source.resolve('manifest.txt').text = 'Plugin-1.0.0'
        source.resolve('foo.txt').text = "I'm foo"
        source.resolve('bar.txt').text = "I'm bar"
        Files.createDirectory(source.resolve('alpha'))
        Files.createDirectory(source.resolve('alpha/beta'))
        source.resolve('alpha/one.txt').text = 'File 1'
        source.resolve('alpha/beta/two.txt').text = 'File 2'
        source.resolve('alpha/beta/three.txt').text = 'File 3'
        and:
        def target = folder.resolve('new-plugin-1.0')
        and:
        Files.createDirectory(target); target.resolve('foo').text = 'some content'
        and:
        def updater = new PluginUpdater(new CustomPluginManager())

        when:
        updater.safeMove(source, target)

        then:
        Files.exists(target)
        and:
        target.resolve('manifest.txt').text == 'Plugin-1.0.0'
        target.resolve('alpha/one.txt').text == 'File 1'
        target.resolve('alpha/beta/three.txt').text == 'File 3'
        and:
        !Files.exists(source)

        cleanup:
        folder.deleteDir()
    }


    @Unroll
    def 'validate should update method' () {
        given:
        def manager = new CustomPluginManager()
        def updater = new PluginUpdater(manager)
        and:
        def descriptor = new DefaultPluginDescriptor(ID, null, null, CURRENT, null, null, null)
        def wrapper = new PluginWrapper(manager, descriptor, null, null)

        expect:
        updater.shouldUpdate(ID, REQUIRED, wrapper) == EXPECT

        where:
        ID              | REQUIRED      | CURRENT | EXPECT
        'nf-amazon'     | '1.0.0'       | '1.0.0'   | false
        'nf-amazon'     | '1.0.0'       | '1.1.0'   | false
        'nf-amazon'     | '1.1.0'       | '1.0.0'   | true
    }


    def 'should use the registry api for the default repository' () {
        given:
        def folder = Files.createTempDirectory('test')
        def local = localCache(folder.resolve('plugins'), [])

        when:
        def repos = new PluginUpdater(new LocalPluginManager(local), local, new URL('http://example.com/plugins.json'), false).getRepositories()

        then:
        repos.size() == 1
        repos[0] instanceof HttpPluginRepository
        repos[0].id == 'registry'

        cleanup:
        folder?.deleteDir()
    }

    def 'should replace the default registry with the configured registries' () {
        given:
        def folder = Files.createTempDirectory('test')
        def remote = remoteRepository(folder.resolve('repo'), ['1.0.0'])
        def local = localCache(folder.resolve('plugins'), [])
        def manager = new LocalPluginManager(local)
        def updater = jsonUpdater(manager, local, remote)
        and:
        def cfg = new RegistryConfig([url: ['https://reg-a.example/api', 'https://reg-b.example/api'], apiKey: 'my-token'])

        when:
        updater.addRegistryRepos(cfg)
        def repos = updater.getRepositories()

        then: 'the default registry repo is dropped; only the configured registries remain, in order'
        repos.size() == 2
        repos[0] instanceof HttpPluginRepository
        repos[0].id == 'registry-0'
        repos[0].url.toString().startsWith('https://reg-a.example/api')
        and:
        repos[1] instanceof HttpPluginRepository
        repos[1].id == 'registry-1'
        repos[1].url.toString().startsWith('https://reg-b.example/api')
        and:
        repos*.@apiKey == ['my-token', null]

        cleanup:
        folder?.deleteDir()
    }

    def 'should send the Platform token only to the registry served by Platform' () {
        given:
        SysEnv.push([TOWER_ACCESS_TOKEN: 'tw'])
        def folder = Files.createTempDirectory('test')
        def local = localCache(folder.resolve('plugins'), [])
        def updater = new PluginUpdater(new LocalPluginManager(local), local, remoteRepository(folder.resolve('repo'), ['1.0.0']), false)

        when:
        updater.addRegistryRepos(new RegistryConfig([url: ['https://api.cloud.seqera.io/registry', RegistryConfig.DEFAULT_REGISTRY_URL]]))

        then:
        updater.getRepositories()*.@apiKey == ['tw', null]

        cleanup:
        SysEnv.pop()
        folder?.deleteDir()
    }

    def 'should download a release with the registry that serves its url' () {
        given:
        def folder = Files.createTempDirectory('test')
        def local = localCache(folder.resolve('plugins'), [])
        def updater = new PluginUpdater(new LocalPluginManager(local), local, remoteRepository(folder.resolve('repo'), ['1.0.0']), false)
        // two registries on one server: 127.0.0.1 and localhost are different hosts
        def regA = "http://127.0.0.1:${wiremock.port()}/a".toString()
        def regB = "http://localhost:${wiremock.port()}/b".toString()
        // regB is the primary registry, so only it gets the key
        updater.addRegistryRepos(new RegistryConfig([url: [regB, regA], apiKey: 'my-token']))
        and:
        wiremock.stubFor(get(urlPathEqualTo('/b/v1/plugins/dependencies')).willReturn(aResponse().withStatus(200).withBody('{ "plugins": [] }')))
        wiremock.stubFor(get(urlPathEqualTo('/a/v1/plugins/dependencies')).willReturn(aResponse().withStatus(200).withBody(
            """{ "plugins": [ { "id": "nf-x", "releases": [ { "version": "1.0.0", "url": "${regA}/nf-x-1.0.0.zip", "date": "2025-03-21T10:40:36Z" } ] } ] }""")))
        wiremock.stubFor(get(urlEqualTo('/b/nf-x-2.0.0.zip'))
            .withHeader('Authorization', equalTo('Bearer my-token'))
            .willReturn(aResponse().withStatus(200).withBody('zip-content')))

        when: 'regA has the plugin but the release is in regB, the primary'
        def file = updater.getFileDownloader('nf-x').downloadFile(new URL("${regB}/nf-x-2.0.0.zip"))

        then:
        file.text == 'zip-content'

        cleanup:
        folder?.deleteDir()
    }

    def 'should replace the default registry even when a configured url matches it' () {
        given:
        def folder = Files.createTempDirectory('test')
        def local = localCache(folder.resolve('plugins'), [])
        def manager = new LocalPluginManager(local)
        def remote = new URL('http://primary.example/api')
        def updater = new PluginUpdater(manager, local, remote, false)
        and:
        def cfg = new RegistryConfig([url: ['http://primary.example/api', 'http://other.example/api']])

        when:
        updater.addRegistryRepos(cfg)
        def repos = updater.getRepositories()

        then: 'the default registry is replaced and all configured registries are added, in order'
        repos.size() == 2
        repos*.id == ['registry-0', 'registry-1']
        repos[0].url.toString().startsWith('http://primary.example/api')
        repos[1].url.toString().startsWith('http://other.example/api')

        cleanup:
        folder?.deleteDir()
    }

    def 'should not add registry repos when offline' () {
        given:
        def folder = Files.createTempDirectory('test')
        def remote = remoteRepository(folder.resolve('repo'), ['1.0.0'])
        def local = localCache(folder.resolve('plugins'), [])
        def manager = new LocalPluginManager(local)
        def updater = new PluginUpdater(manager, local, remote, true)
        and:
        def cfg = new RegistryConfig([url: ['https://reg.example/api']])

        when:
        updater.addRegistryRepos(cfg)
        def repos = updater.getRepositories()

        then:
        repos.size() == 1
        repos[0].id == 'downloaded'

        cleanup:
        folder?.deleteDir()
    }

    def 'should be no-op when registry config is null' () {
        given:
        def folder = Files.createTempDirectory('test')
        def remote = remoteRepository(folder.resolve('repo'), ['1.0.0'])
        def local = localCache(folder.resolve('plugins'), [])
        def manager = new LocalPluginManager(local)
        def updater = jsonUpdater(manager, local, remote)
        def before = updater.getRepositories().size()

        when:
        updater.addRegistryRepos(null)

        then:
        updater.getRepositories().size() == before

        cleanup:
        folder?.deleteDir()
    }

    def 'should apply the registry config only once when invoked repeatedly' () {
        given:
        def folder = Files.createTempDirectory('test')
        def remote = remoteRepository(folder.resolve('repo'), ['1.0.0'])
        def local = localCache(folder.resolve('plugins'), [])
        def manager = new LocalPluginManager(local)
        def updater = jsonUpdater(manager, local, remote)
        and:
        def cfg = new RegistryConfig([url: ['https://reg-a.example/api', 'https://reg-b.example/api']])

        when:
        updater.addRegistryRepos(cfg)
        updater.addRegistryRepos(cfg)
        def repos = updater.getRepositories()

        then: 'the second call is a no-op: only the two configured registries remain, no duplicates'
        repos.size() == 2
        repos*.id == ['registry-0', 'registry-1']

        cleanup:
        folder?.deleteDir()
    }

    def 'should not let a later repository override the default on a version clash' () {
        given: 'the default registry (first) plus a second repository'
        def folder = Files.createTempDirectory('test')
        def defaultRepo = remoteRepository(folder.resolve('default'), ['1.0.0'])
        def extraRepo = remoteRepository(folder.resolve('extra'), ['1.0.0', '2.0.0'])
        def local = localCache(folder.resolve('plugins'), [])
        def manager = new LocalPluginManager(local)
        def updater = jsonUpdater(manager, local, defaultRepo)
        updater.addRepository(new DefaultUpdateRepository('extra', extraRepo))

        when:
        def releases = updater.getPluginsMap()['my-plugin'].releases

        then: 'first-listed (default) wins the 1.0.0 clash; the extra repo only contributes 2.0.0'
        releases.size() == 2
        releases.find { it.version == '1.0.0' }.url.contains('default')
        releases.find { it.version == '2.0.0' }.url.contains('extra')

        cleanup:
        folder?.deleteDir()
    }

    def 'should union plugin releases across registries, first-listed wins' () {
        given:
        def folder = Files.createTempDirectory('test')
        and: 'two registries serving the same plugin id with overlapping versions'
        def repoA = remoteRepository(folder.resolve('repoA'), ['1.0.0', '2.0.0'])
        def repoB = remoteRepository(folder.resolve('repoB'), ['1.5.0', '2.0.0'])
        def local = localCache(folder.resolve('plugins'), [])
        def manager = new LocalPluginManager(local)
        def updater = jsonUpdater(manager, local, repoA)
        updater.addRepository(new DefaultUpdateRepository('repo-b', repoB))

        when:
        def merged = updater.getPluginsMap()['my-plugin']
        def releases = merged.releases

        then: 'releases from both registries are unioned, de-duplicated by version'
        releases.size() == 3
        releases*.version.toSet() == ['1.0.0', '2.0.0', '1.5.0'].toSet()
        and: 'on a version clash the earlier-listed registry (repoA) wins'
        releases.find { it.version == '2.0.0' }.url.contains('repoA')
        and: 'the copied PluginInfo keeps the source repositoryId for diagnostics'
        merged.repositoryId == 'registry'

        cleanup:
        folder?.deleteDir()
    }

    // -------------------------------------------------------------------------------------
    // setup helpers

    // updater whose default registry is a pf4j JSON index
    static private PluginUpdater jsonUpdater(CustomPluginManager manager, Path store, URL index) {
        new PluginUpdater(manager, [new DefaultUpdateRepository('registry', index)] as List<UpdateRepository>, store, false)
    }

    static private URL remoteRepository(Path dir, List<String> versions) {
        Files.createDirectory(dir)

        List<MockPlugin> plugins = versions
            .collect ( version -> createPlugin(dir, version) )
            .collect { plugin ->
                plugin.zip = zipDir(plugin.path)
                plugin
            }

        return createRepositoryIndex(dir, plugins).toUri().toURL()
    }

    static private Path localCache(Path dir, List<String> versions) {
        Files.createDirectory(dir)
        versions.each { version -> createPlugin(dir, version) }
        return dir
    }

    // create a plugin 'hosted' at a digest url (eg an OCI registry)
    static private MockPlugin createDigestPlugin(Path baseDir, String ver) {
        // construct plugin as normal
        def plugin = createPlugin(baseDir, ver)
        def zipped = zipDir(plugin.path)
        // but rename the zip file to a digest-based path
        def digest = CacheHelper.hasher(zipped, CacheHelper.HashMode.SHA256).hash().toString()
        plugin.zip = zipped.resolveSibling("sha256:$digest")
        Files.move(zipped, plugin.zip)
        return plugin
    }

    static private MockPlugin createPlugin(Path baseDir, String ver, String id=PLUGIN_ID, String dependencies=null) {
        def clazz = FooPlugin.class
        def fqn = "$id-$ver".toString()
        def pluginDir = baseDir.resolve(fqn)
        pluginDir.mkdirs()

        pluginDir.resolve('file1.txt').text = 'foo'
        pluginDir.resolve('file2.txt').text = 'bar'
        pluginDir.resolve('MANIFEST.MF').text = """\
                Manifest-Version: 1.0
                Plugin-Class: ${clazz.getName()}
                Plugin-Id: $id
                Plugin-Version: $ver
                """.stripIndent() + (dependencies ? "Plugin-Dependencies: $dependencies\n" : '')

        return new MockPlugin(version: ver, path: pluginDir)
    }

    static private Path createRepositoryIndex(Path repoDir, List<MockPlugin> plugins) {
        String releases = plugins
            .collect ( p ->
                """
                {
                "version": "${p.version}",
                "date": "Jun 25, 2020 9:58:35 PM",
                "url": "file:${p.zip}"
                }
                """
            )
            .join(",")

        Path index = repoDir.resolve('plugins.json')
        index.text = """
            [{
            "id": "my-plugin",
            "description": "Test plugin",
            "releases": [${releases}]
            }]
            """
        return index
    }

    static private Path zipDir(final Path folder) throws IOException {
        def zipFilePath = folder.resolveSibling( "${folder.name}.zip" )

        try (
            FileOutputStream fos = new FileOutputStream(zipFilePath.toFile());
            ZipOutputStream zos = new ZipOutputStream(fos)
        ) {
            Files.walkFileTree(folder, new SimpleFileVisitor<Path>() {
                FileVisitResult visitFile(Path file, BasicFileAttributes attrs) throws IOException {
                    zos.putNextEntry(new ZipEntry(folder.relativize(file).toString()));
                    Files.copy(file, zos);
                    zos.closeEntry();
                    return FileVisitResult.CONTINUE;
                }

                FileVisitResult preVisitDirectory(Path dir, BasicFileAttributes attrs) throws IOException {
                    zos.putNextEntry(new ZipEntry(folder.relativize(dir).toString() + "/"));
                    zos.closeEntry();
                    return FileVisitResult.CONTINUE;
                }
            });
        }

        return zipFilePath
    }

    def 'should prefetch plugin metadata when pulling plugins' () {
        given:
        def folder = Files.createTempDirectory('test')
        def repo = Files.createDirectory(folder.resolve('repo'))
        def one = createPlugin(repo, '1.0.0', 'my-plugin'); one.zip = zipDir(one.path)
        def two = createPlugin(repo, '2.0.0', 'another-plugin'); two.zip = zipDir(two.path)
        def index = repo.resolve('plugins.json')
        index.text = """
            [{ "id": "my-plugin", "releases": [ {"version": "1.0.0", "date": "Jun 25, 2020 9:58:35 PM", "url": "file:${one.zip}"} ]},
             { "id": "another-plugin", "releases": [ {"version": "2.0.0", "date": "Jun 25, 2020 9:58:35 PM", "url": "file:${two.zip}"} ]}]
            """
        and:
        def local = localCache(folder.resolve('plugins'), [])
        def manager = new LocalPluginManager(local)
        def updater = jsonUpdater(manager, local, index.toUri().toURL())
        def lazy = new LazyRepository(index: new DefaultUpdateRepository('test', index.toUri().toURL()))
        updater.setRepositories([lazy])

        when:
        updater.pullPlugins(['my-plugin@1.0.0', 'another-plugin@2.0.0'])

        then:
        lazy.prefetched == [[new PluginRef('my-plugin', '1.0.0'), new PluginRef('another-plugin', '2.0.0')]]
        lazy.fetched == ['my-plugin', 'another-plugin']
        and:
        local.resolve('my-plugin-1.0.0').isDirectory()
        local.resolve('another-plugin-2.0.0').isDirectory()

        cleanup:
        folder?.deleteDir()
    }

    def 'should show the registry error when a plugin cannot be resolved' () {
        given:
        def folder = Files.createTempDirectory('test')
        def repo = Files.createDirectory(folder.resolve('repo'))
        def bar = createPlugin(repo, '1.0.0'); bar.zip = zipDir(bar.path)
        def query = { String ids -> "/v1/plugins/dependencies?plugins=${URLEncoder.encode(ids, 'UTF-8')}&nextflowVersion=${URLEncoder.encode(BuildInfo.version, 'UTF-8')}".toString() }
        wiremock.stubFor(get(urlEqualTo(query("${PLUGIN_ID}@1.0.0,nfx@1.0.0"))).willReturn(aResponse().withStatus(400)))
        wiremock.stubFor(get(urlEqualTo(query('nfx'))).willReturn(aResponse().withStatus(400).withBody("Plugin id 'nfx' is invalid")))
        wiremock.stubFor(get(urlEqualTo(query(PLUGIN_ID))).willReturn(aResponse().withStatus(200).withBody("""
            { "plugins": [ { "id": "${PLUGIN_ID}", "releases": [ { "version": "1.0.0", "url": "file:${bar.zip}", "date": "2025-03-21T10:40:36Z" } ] } ] }
            """)))
        and:
        def local = localCache(folder.resolve('plugins'), [])
        def manager = new LocalPluginManager(local)
        def updater = new PluginUpdater(manager, local, new URL("http://localhost:${wiremock.port()}/"), false)
        updater.prefetchMetadata([new PluginRef(PLUGIN_ID, '1.0.0'), new PluginRef('nfx', '1.0.0')])

        when:
        updater.installPlugin(PLUGIN_ID, '1.0.0')
        then:
        manager.getPlugin(PLUGIN_ID) != null

        when: 'a pinned version fails in the download'
        updater.installPlugin('nfx', '1.0.0')
        then:
        def e1 = thrown(PluginRuntimeException)
        e1.message.contains(' -- cause: Invalid response while fetching plugin metadata')
        e1.message.contains("Plugin id 'nfx' is invalid")
        e1.cause instanceof PluginRuntimeException
        e1.suppressed.size() == 1

        when: 'a version range fails in the release lookup'
        updater.installPlugin('nfx', '>=1.0.0')
        then:
        def e2 = thrown(IllegalArgumentException)
        e2.message.startsWith('Unknown plugin id: nfx -- cause: Invalid response while fetching plugin metadata')

        when: 'without a version, it fails in the latest version lookup'
        updater.installPlugin('nfx', null)
        then:
        def e3 = thrown(IllegalStateException)
        e3.message.startsWith('Cannot find latest version of nfx plugin -- cause: Invalid response while fetching plugin metadata')

        cleanup:
        folder?.deleteDir()
    }

    def 'should not give the registry error as cause when another repository has the plugin' () {
        given:
        def folder = Files.createTempDirectory('test')
        def repo = Files.createDirectory(folder.resolve('repo'))
        def index = repo.resolve('plugins.json')
        index.text = """
            [{ "id": "${PLUGIN_ID}", "releases": [ {"version": "1.0.0", "date": "Jun 25, 2020 9:58:35 PM", "url": "file:${repo.resolve('missing.zip')}"} ]}]
            """
        wiremock.stubFor(get(urlPathEqualTo('/v1/plugins/dependencies')).willReturn(aResponse().withStatus(500).withBody('Server error')))
        and:
        def local = localCache(folder.resolve('plugins'), [])
        def updater = new PluginUpdater(new LocalPluginManager(local), local, new URL("http://localhost:${wiremock.port()}/"), false)
        updater.addRepository(new DefaultUpdateRepository('extra', index.toUri().toURL()))
        updater.prefetchMetadata([new PluginRef(PLUGIN_ID, '1.0.0')])

        when:
        updater.installPlugin(PLUGIN_ID, '>=2.0.0')
        then:
        def e = thrown(IllegalStateException)
        e.message == "Cannot find version of ${PLUGIN_ID} plugin matching >=2.0.0"

        cleanup:
        folder?.deleteDir()
    }

    def 'should keep the download error when the plugin metadata is available' () {
        given:
        def folder = Files.createTempDirectory('test')
        def repo = Files.createDirectory(folder.resolve('repo'))
        def index = repo.resolve('plugins.json')
        index.text = """
            [{ "id": "${PLUGIN_ID}", "releases": [ {"version": "1.0.0", "date": "Jun 25, 2020 9:58:35 PM", "url": "file:${repo.resolve('missing.zip')}"} ]}]
            """
        wiremock.stubFor(get(urlPathEqualTo('/v1/plugins/dependencies')).willReturn(aResponse().withStatus(500).withBody('Server error')))
        and:
        def local = localCache(folder.resolve('plugins'), [])
        def updater = new PluginUpdater(new LocalPluginManager(local), local, new URL("http://localhost:${wiremock.port()}/"), false)
        updater.addRepository(new DefaultUpdateRepository('extra', index.toUri().toURL()))
        updater.prefetchMetadata([new PluginRef(PLUGIN_ID, '1.0.0')])

        when:
        updater.installPlugin(PLUGIN_ID, '1.0.0')

        then:
        def e = thrown(PluginRuntimeException)
        !e.message.contains(' -- cause: ')

        cleanup:
        folder?.deleteDir()
    }

    def 'should show the metadata error when a plugin to update is not in any repository' () {
        given:
        def folder = Files.createTempDirectory('test')
        wiremock.stubFor(get(urlPathEqualTo('/v1/plugins/dependencies')).willReturn(aResponse().withStatus(400).withBody('Plugin id my%2Fplugin is invalid')))
        def local = localCache(folder.resolve('plugins'), ['1.0.0'])
        def manager = new LocalPluginManager(local)
        manager.loadPluginFromPath(local.resolve("${PLUGIN_ID}-1.0.0"))
        def updater = new PluginUpdater(manager, local, new URL("http://localhost:${wiremock.port()}/"), false)

        when:
        updater.updatePlugin(PLUGIN_ID, '2.0.0')

        then:
        def e = thrown(PluginRuntimeException)
        e.message.startsWith("Plugin ${PLUGIN_ID} does not exist in any repository -- cause: ")
        e.message.contains('Plugin id my%2Fplugin is invalid')

        cleanup:
        folder?.deleteDir()
    }

    def 'should not reuse the metadata error of an earlier lookup' () {
        given:
        def folder = Files.createTempDirectory('test')
        wiremock.stubFor(get(urlPathEqualTo('/v1/plugins/dependencies')).willReturn(aResponse().withStatus(500).withBody('Server error')))
        def local = localCache(folder.resolve('plugins'), ['1.0.0'])
        def manager = new LocalPluginManager(local)
        manager.loadPluginFromPath(local.resolve("${PLUGIN_ID}-1.0.0"))
        def updater = new PluginUpdater(manager, local, new URL("http://localhost:${wiremock.port()}/"), false)

        when:
        updater.updatePlugin(PLUGIN_ID, '2.0.0')
        then:
        def e1 = thrown(PluginRuntimeException)
        e1.message.contains('Server error')

        when: 'the registry answers, but does not have the plugin'
        wiremock.resetAll()
        wiremock.stubFor(get(urlPathEqualTo('/v1/plugins/dependencies')).willReturn(aResponse().withStatus(200).withBody('{ "plugins": [] }')))
        updater.updatePlugin(PLUGIN_ID, '2.0.0')
        then:
        def e2 = thrown(PluginRuntimeException)
        e2.message == "Plugin ${PLUGIN_ID} does not exist in any repository"
        e2.cause == null

        cleanup:
        folder?.deleteDir()
    }
}
