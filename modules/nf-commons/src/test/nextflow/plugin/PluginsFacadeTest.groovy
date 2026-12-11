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

import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.Paths

import ch.qos.logback.classic.Level
import ch.qos.logback.classic.Logger
import ch.qos.logback.classic.spi.ILoggingEvent
import ch.qos.logback.core.read.ListAppender
import com.sun.net.httpserver.HttpServer
import nextflow.SysEnv
import nextflow.config.RegistryConfig
import nextflow.exception.AbortOperationException
import org.slf4j.LoggerFactory
import spock.lang.Specification
import spock.lang.Unroll
/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class PluginsFacadeTest extends Specification {

    def 'should setup plugins' () {
        given:
        HttpServer server = HttpServer.create(new InetSocketAddress(0), 0)
        final port = server.address.port
        server.createContext("/", new FakeIndexHandler(port))
        server.start()
        and:
        def folder = Files.createTempDirectory('test')
        def plugins = new PluginsFacade(folder)
        plugins.env = [:]
        plugins.indexUrl = "http://localhost:${port}/"

        when:
        plugins.init()
        plugins.load([plugins: [ 'nf-console@1.0.0' ]])
        then:
        folder.resolve('nf-console-1.0.0').exists()

        cleanup:
        folder?.deleteDir()
        server?.stop(0)
    }

    def 'should create plugin manager' () {
        given:
        def folder = Files.createTempDirectory('test')
        def plugins = new PluginsFacade(folder,MODE)
        expect:
        plugins.createManager(folder,EMBEDDED).class == EXPECTED

        cleanup:
        folder?.deleteDir()

        where:
        MODE    | EMBEDDED      | EXPECTED
        'dev'   | false         | DevPluginManager
        'dev'   | true          | DevPluginManager
        and:
        'prod'  | false         | LocalPluginManager
        'prod'  | true          | EmbeddedPluginManager
    }


    def 'should parse plugins config' () {
        given:
        def defaults = new DefaultPlugins(plugins: [
                'delta': new PluginRef('delta', '0.1.0'),
        ])

        def handler = new PluginsFacade(defaultPlugins: defaults)
        and:
        def cfg = [plugins: [ 'foo@1.2.3', 'bar@3.2.1', 'delta', 'omega' ]]

        when:
        final plugins = handler.parseConf(cfg)
        then:
        plugins.size() == 4
        and:
        plugins[0].id == 'foo'
        plugins[0].version == '1.2.3'
        and:
        plugins[1].id == 'bar'
        plugins[1].version == '3.2.1'
        and:
        plugins[2].id == 'delta'
        plugins[2].version == '0.1.0'
        and:
        plugins[3].id == 'omega'
        plugins[3].version == null
    }

    def 'should return plugin requirements' () {
        given:
        def defaults = new DefaultPlugins(plugins: [
                'nf-amazon': new PluginRef('nf-amazon', '0.1.0'),
                'nf-cloudcache': new PluginRef('nf-cloudcache', '0.1.0'),
                'nf-google': new PluginRef('nf-google', '0.1.0'),
                'nf-seqera': new PluginRef('nf-seqera', '0.1.0'),
                'nf-tower': new PluginRef('nf-tower', '0.1.0'),
                'nf-wave': new PluginRef('nf-wave', '0.1.0')
        ])
        and:
        def handler = new PluginsFacade(defaultPlugins: defaults, env: [:])

        when:
        def result = handler.pluginsRequirement([:])
        then:
        result == []

        when:
        handler = new PluginsFacade(defaultPlugins: defaults, env: [NXF_PLUGINS_DEFAULT:'true'])
        result = handler.pluginsRequirement([:])
        then:
        result == []

        when:
        handler = new PluginsFacade(defaultPlugins: defaults, env: [NXF_PLUGINS_DEFAULT:'true'])
        result = handler.pluginsRequirement([tower:[enabled:false]])
        then:
        result == []

        when:
        handler = new PluginsFacade(defaultPlugins: defaults, env: [NXF_PLUGINS_DEFAULT:'true'])
        result = handler.pluginsRequirement([tower:[enabled:true]])
        then:
        result == [ new PluginRef('nf-tower', '0.1.0') ]

        when:
        handler = new PluginsFacade(defaultPlugins: defaults, env: [TOWER_ACCESS_TOKEN:'xyz'])
        result = handler.pluginsRequirement([:])
        then:
        result == [ new PluginRef('nf-tower', '0.1.0') ]

        // fusion requires both nf-tower and nf-wave
        when:
        handler = new PluginsFacade(defaultPlugins: defaults, env: [NXF_PLUGINS_DEFAULT:'true'])
        result = handler.pluginsRequirement([fusion:[enabled:true]])
        then:
        result == [ new PluginRef('nf-tower', '0.1.0'), new PluginRef('nf-wave', '0.1.0')  ]

        when:
        handler = new PluginsFacade(defaultPlugins: defaults, env: [:])
        result = handler.pluginsRequirement([wave:[enabled:true]])
        then:
        result == [ new PluginRef('nf-wave', '0.1.0') ]

        when:
        handler = new PluginsFacade(defaultPlugins: defaults, env: [:])
        result = handler.pluginsRequirement([plugins: [ 'foo@1.2.3']])
        then:
        result == [ new PluginRef('foo', '1.2.3') ]

        when:
        handler = new PluginsFacade(defaultPlugins: defaults, env: [:])
        result = handler.pluginsRequirement([plugins: [ 'nf-amazon@1.2.3']])
        then:
        result == [ new PluginRef('nf-amazon', '1.2.3') ]

        when:
        handler = new PluginsFacade(defaultPlugins: defaults, env: [:])
        result = handler.pluginsRequirement([plugins: [ 'nf-amazon']])
        then:
        result == [ new PluginRef('nf-amazon', '0.1.0') ] // <-- config is taken from the default config

        when:
        handler = new PluginsFacade(defaultPlugins: defaults, env: [NXF_PLUGINS_DEFAULT:'nf-google@2.0.0'])
        result = handler.pluginsRequirement([plugins: [ 'nf-amazon@1.2.3']])
        then:
        result == [ new PluginRef('nf-amazon', '1.2.3'), new PluginRef('nf-google','2.0.0') ]

        when:
        handler = new PluginsFacade(defaultPlugins: defaults, env: [NXF_PLUGINS_DEFAULT:'nf-google@2.0.0'])
        result = handler.pluginsRequirement([:])
        then:
        result == [ new PluginRef('nf-google','2.0.0') ]

        when:
        handler = new PluginsFacade(defaultPlugins: defaults, env: [:])
        result = handler.pluginsRequirement([cloudcache:[enabled:true]])
        then:
        result == [ new PluginRef('nf-cloudcache', '0.1.0') ]

        // seqera executor requires nf-seqera plugin
        when:
        handler = new PluginsFacade(defaultPlugins: defaults, env: [:])
        result = handler.pluginsRequirement([process:[executor:'seqera']])
        then:
        result == [ new PluginRef('nf-seqera', '0.1.0') ]

    }

    def 'should infer the executor plugin from the agent scope as well as the process scope' () {
        given:
        def defaults = new DefaultPlugins(plugins: [
                'nf-amazon': new PluginRef('nf-amazon', '0.1.0'),
                'nf-azure': new PluginRef('nf-azure', '0.1.0'),
                'nf-google': new PluginRef('nf-google', '0.1.0'),
                'nf-k8s': new PluginRef('nf-k8s', '0.1.0'),
                'nf-seqera': new PluginRef('nf-seqera', '0.1.0')
        ])
        // an explicit empty env: the real one leaks otherwise (NXF_ENABLE_AWS_SES alone would add
        // nf-amazon to every row), which is why the neighbouring specs push an empty SysEnv
        def handler = new PluginsFacade(defaultPlugins: defaults, env: [:])

        expect: 'an agent resolves its executor independently, so it pulls its own plugin'
        handler.defaultPluginsConf(config).collect { it.id }.toSorted() == expected

        where:
        config                                                          || expected
        // the gap: an agent offloaded to k8s while every process stays local
        [agent:[executor:'k8s']]                                        || ['nf-k8s']
        [process:[executor:'k8s']]                                      || ['nf-k8s']
        [agent:[executor:'awsbatch']]                                   || ['nf-amazon']
        [agent:[executor:'google-batch']]                               || ['nf-google']
        [agent:[executor:'azurebatch']]                                 || ['nf-azure']
        // independent placement: each scope contributes its own
        [process:[executor:'k8s'], agent:[executor:'awsbatch']]         || ['nf-amazon', 'nf-k8s']
        // the same executor on both scopes is not requested twice
        [process:[executor:'k8s'], agent:[executor:'k8s']]              || ['nf-k8s']
        // the agent default needs no plugin
        [agent:[executor:'local'], process:[executor:'local']]          || []
    }

    def 'should infer the seqera executor plugin from the agent scope' () {
        given: 'nf-agent is reachable because any `agent` scope also pulls the default runner'
        def defaults = new DefaultPlugins(plugins: [
                'nf-agent': new PluginRef('nf-agent', '0.1.0'),
                'nf-seqera': new PluginRef('nf-seqera', '0.1.0')
        ])
        def handler = new PluginsFacade(defaultPlugins: defaults, env: [:])

        when: 'the agent is placed on the seqera executor and every process stays local'
        def result = handler.pluginsRequirement([agent:[executor:'seqera']])

        then:
        result.collect { it.id }.toSorted() == ['nf-agent', 'nf-seqera']
    }

    def 'should load the agent runner plugin named by the agent scope' () {
        given:
        def defaults = new DefaultPlugins(plugins: [
                'nf-agent': new PluginRef('nf-agent', '0.1.0'),
                'nf-agent-pi': new PluginRef('nf-agent-pi', '0.1.0')
        ])
        def handler = new PluginsFacade(defaultPlugins: defaults, env: [:])

        expect: 'the runner name selects the plugin that contributes it'
        handler.pluginsRequirement(config) == expected

        where:
        config                                          || expected
        // no agent scope at all: nothing is added, or every pipeline would pull nf-agent
        [:]                                             || []
        [process:[executor:'local']]                    || []
        // an agent scope with no runner takes the in-JVM default
        [agent:[container:'img']]                       || [new PluginRef('nf-agent', '0.1.0')]
        [agent:[runner:'langchain4j']]                  || [new PluginRef('nf-agent', '0.1.0')]
        [agent:[runner:'pi']]                           || [new PluginRef('nf-agent-pi', '0.1.0')]
        // an unknown name may come from a third-party plugin the user declares themselves
        [agent:[runner:'acme']]                         || []
    }

    def 'should not add an agent runner plugin when one is already declared' () {
        given:
        def defaults = new DefaultPlugins(plugins: [
                'nf-agent': new PluginRef('nf-agent', '0.1.0'),
                'nf-agent-pi': new PluginRef('nf-agent-pi', '0.1.0')
        ])
        def handler = new PluginsFacade(defaultPlugins: defaults, env: [:])

        when: 'the user declared the pi plugin and set no runner'
        def result = handler.pluginsRequirement([plugins:['nf-agent-pi@0.1.0'], agent:[container:'img']])

        then: 'the default is NOT added beside it - two runners would be ambiguous'
        result == [ new PluginRef('nf-agent-pi', '0.1.0') ]
    }

    def 'should return default plugins given config' () {
        given:
        SysEnv.push([:])
        and:
        def defaults = new DefaultPlugins(plugins: [
                'nf-amazon': new PluginRef('nf-amazon', '0.1.0'),
                'nf-google': new PluginRef('nf-google', '0.1.0'),
                'nf-azure': new PluginRef('nf-azure', '0.1.0'),
                'nf-tower': new PluginRef('nf-tower', '0.1.0'),
                'nf-k8s': new PluginRef('nf-k8s', '0.1.0')
        ])
        and:
        def handler = new PluginsFacade(defaultPlugins: defaults)

        when:
        def plugins = handler.defaultPluginsConf([process:[executor: 'awsbatch']])
        then:
        plugins.find { it.id == 'nf-amazon' }
        !plugins.find { it.id == 'nf-google' }
        !plugins.find { it.id == 'nf-azure' }

        when:
        plugins = handler.defaultPluginsConf([process:[executor: 'google-lifesciences']])
        then:
        plugins.find { it.id == 'nf-google' }
        !plugins.find { it.id == 'nf-amazon' }
        !plugins.find { it.id == 'nf-azure' }

        when:
        plugins = handler.defaultPluginsConf([process:[executor: 'azurebatch']])
        then:
        plugins.find { it.id == 'nf-azure' }
        !plugins.find { it.id == 'nf-google' }
        !plugins.find { it.id == 'nf-amazon' }
        plugins.find { it.id == 'nf-azure' }

        when:
        plugins = handler.defaultPluginsConf([process:[executor: 'k8s']])
        then:
        plugins.find { it.id == 'nf-k8s' }
        !plugins.find { it.id == 'nf-amazon' }

        when:
        plugins = handler.defaultPluginsConf([:])
        then:
        !plugins.find { it.id == 'nf-amazon' }
        !plugins.find { it.id == 'nf-google' }
        !plugins.find { it.id == 'nf-azure' }

        cleanup:
        SysEnv.pop()
    }

    def 'should return default plugins given workdir' () {
        given:
        SysEnv.push([:])
        and:
        def defaults = new DefaultPlugins(plugins: [
                'nf-amazon': new PluginRef('nf-amazon', '0.1.0'),
                'nf-google': new PluginRef('nf-google', '0.1.0'),
                'nf-azure': new PluginRef('nf-azure', '0.1.0'),
                'nf-tower': new PluginRef('nf-tower', '0.1.0')
        ])
        and:
        def handler = new PluginsFacade(defaultPlugins: defaults)

        when:
        def plugins = handler.defaultPluginsConf([workDir: 's3://foo'])
        then:
        plugins.find { it.id == 'nf-amazon' }
        !plugins.find { it.id == 'nf-google' }
        !plugins.find { it.id == 'nf-azure' }

        when:
        plugins = handler.defaultPluginsConf([workDir: 'gs://foo'])
        then:
        plugins.find { it.id == 'nf-google' }
        !plugins.find { it.id == 'nf-amazon' }
        !plugins.find { it.id == 'nf-azure' }

        when:
        plugins = handler.defaultPluginsConf([workDir: 'az://foo'])
        then:
        !plugins.find { it.id == 'nf-google' }
        !plugins.find { it.id == 'nf-amazon' }
        plugins.find { it.id == 'nf-azure' }

        when:
        plugins = handler.defaultPluginsConf([:])
        then:
        !plugins.find { it.id == 'nf-amazon' }
        !plugins.find { it.id == 'nf-google' }
        !plugins.find { it.id == 'nf-azure' }

        cleanup:
        SysEnv.pop()
    }

    def 'should return default plugins given bucket dir' () {
        given:
        SysEnv.push([:])
        and:
        def defaults = new DefaultPlugins(plugins: [
                'nf-amazon': new PluginRef('nf-amazon', '0.1.0'),
                'nf-google': new PluginRef('nf-google', '0.1.0'),
                'nf-azure': new PluginRef('nf-azure', '0.1.0'),
                'nf-tower': new PluginRef('nf-tower', '0.1.0')
        ])
        and:
        def handler = new PluginsFacade(defaultPlugins: defaults)

        when:
        def plugins = handler.defaultPluginsConf([bucketDir: 's3://foo'])
        then:
        plugins.find { it.id == 'nf-amazon' }
        !plugins.find { it.id == 'nf-google' }
        !plugins.find { it.id == 'nf-azure' }

        when:
        plugins = handler.defaultPluginsConf([bucketDir: 'gs://foo'])
        then:
        plugins.find { it.id == 'nf-google' }
        !plugins.find { it.id == 'nf-amazon' }
        !plugins.find { it.id == 'nf-azure' }

        when:
        plugins = handler.defaultPluginsConf([bucketDir: 'az://foo'])
        then:
        !plugins.find { it.id == 'nf-google' }
        !plugins.find { it.id == 'nf-amazon' }
        plugins.find { it.id == 'nf-azure' }

        when:
        plugins = handler.defaultPluginsConf([:])
        then:
        !plugins.find { it.id == 'nf-amazon' }
        !plugins.find { it.id == 'nf-google' }
        !plugins.find { it.id == 'nf-azure' }

        cleanup:
        SysEnv.pop()
    }

    def 'should get plugins list from env' () {

        given:
        def defaults = new DefaultPlugins(plugins: [
                'nf-amazon': new PluginRef('nf-amazon', '0.1.0'),
                'nf-google': new PluginRef('nf-google', '0.1.0'),
                'nf-tower': new PluginRef('nf-tower', '0.1.0')
        ])
        and:
        def handler = new PluginsFacade(defaultPlugins: defaults, env: [NXF_PLUGINS_DEFAULT: 'nf-amazon,nf-tower@1.0.1,nf-foo@2.2.0,nf-bar'])

        when:
        def plugins = handler.defaultPluginsConf([:])
        then:
        plugins.size()==4
        plugins.find { it.id == 'nf-amazon' && it.version=='0.1.0' }    // <-- version from default
        plugins.find { it.id == 'nf-tower' && it.version=='1.0.1' }     // <-- version from the env var
        plugins.find { it.id == 'nf-foo' && it.version=='2.2.0' }       // <-- version from the env var
        plugins.find { it.id == 'nf-bar' && it.version==null }          // <-- no version
    }

    @Unroll
    def 'should validate plugins mode' () {
        given:
        def facade = new PluginsFacade(env: ENV)
        expect:
        facade.getPluginsMode() == EXPECTED
        where:
        ENV                             | EXPECTED
        [NXF_PLUGINS_MODE: 'foo']       | 'foo'
        [NXF_HOME: 'something']         | 'prod'
        [:]                             | 'dev'
    }

    @Unroll
    def 'should validate plugins default' () {
        given:
        def facade = new PluginsFacade(env: ENV)
        expect:
        facade.getPluginsDefault() == EXPECTED
        where:
        ENV                             | EXPECTED
        [NXF_PLUGINS_DEFAULT: 'true']   | true
        [NXF_PLUGINS_DEFAULT: 'nf-amzn']| true
        [NXF_PLUGINS_DEFAULT: 'false']  | false
        [NXF_HOME: 'something']         | true
        [:]                             | false
    }

    @Unroll
    def 'should validate plugins dir' () {
        given:
        def facade = new PluginsFacade(env: ENV)
        expect:
        facade.getPluginsDir() == EXPECTED
        where:
        ENV                                 | EXPECTED
        [NXF_PLUGINS_DIR: '/some/dir']      | Paths.get('/some/dir')
        [NXF_HOME: '/my/home']              | Paths.get('/my/home/plugins')
        [:]                                 | Paths.get('plugins')
    }

    @Unroll
    def 'should merge plugins' () {
        given:
        def facade = new PluginsFacade()
        def configPlugins = CONFIG.tokenize(',').collect { PluginRef.parse(it) }
        def defaultPlugins = DEFAULT.tokenize(',').collect { PluginRef.parse(it) }
        def expectedPlugins = EXPECTED.tokenize(',').collect { PluginRef.parse(it) }

        expect:
        facade.mergePluginSpecs(configPlugins, defaultPlugins) == expectedPlugins

        where:
        CONFIG                  | DEFAULT               | EXPECTED
        ''                      | ''                    | ''
        'alpha,delta'           | ''                    | 'alpha,delta'
        ''                      | 'alpha,delta'         | 'alpha,delta'
        'alpha'                 | 'delta'               | 'alpha,delta'
        'delta'                 | 'alpha'               | 'delta,alpha'
        'delta'                 | 'delta'               | 'delta'
        'delta@1.0.0'           | 'delta'               | 'delta@1.0.0'
        'delta'                 | 'delta@2.0.0'         | 'delta@2.0.0'
        'delta@1.0.0'           | 'delta@2.0.0'         | 'delta@1.0.0'     // <-- config has priority
        'alpha,beta@1.0.0'      | 'delta@2.0.0'         | 'alpha,beta@1.0.0,delta@2.0.0'

    }

    // -- check Priority annotation

    @Priority(100)
    static class Foo { }

    def 'should get priority from object' () {
        given:
        def facade = new PluginsFacade()
        expect:
        facade.priority0('foo') == 0
        facade.priority0(new Foo()) == 100
    }

    // -- check priority ordering

    interface Bar { }

    @Priority(value = 10, group = 'alpha')
    static class XXX implements Bar {}

    @Priority(value = 20, group = 'alpha')
    static class YYY implements Bar {}

    @Priority(value = 30, group = 'beta')
    static class WWW implements Bar {}

    @Priority(40)
    static class ZZZ implements Bar {}

    def 'should get priority extensions' () {
        given:
        def xxx = new XXX()
        def yyy = new YYY()
        def zzz = new ZZZ()
        def www = new WWW()
        and:
        def THE_LIST = [yyy, xxx, zzz, www]; THE_LIST.shuffle()
        and:
        def facade = new PluginsFacade() {
            def <T> List<T> getExtensions(Class<T> type) {
                assert type == Foo
                return THE_LIST
            }
        }

        when:
        def result = facade.getPriorityExtensions(Foo)
        then:
        // items are returned ordered by priority
        result.head() == xxx
        result.first() == xxx
        and:
        result == [xxx,yyy,www,zzz]

        when:
        result = facade.getPriorityExtensions(Foo, 'alpha')
        then:
        result == [xxx,yyy]

        when:
        result = facade.getPriorityExtensions(Foo, 'beta')
        then:
        result == [www]

    }

    /**
     * Updater that records the calls made by the facade instead of installing plugins.
     */
    static class RecordingUpdater extends PluginUpdater {
        List<List> calls = []
        List<RegistryConfig> registryConfigs = []

        RecordingUpdater() { super(new CustomPluginManager()) }

        @Override
        void prefetchMetadata(List<PluginRef> plugins) { calls << ['prefetchMetadata', plugins] }

        @Override
        void prepareAndStart(String pluginId, String version) { calls << ['prepareAndStart', pluginId, version] }

        @Override
        void addRegistryRepos(RegistryConfig config) { registryConfigs << config }
    }

    def 'should prefetch plugin metadata when starting plugins'() {
        def specs = [new PluginRef("nf-one"), new PluginRef("nf-two", "~1.2.0")]

        given:
        def updater = new RecordingUpdater()
        def unit = new PluginsFacade() {
            PluginUpdater createUpdater(Path root, CustomPluginManager manager) {
                return updater
            }
        }
        unit.init()

        when:
        unit.start(specs)
        then:
        // order is important!
        updater.calls == [
            ['prefetchMetadata', specs],
            ['prepareAndStart', 'nf-one', null],
            ['prepareAndStart', 'nf-two', '~1.2.0'],
        ]
    }

    @Unroll
    def 'check is a supported plugins index' () {
        expect:
        PluginsFacade.isSupportedIndex(INDEX) == EXPECTED

        where:
        INDEX                           | EXPECTED
        'https://foo.nextflow.io'       | true
        'https://foo.seqera.io'         | true
        and:
        'https://foo.nf.io'             | false
    }

    @Unroll
    def 'should get the plugins registry url' () {
        given:
        def logger = (Logger) LoggerFactory.getLogger(PluginsFacade)
        def appender = new ListAppender<ILoggingEvent>(); appender.start()
        logger.addAppender(appender)
        and:
        def facade = new PluginsFacade(env: ENV)

        when:
        def url = facade.getPluginsRegistryUrl()
        def warnings = appender.list.findAll { it.level == Level.WARN }*.formattedMessage
        then:
        url == EXPECTED
        WARNING ? warnings.size() == 1 && warnings[0].contains(WARNING) : warnings.isEmpty()

        cleanup:
        logger.detachAppender(appender)

        where:
        ENV                                                                                                              | EXPECTED                                  | WARNING
        [:]                                                                                                              | 'https://registry.nextflow.io/api'        | null
        [NXF_PLUGINS_REGISTRY_URL: 'https://raw.githubusercontent.com/nextflow-io/plugins/main/plugins.json']            | 'https://registry.nextflow.io/api'        | 'using the default plugin registry instead'
        [NXF_PLUGINS_REGISTRY_URL: 'https://raw.githubusercontent.com/nextflow-io/plugins/refs/heads/main/plugins.json'] | 'https://registry.nextflow.io/api'        | 'using the default plugin registry instead'
        [NXF_PLUGINS_REGISTRY_URL: 'http://raw.githubusercontent.com/nextflow-io/plugins/main/plugins.json']             | 'https://registry.nextflow.io/api'        | 'using the default plugin registry instead'
        [NXF_PLUGINS_REGISTRY_URL: 'https://RAW.githubusercontent.com/nextflow-io/plugins/main/plugins.json']            | 'https://registry.nextflow.io/api'        | 'using the default plugin registry instead'
        [NXF_PLUGINS_REGISTRY_URL: ' https://raw.githubusercontent.com/nextflow-io/plugins/main/plugins.json\n']         | 'https://registry.nextflow.io/api'        | 'using the default plugin registry instead'
        [NXF_PLUGINS_REGISTRY_URL: 'https://example.com/plugins.json']                                                   | 'https://example.com/plugins.json'        | null
        [NXF_PLUGINS_REGISTRY_URL: 'http://example.com/plugins.json?token=x']                                            | 'http://example.com/plugins.json?token=x' | null
        [NXF_PLUGINS_REGISTRY_URL: 'https://registry.example.com/api']                                                   | 'https://registry.example.com/api'        | 'unofficial plugins registry'
    }

    def 'should reject a legacy plugins index when the registry is first used' () {
        given:
        def folder = Files.createTempDirectory('test')
        def url = 'https://example.com/plugins.json'
        def updater = new PluginsFacade(folder, 'prod', false, url).createUpdater(folder, new LocalPluginManager(folder))

        when:
        updater.prefetchMetadata([new PluginRef('nf-foo', '1.0.0')])
        then:
        def e = thrown(AbortOperationException)
        e.message.contains('legacy plugin index, which is no longer supported')
        e.message.contains(url)

        when:
        updater.fetchMissingMetadata('nf-foo')
        then:
        thrown(AbortOperationException)

        cleanup:
        folder?.deleteDir()
    }

    def 'should ignore a legacy plugins index when the registry config replaces it' () {
        given:
        def folder = Files.createTempDirectory('test')
        def updater = new PluginsFacade(folder, 'prod', false, 'https://example.com/plugins.json').createUpdater(folder, new LocalPluginManager(folder))

        when:
        updater.addRegistryRepos(new RegistryConfig([url: 'https://registry.example.com/api']))
        then:
        updater.rejectedIndexUrl == null
        updater.getRepositories()*.id == ['registry-0']

        cleanup:
        folder?.deleteDir()
    }

    def 'should not reject a legacy plugins index in offline mode' () {
        given:
        def folder = Files.createTempDirectory('test')

        when:
        def updater = new PluginsFacade(folder, 'prod', true, 'https://example.com/plugins.json').createUpdater(folder, new LocalPluginManager(folder))
        then:
        updater.rejectedIndexUrl == null
        updater.getRepositories()*.id == ['downloaded']

        cleanup:
        folder?.deleteDir()
    }

    @Unroll
    def 'should parse allowed plugins' () {
        given:
        def facade  = new PluginsFacade()

        expect:
        facade.parseAllowedPlugins(ENV) == EXPECTED

        where:
        ENV                             | EXPECTED
        [:]                             | null
        [NXF_PLUGINS_ALLOWED:'']                    | []
        [NXF_PLUGINS_ALLOWED:'nf-amazon,nf-google'] | [PluginRef.parse('nf-amazon'), PluginRef.parse('nf-google')]
    }

    @Unroll
    def 'should should validate is allowed' () {
        given:
        def facade  = new PluginsFacade(env:ENV)

        expect:
        facade.isAllowed(REQUEST) == EXPECTED
        facade.isAllowed(PluginRef.parse(REQUEST)) == EXPECTED

        where:
        ENV                                         | REQUEST       | EXPECTED
        [:]                                         | 'nf-amz'      | true
        [NXF_PLUGINS_ALLOWED:'']                    | 'nf-amz'      | false
        [NXF_PLUGINS_ALLOWED:'nf-amz,nf-gcp']       | 'nf-amz'      | true
        [NXF_PLUGINS_ALLOWED:'nf-amz,nf-gcp']       | 'nf-gcp'      | true
        [NXF_PLUGINS_ALLOWED:'nf-amz,nf-gcp']       | 'nf-foo'      | false
    }

    def 'should apply registry config when url is set' () {
        given:
        def updater = new RecordingUpdater()
        def facade = new PluginsFacade(Paths.get('plugins'), 'prod')
        facade.@updater = updater

        when:
        facade.applyRegistryConfig([registry: [url: ['https://reg.example/api']]])

        then: 'the configured registries are applied to the updater'
        updater.registryConfigs*.allUrls == [['https://reg.example/api']]
    }

    @Unroll
    def 'should not apply registry config when url is not set' () {
        given:
        def updater = new RecordingUpdater()
        def facade = new PluginsFacade(Paths.get('plugins'), 'prod')
        facade.@updater = updater

        when:
        facade.applyRegistryConfig(CONFIG)

        then: 'the updater is left untouched'
        updater.registryConfigs == []

        where:
        CONFIG << [ [:], [registry: [:]], [registry: [url: []]] ]
    }

    def 'should apply registry config in dev mode' () {
        given:
        def updater = new RecordingUpdater()
        def facade = new PluginsFacade(Paths.get('plugins'), 'dev')
        facade.@updater = updater

        when:
        facade.applyRegistryConfig([registry: [url: ['https://reg.example/api']]])

        then: 'plugins not built locally are downloaded from the configured registry'
        updater.registryConfigs*.allUrls == [['https://reg.example/api']]
    }

    def 'should not render the environment' () {
        given:
        def obj = new PluginsFacade()
        obj.env = [FAKE_SECRET: 's3cr3t-canary']

        expect:
        obj.toString() == 'PluginsFacade'
        !"$obj".contains('s3cr3t-canary')
    }

}
