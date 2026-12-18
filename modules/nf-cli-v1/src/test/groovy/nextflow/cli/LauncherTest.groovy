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

import com.beust.jcommander.DynamicParameter
import com.beust.jcommander.Parameter
import com.beust.jcommander.ParameterException
import nextflow.BuildInfo
import spock.lang.Specification
import spock.lang.Unroll
import spock.util.environment.RestoreSystemProperties
import test.OutputCapture
/**
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
class LauncherTest extends Specification {

    @org.junit.Rule
    OutputCapture capture = new OutputCapture()

    def 'should return `version` option' () {

        when:
        def launcher = new Launcher().parseMainArgs('-v')
        then:
        assert launcher.options.version

        when:
        launcher = new Launcher().parseMainArgs('-version')
        then:
        assert launcher.options.version
        assert launcher.fullVersion


    }

    def 'should return `help` command' () {

        when:
        def launcher = new Launcher().parseMainArgs('-h')

        then:
        assert launcher.options.help

        when:
        launcher = new Launcher().parseMainArgs('help')
        then:
        launcher.command instanceof CmdHelp
        launcher.command.args == null

        when:
        launcher = new Launcher().parseMainArgs('help','xxx')
        then:
        launcher.command instanceof CmdHelp
        launcher.command.args == ['xxx']

    }

    def 'should return `info` command'() {

        when:
        def launcher = new Launcher().parseMainArgs('info')
        then:
        launcher.command instanceof CmdInfo
        launcher.command.args == null

        when:
        launcher = new Launcher().parseMainArgs('info','xxx')
        then:
        launcher.command instanceof CmdInfo
        launcher.command.args == ['xxx']

    }

    def 'should resolve plural aliases to singular commands'() {

        expect:
        new Launcher().parseMainArgs('plugin').command instanceof CmdPlugin
        new Launcher().parseMainArgs('plugins').command instanceof CmdPlugin
        new Launcher().parseMainArgs('module').command instanceof CmdModule
        new Launcher().parseMainArgs('modules').command instanceof CmdModule

    }

    def 'should return `pull` command'() {

        when:
        def launcher = new Launcher().parseMainArgs('pull','alpha')
        then:
        launcher.command instanceof CmdPull
        launcher.command.args == ['alpha']

        when:
        launcher = new Launcher().parseMainArgs('pull','xxx', '-hub', 'bitbucket', '-user','xx:11')
        then:
        launcher.command instanceof CmdPull
        launcher.command.args == ['xxx']
        launcher.command.hubProvider == 'bitbucket'
        launcher.command.toHubOptions().getUser() == 'xx'
        launcher.command.toHubOptions().getPassword() == '11'

    }

    def 'should return `clone` command'() {
        when:
        def launcher = new Launcher().parseMainArgs('clone','xxx', '-hub', 'bitbucket', '-user','xx:yy')
        then:
        launcher.command instanceof CmdClone
        launcher.command.args == ['xxx']
        launcher.command.hubProvider == 'bitbucket'
        launcher.command.toHubOptions().getUser() == 'xx'
        launcher.command.toHubOptions().getPassword() == 'yy'
    }


    def 'should return `run` command'() {
        when:
        def launcher = new Launcher().parseMainArgs('run','xxx', '-hub', 'bitbucket', '-user','xx:yy')
        then:
        launcher.command instanceof CmdRun
        launcher.command.args == ['xxx']
        launcher.command.hubProvider == 'bitbucket'
        launcher.command.toHubOptions().getUser() == 'xx'
        launcher.command.toHubOptions().getPassword() == 'yy'

        when:
        launcher = new Launcher().parseMainArgs('run','alpha', '-hub', 'github')
        then:
        launcher.command instanceof CmdRun
        launcher.command.args == ['alpha']
        launcher.command.hubProvider == 'github'

        when:
        launcher = new Launcher().parseMainArgs('run', 'script.nf', '--alpha', '0', '--omega', '9')
        then:
        launcher.command instanceof CmdRun
        launcher.command.params.'alpha' == '0'
        launcher.command.params.'omega' == '9'

    }

    def 'should parse stub option regardless of position' () {
        when:
        def launcher = new Launcher().parseMainArgs(ARGS as String[])
        then:
        launcher.command instanceof CmdRun
        launcher.command.stubRun == true
        launcher.command.args == ['my-pipeline']
        launcher.command.profile == PROFILE

        where:
        ARGS                                                    | PROFILE
        ['run', '-stub', '-profile', 'docker', 'my-pipeline']   | 'docker'
        ['run', '-stub-run', '-profile', 'test', 'my-pipeline'] | 'test'
        ['run', 'my-pipeline', '-stub']                         | null
    }


    def 'should normalise command line options' () {

        given:
        def script = Files.createTempFile('file',null)
        def launcher = [:] as Launcher

        expect:
        launcher.normalizeArgs('a','-bb','-ccc','dddd') == ['a','-bb','-ccc','dddd']
        launcher.normalizeArgs('a','-bb','-ccc','-resume', 'last') == ['a','-bb','-ccc','-resume','last']
        launcher.normalizeArgs('a','-bb','-ccc','-resume') == ['a','-bb','-ccc','-resume','last']
        launcher.normalizeArgs('a','-bb','-ccc','-resume','1d2c942a-345d-420b-b7c7-18d90afc6c33', 'zzz') == ['a','-bb','-ccc','-resume','1d2c942a-345d-420b-b7c7-18d90afc6c33', 'zzz']

        launcher.normalizeArgs('x','-test') == ['x','-test','%all']
        launcher.normalizeArgs('x','-test','alpha') == ['x','-test','alpha']
        launcher.normalizeArgs('x','-test','-other') == ['x','-test','%all','-other']

        launcher.normalizeArgs('--alpha=1') == ['--alpha=1']
        launcher.normalizeArgs('--alpha','1') == ['--alpha=1']
        launcher.normalizeArgs('run','--x') == ['run', '--x=true']
        launcher.normalizeArgs('run','--x','--y') == ['run', '--x=true', '--y=true']
        launcher.normalizeArgs('run','--x','--y', '-1', '--z') == ['run', '--x=true', '--y=-1', '--z=true']

        launcher.normalizeArgs('-x', '1', 'script.nf', '--long', 'v1', '--more', 'v2', '--flag') == ['-x','1','script.nf','--long=v1','--more=v2','--flag=true']

        launcher.normalizeArgs('-x', '1', '-process.alpha','2', '3') == ['-x', '1', '-process.alpha=2', '3']
        launcher.normalizeArgs('-x', '1', '-process.debug') == ['-x', '1', '-process.debug=true']
        launcher.normalizeArgs('-x', '1', '-process.debug', '-with-docker', 'ubuntu' ) == ['-x', '1', '-process.debug=true', '-with-docker','ubuntu']
        launcher.normalizeArgs('-x', '1', '-process.debug', '-123') == ['-x', '1', '-process.debug=-123' ]

        launcher.normalizeArgs('-x', '1', '-cluster.alpha','2', '3') == ['-x', '1', '-cluster.alpha=2', '3']
        launcher.normalizeArgs('-x', '1', '-cluster.debug') == ['-x', '1', '-cluster.debug=true']

        launcher.normalizeArgs('-x', '1', '-executor.alpha','2', '3') == ['-x', '1', '-executor.alpha=2', '3']
        launcher.normalizeArgs('-x', '1', '-executor.debug') == ['-x', '1', '-executor.debug=true']

        launcher.normalizeArgs('-x', '1', '-that.alpha','2', '3') == ['-x', '1', '-that.alpha','2', '3']

        launcher.normalizeArgs('run', 'file-name', '-a', '-b') == ['run','file-name', '-a', '-b']
        launcher.normalizeArgs('run', '-', '-a', '-b') == ['run','-stdin', '-a', '-b']
        launcher.normalizeArgs('run') == ['run']

        launcher.normalizeArgs('run','-with-cloudcache') == ['run', '-with-cloudcache', '-']
        launcher.normalizeArgs('run','-with-cloudcache', '-x') == ['run', '-with-cloudcache', '-', '-x']
        launcher.normalizeArgs('run','-with-cloudcache', 's3://foo/bar') == ['run', '-with-cloudcache','s3://foo/bar']

        launcher.normalizeArgs('run','-with-tower') == ['run', '-with-tower', '-']
        launcher.normalizeArgs('run','-with-tower', '-x') == ['run', '-with-tower', '-', '-x']
        launcher.normalizeArgs('run','-with-tower', 'foo.com') == ['run', '-with-tower','foo.com']

        launcher.normalizeArgs('run','-with-wave') == ['run', '-with-wave', '-']
        launcher.normalizeArgs('run','-with-wave', '-x') == ['run', '-with-wave', '-', '-x']
        launcher.normalizeArgs('run','-with-wave', 'foo.com') == ['run', '-with-wave','foo.com']

        launcher.normalizeArgs('run','-with-trace') == ['run', '-with-trace','-']
        launcher.normalizeArgs('run','-with-trace', '-x') == ['run', '-with-trace','-', '-x']
        launcher.normalizeArgs('run','-with-trace', 'file.x') == ['run', '-with-trace','file.x']

        launcher.normalizeArgs('run','-with-report') == ['run', '-with-report','-']
        launcher.normalizeArgs('run','-with-report', '-x') == ['run', '-with-report','-', '-x']
        launcher.normalizeArgs('run','-with-report', 'file.x') == ['run', '-with-report','file.x']

        launcher.normalizeArgs('run','-with-timeline') == ['run', '-with-timeline','-']
        launcher.normalizeArgs('run','-with-timeline', '-x') == ['run', '-with-timeline','-', '-x']
        launcher.normalizeArgs('run','-with-timeline', 'file.x') == ['run', '-with-timeline','file.x']

        launcher.normalizeArgs('run','-with-dag') == ['run', '-with-dag','-']
        launcher.normalizeArgs('run','-with-dag', '-x') == ['run', '-with-dag','-', '-x']
        launcher.normalizeArgs('run','-with-dag', 'file.dot') == ['run', '-with-dag','file.dot']

        launcher.normalizeArgs('run','-with-docker') == ['run', '-with-docker','-']
        launcher.normalizeArgs('run','-with-docker', '-x') == ['run', '-with-docker','-', '-x']
        launcher.normalizeArgs('run','-with-docker', 'busybox') == ['run', '-with-docker','busybox']

        launcher.normalizeArgs('run','-with-podman') == ['run', '-with-podman','-']
        launcher.normalizeArgs('run','-with-podman', '-x') == ['run', '-with-podman','-', '-x']
        launcher.normalizeArgs('run','-with-podman', 'busybox') == ['run', '-with-podman','busybox']

        launcher.normalizeArgs('run','-with-singularity') == ['run', '-with-singularity','-']
        launcher.normalizeArgs('run','-with-singularity', '-x') == ['run', '-with-singularity','-', '-x']
        launcher.normalizeArgs('run','-with-singularity', 'busybox') == ['run', '-with-singularity','busybox']

        launcher.normalizeArgs('run','-with-charliecloud') == ['run', '-with-charliecloud','-']
        launcher.normalizeArgs('run','-with-charliecloud', '-x') == ['run', '-with-charliecloud','-', '-x']
        launcher.normalizeArgs('run','-with-charliecloud', 'busybox') == ['run', '-with-charliecloud','busybox']

        launcher.normalizeArgs('run','-with-conda') == ['run', '-with-conda','-']
        launcher.normalizeArgs('run','-with-conda', '-x') == ['run', '-with-conda','-', '-x']
        launcher.normalizeArgs('run','-with-conda', 'busybox') == ['run', '-with-conda','busybox']

        launcher.normalizeArgs('run','-with-spack') == ['run', '-with-spack','-']
        launcher.normalizeArgs('run','-with-spack', '-x') == ['run', '-with-spack','-', '-x']
        launcher.normalizeArgs('run','-with-spack', 'busybox') == ['run', '-with-spack','busybox']

        launcher.normalizeArgs('run','-dump-channels') == ['run', '-dump-channels','*']
        launcher.normalizeArgs('run','-dump-channels', '-x') == ['run', '-dump-channels','*', '-x']
        launcher.normalizeArgs('run','-dump-channels', 'foo,bar') == ['run', '-dump-channels','foo,bar']

        launcher.normalizeArgs('run','-with-notification', 'paolo@yo.com') == ['run', '-with-notification','paolo@yo.com']
        launcher.normalizeArgs('run','-with-notification') == ['run', '-with-notification','true']
        launcher.normalizeArgs('run','-with-notification', '-x') == ['run', '-with-notification','true', '-x']

        launcher.normalizeArgs('run','-with-fusion', 'false') == ['run', '-with-fusion','false']
        launcher.normalizeArgs('run','-with-fusion') == ['run', '-with-fusion','true']
        launcher.normalizeArgs('run','-with-fusion', '-x') == ['run', '-with-fusion','true', '-x']

        launcher.normalizeArgs('run','-N', 'paolo@yo.com') == ['run', '-N','paolo@yo.com']
        launcher.normalizeArgs('run','-N') == ['run', '-N','true']
        launcher.normalizeArgs('run','-N', '-x') == ['run', '-N','true', '-x']

        launcher.normalizeArgs('run','-syslog', 'host.com') == ['run', '-syslog','host.com']
        launcher.normalizeArgs('run','-syslog') == ['run', '-syslog','localhost']
        launcher.normalizeArgs('run','-syslog', '-x') == ['run', '-syslog','localhost', '-x']

        launcher.normalizeArgs('run','-ansi-log', '-x') == ['run', '-ansi-log','true', '-x']
        launcher.normalizeArgs('run','-ansi-log', 'true', '-x') == ['run', '-ansi-log','true', '-x']
        launcher.normalizeArgs('run','-ansi-log', 'false', '-x') == ['run', '-ansi-log','false', '-x']

        launcher.normalizeArgs( script.toAbsolutePath().toString(), '--x=1' ) == ['run', script.toAbsolutePath().toString(), '--x=1']

        launcher.normalizeArgs('--foo', '--bar x') == ['--foo=--bar x']

        cleanup:
        script?.delete()
    }

    def 'should register only the requested command' () {
        when:
        def launcher = new Launcher().parseMainArgs(ARGS as String[])
        then:
        launcher.command?.name == COMMAND
        launcher.allCommands*.name == REGISTERED

        where:
        ARGS                                                    | COMMAND   | REGISTERED
        ['info']                                                | 'info'    | ['info']
        ['-q', '-bg', 'info']                                   | 'info'    | ['info']
        ['-C', 'x.config', '-c', 'y.config', 'info']            | 'info'    | ['info']
        ['-log', 'x.log', '-trace', 'foo', '-debug', 'bar', 'info'] | 'info' | ['info']
        ['-syslog', 'info']                                     | 'info'    | ['info']
        ['-D', 'foo=bar', '-Dx=y', 'info']                      | 'info'    | ['info']
        ['run', 'main.nf', '--foo', 'bar', '-profile', 'info']  | 'run'     | ['run']
        ['plugins', 'install', 'nf-foo']                        | 'plugin'  | ['plugin']
        ['li', 'list']                                          | 'lineage' | ['lineage']
        ['console', '-foo']                                     | 'console' | ['console']
        ['-version']                                            | null      | []
        []                                                      | null      | []
        ['-trace', 'run', 'run', 'main.nf']                     | 'run'     | ['run']
    }

    def 'should register all commands when the command guess is wrong' () {
        when:
        def launcher = new Launcher().parseMainArgs(ARGS as String[])
        then:
        launcher.command?.name == COMMAND
        launcher.allCommands*.name.toSet() == Launcher.COMMANDS.keySet()

        where:
        ARGS                                | COMMAND
        ['-log', 'info', 'run', 'main.nf']  | 'run'
        ['-log', 'info', '-version']        | null
        ['-c', 'lint', 'info']              | 'info'
    }

    def 'should register only the help command when printing the help' () {
        when:
        def launcher = new Launcher().parseMainArgs(ARGS as String[])
        launcher.checkForHelp()
        then:
        launcher.command instanceof CmdHelp
        (launcher.command as CmdHelp).args == TARGET
        launcher.allCommands*.name == ['help']

        where:
        ARGS            | TARGET
        []              | null
        ['-h']          | null
    }

    def 'should print the usage of a command without registering the others' () {
        when:
        def launcher = new Launcher().parseMainArgs(ARGS as String[])
        launcher.checkForHelp()
        then:
        launcher.command == null
        launcher.allCommands*.name == [NAME]
        capture.toString().contains("Usage: ${NAME} [options]")

        where:
        ARGS            | NAME
        ['run', '-h']   | 'run'
        ['info', '-h']  | 'info'
        ['lint', '-h']  | 'lint'
    }

    def 'should find command when asking help for it' () {
        when:
        def launcher = new Launcher().parseMainArgs('help', 'run')
        then:
        launcher.command instanceof CmdHelp
        launcher.findCommand('run') instanceof CmdRun
        launcher.findCommand('lint') instanceof CmdLint
        launcher.findCommand('foo') == null
    }

    def 'should report unknown commands and invalid options as when all commands are registered' () {
        when:
        new Launcher().parseMainArgs(ARGS as String[])
        then:
        def e = thrown(ParameterException)
        e.message == eagerError(ARGS)

        where:
        ARGS << [
            ['foo'],
            ['-c', 'x.config', 'foo'],
            ['info', '-foo'],
            ['-foo', 'info'],
            ['-foo'],
            ['run', 'main.nf', '-c'],
        ]
    }

    private static String eagerError(List<String> args) {
        def launcher = new Launcher()
        launcher.registerAll()
        try {
            launcher.jcommander.parse(launcher.normalizeArgs(args as String[]) as String[])
            return null
        }
        catch( ParameterException e ) {
            return e.message
        }
    }

    def 'should create every command by name and alias' () {
        when:
        def launcher = new Launcher()
        launcher.registerAll()
        then:
        launcher.allCommands*.name.toSet() == Launcher.COMMANDS.keySet()
        launcher.allCommands.every { cmd -> Launcher.createCommand(cmd.name).class == cmd.class }
        launcher.allCommands.every { cmd -> Launcher.aliases(cmd).every { alias -> Launcher.createCommand(alias).class == cmd.class } }
        launcher.allCommands.collectMany { cmd -> Launcher.aliases(cmd) as List }.toSet() == Launcher.ALIASES.keySet()
        launcher.jcommander.commands.keySet() == Launcher.COMMANDS.keySet()
        and:
        Launcher.createCommand('foo') == null
    }

    def 'should build the splash on demand' () {
        expect:
        Launcher.getVersion(true).contains('N E X T F L O W')
        Launcher.getVersion(true).contains("version ${BuildInfo.version} build ${BuildInfo.buildNum}")
    }

    def 'should validate isValue' () {
        expect:
        Launcher.isValue(STR) == EXPECTED

        where:
        STR                 | EXPECTED
        'foo'               | true
        '10'                | true
        '-10'               | true
        '-foo'              | false
        '--bar'             | false
        'x y'               | true
        '-x y'              | true
        '-x=y'              | false
    }


    @RestoreSystemProperties
    @Unroll
    def 'should set http client timeout' () {
        when:
        Launcher.setHttpClientProperties(ENV)
        then:
        System.getProperty('jdk.httpclient.keepalive.timeout') == TIMEOUT
        and:
        System.getProperty('jdk.httpclient.connectionPoolSize') == POOLSIZE

        where:
        ENV                                             | TIMEOUT   | POOLSIZE
        [:]                                             | '10'      | null
        and:
        [NXF_JDK_HTTPCLIENT_KEEPALIVE_TIMEOUT: '1']     | '1'       | null
        [NXF_JDK_HTTPCLIENT_KEEPALIVE_TIMEOUT: '100']   | '100'     | null
        and:
        [NXF_JDK_HTTPCLIENT_CONNECTIONPOOLSIZE: '0']    | '10'      | '0'
        [NXF_JDK_HTTPCLIENT_CONNECTIONPOOLSIZE: '99']   | '10'      | '99'
    }

    def 'should make cli' () {
        given:
        def launcher = new Launcher()
        expect:
        launcher.makeCli('nextflow','run','foo.nf') == 'nextflow run foo.nf'
        launcher.makeCli('nextflow','run','foo.nf', '*.txt') == "nextflow run foo.nf '*.txt'"
        launcher.makeCli('/this/that/nextflow run foo.nf','run','foo.nf', 'a{1,2}.z') == "nextflow run foo.nf 'a{1,2}.z'"
        launcher.makeCli('/this/that/launch run bar.nf','run','bar.nf') == '/this/that/launch run bar.nf'
    }

    def 'should print Parameter and DynamicParameter annotation'() {

        given:
        def launcher = new Launcher()
        when:
        launcher.printOptions(Opts)
        then:
        capture.toString() == '''
            Options:
              -D
                 Set JVM properties
              -c, -config
                 Add the specified file to configuration set
              -log
                 Set nextflow log file
            '''
                .stripIndent().leftTrim()
    }

    def 'should print list of commands'() {
        given:
        def launcher = new Launcher()
        when:
        launcher.printCommands( Launcher.commandDescriptions().subMap(['info', 'run', 'list']) )
        then:
        capture.toString() == '''
                Commands:
                  info   Print project and system runtime information
                  list   List all downloaded projects
                  run    Execute a pipeline project

                '''
                .stripIndent()
    }

    static class Opts {

        @Parameter(names=['-log'], description = 'Set nextflow log file')
        String opt1

        @Parameter(names=['-c','-config'], description = 'Add the specified file to configuration set')
        String opt2

        @DynamicParameter(names = ['-D'], description = 'Set JVM properties' )
        Map opt3

        @Parameter(names=['hidden'], hidden = true)
        String opt4

    }
}
