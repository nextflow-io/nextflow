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
import java.util.concurrent.TimeUnit
import java.util.regex.Pattern

import spock.lang.Specification
import spock.lang.TempDir
import spock.lang.Unroll

/**
 * Check that the commands that don't need the Groovy runtime (e.g. `info`, `help`)
 * run without bootstrapping it, which takes ~150-250 ms of startup time, and without
 * initializing any class compiled from Groovy sources.
 */
class GroovyFreeCommandsTest extends Specification {

    @TempDir
    Path dir

    private static final List<String> RUNTIME_CLASSES = [
        'groovy.lang.GroovySystem',
        'org.codehaus.groovy.runtime.InvokerHelper',
        'org.codehaus.groovy.reflection.ClassInfo',
        'org.codehaus.groovy.vmplugin.v8.IndyInterface',
        'org.codehaus.groovy.runtime.ScriptBytecodeAdapter',
    ]

    private static final Pattern INIT_LINE = ~/Initializing '([^']+)'/

    private static final Pattern LOAD_LINE = ~/\[class,load\] (\S+) source:/

    private static final Pattern COMMAND_CLASS = ~/nextflow\.cli\.Cmd\w+/

    /**
     * Run the launcher in a new JVM and get the classes that it loaded and initialized
     */
    private Map<String,List<String>> launch(List<String> args, String expectedOutput, int expectedExit) {
        final home = Files.createDirectories(dir.resolve('home'))
        final initLog = dir.resolve('class-init.log')
        final loadLog = dir.resolve('class-load.log')
        final output = dir.resolve('output.txt')
        final java = Path.of(System.getProperty('java.home'), 'bin', 'java').toString()
        final cmd = [java, "-Xlog:class+init=info:file=${initLog}".toString(), "-Xlog:class+load=info:file=${loadLog}".toString(), '-cp', System.getProperty('java.class.path'), 'nextflow.cli.Launcher'] + args
        final pb = new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(output.toFile())
        pb.environment().put('NXF_HOME', home.toString())
        pb.environment().put('NXF_ANSI_LOG', 'false')
        final proc = pb.start()
        if( !proc.waitFor(60, TimeUnit.SECONDS) ) {
            proc.destroyForcibly()
            throw new AssertionError("`nextflow ${args.join(' ')}` timed out -- output: ${output.text}")
        }
        assert output.text.contains(expectedOutput), output.text
        assert proc.exitValue() == expectedExit, output.text
        return [
            initialized: matches(initLog, INIT_LINE).collect { it.replace('/', '.') },
            loaded: matches(loadLog, LOAD_LINE),
        ]
    }

    private static List<String> matches(Path log, Pattern pattern) {
        final result = new ArrayList<String>()
        for( final line : log.readLines() ) {
            final m = pattern.matcher(line)
            if( m.find() )
                result.add(m.group(1))
        }
        return result
    }

    private static boolean isGroovyClass(String name) {
        try {
            return GroovyObject.isAssignableFrom(Class.forName(name, false, GroovyFreeCommandsTest.classLoader))
        }
        catch( ClassNotFoundException | LinkageError e ) {
            return false
        }
    }

    @Unroll
    def 'should run without the Groovy runtime: #ARGS' () {
        when:
        final classes = launch(ARGS, OUTPUT, EXIT).initialized
        final runtime = RUNTIME_CLASSES.findAll { it in classes }
        final groovy = classes.findAll { isGroovyClass(it) }

        then:
        assert 'nextflow.cli.Launcher' in classes, "Unexpected class-init log format"
        assert runtime.isEmpty(), "Groovy runtime initialized by `nextflow ${ARGS.join(' ')}`: ${runtime}"
        assert groovy.isEmpty(), "Groovy classes initialized by `nextflow ${ARGS.join(' ')}`: ${groovy} -- classes used by this command must be written in Java"

        where:
        ARGS                                        | OUTPUT                                        | EXIT
        []                                          | 'Usage: nextflow [options] COMMAND [arg...]'  | 0
        ['-v']                                      | 'nextflow version'                            | 0
        ['-version']                                | 'N E X T F L O W'                             | 0
        ['info']                                    | 'Runtime: Groovy'                             | 0
        ['info', '-h']                              | 'Usage: info'                                 | 0
        ['help']                                    | 'Usage: nextflow [options] COMMAND [arg...]'  | 0
        ['-h']                                      | 'Usage: nextflow [options] COMMAND [arg...]'  | 0
        ['help', 'info']                            | 'Usage: info'                                 | 0
        ['help', 'help']                            | 'Usage: help'                                 | 0
        ['help', 'self-update']                     | 'Usage: self-update'                          | 0
        ['help', 'console']                         | 'The `console` command has been removed'      | 1
        ['help', 'kuberun']                         | 'The `kuberun` command has been removed'      | 1
        ['help', 'foo']                             | 'Asking help for unknown command: foo'        | 0
        ['console']                                 | 'The `console` command has been removed'      | 1
        ['console', '-h']                           | 'The `console` command has been removed'      | 1
        ['kuberun', 'foo']                          | 'The `kuberun` command has been removed'      | 1
    }

    @Unroll
    def 'should not load the command classes: #ARGS' () {
        when:
        final classes = launch(ARGS, OUTPUT, 0).loaded
        final commands = classes.findAll { it ==~ COMMAND_CLASS } - 'nextflow.cli.CmdBase'

        then:
        assert 'nextflow.cli.Launcher' in classes, "Unexpected class-load log format"
        assert commands.isEmpty(), "Command classes loaded by `nextflow ${ARGS.join(' ')}`: ${commands}"

        where:
        ARGS            | OUTPUT
        ['-v']          | 'nextflow version'
        ['-version']    | 'N E X T F L O W'
    }
}
