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

package nextflow.processor

import nextflow.platform.ResourceLabelPolicy
import spock.lang.Specification
import test.ScriptHelper

import static test.ScriptHelper.runScript

/**
 * Check the resource labels as observed by the executor at submission. The mock task handler
 * runs the `exec:` block on submit, therefore the block sees what a real executor would apply.
 */
class TaskResourceLabelsTest extends Specification {

    def cleanup() {
        ScriptHelper.destroySessions()
    }

    def 'should not resolve closure values in the resourceLabels directive' () {
        given:
        def SCRIPT = '''
            process FOO {
                resourceLabels hash: { task.hash }
                output: val labels
                exec:
                labels = task.getResourceLabels()
            }

            workflow {
                FOO()
            }
            '''

        when:
        def result = runScript(SCRIPT).val as Map

        then:
        // named-param closures are only cloned, so the executor would receive the closure itself
        result.hash instanceof Closure
    }

    def 'should resolve task properties in the resourceLabels directive' () {
        given:
        def SCRIPT = '''
            process FOO {
                tag { "sample $x" }
                resourceLabels process: task.process, tag: "${task.tag}", name: task.name, hash: task.hash
                input: val x
                output: val labels
                exec:
                labels = [declared: task.getResourceLabels(), google: task.getResourceLabels(nextflow.platform.ResourceLabelPolicy.GOOGLE), hash: task.hash]
            }

            workflow {
                FOO(channel.of('a'))
            }
            '''

        when:
        def result = runScript(SCRIPT).val as Map

        then:
        result.hash ==~ /[0-9a-f]{32}/
        // the declared labels are applied verbatim, i.e. not sanitised for the backend
        result.declared == [process: 'FOO', tag: 'sample a', name: 'FOO (sample a)', hash: result.hash]
        result.google == result.declared
    }

    def 'should resolve task metadata in a config resourceLabels closure' () {
        given:
        def SCRIPT = '''
            process FOO {
                tag { "sample $x" }
                input: val x
                output: val labels
                exec:
                labels = [declared: task.getResourceLabels(), hash: task.hash]
            }

            workflow {
                FOO(channel.of('a'))
            }
            '''
        def config = [process: [resourceLabels: { [process: task.process, tag: task.tag, hash: task.hash] }]]

        when:
        def result = runScript(SCRIPT, config: config).val as Map

        then:
        result.hash ==~ /[0-9a-f]{32}/
        result.declared == [process: 'FOO', tag: 'sample a', hash: result.hash]
    }

    def 'should add the task-level auto labels' () {
        given:
        def SCRIPT = '''
            process FOO {
                tag { "Sample $x" }
                resourceLabels team: 'x'
                input: val x
                output: val labels
                exec:
                labels = [
                    identity: task.getResourceLabels(),
                    google: task.getResourceLabels(nextflow.platform.ResourceLabelPolicy.GOOGLE),
                    azure: task.getResourceLabels(nextflow.platform.ResourceLabelPolicy.AZURE),
                    hash: task.hash ]
            }

            workflow {
                FOO(channel.of('a'))
            }
            '''
        def config = [tower: [autoLabels: ['runName', 'process', 'tag', 'hash']]]

        when:
        def result = runScript(SCRIPT, config: config).val as Map
        def runName = result.identity['nextflow.io/runName']

        then:
        result.hash ==~ /[0-9a-f]{32}/
        result.identity == [
            'nextflow.io/runName': runName,
            'nextflow.io/process': 'FOO',
            'nextflow.io/tag': 'Sample a',
            'nextflow.io/hash': result.hash,
            team: 'x' ]
        and:
        result.google == [
            'nextflow-io-runname': runName.toLowerCase(),
            'nextflow-io-process': 'foo',
            'nextflow-io-tag': 'sample-a',
            'nextflow-io-hash': result.hash,
            team: 'x' ]
        and:
        // the task-level labels would imply an auto-pool per task
        result.azure == ['nextflow.io/runName': runName, team: 'x']
    }

    def 'should let a declared label override a task-level auto label' () {
        given:
        def SCRIPT = '''
            process FOO {
                resourceLabels 'nextflow.io/hash': 'mine'
                output: val labels
                exec:
                labels = task.getResourceLabels()
            }

            workflow {
                FOO()
            }
            '''

        when:
        def result = runScript(SCRIPT, config: [tower: [autoLabels: 'process,hash']]).val as Map

        then:
        result == ['nextflow.io/process': 'FOO', 'nextflow.io/hash': 'mine']
    }

    def 'should select the task-level labels only by name' () {
        expect:
        // the task-level labels must be selected by name
        new nextflow.Session([tower: [autoLabels: true]]).getAutoTaskLabelNames() == [] as Set
        new nextflow.Session([seqera: [executor: [autoLabels: true]]]).getAutoTaskLabelNames() == [] as Set
        new nextflow.Session([tower: [autoLabels: 'runName,hash']]).getAutoTaskLabelNames() == ['hash'] as Set
        new nextflow.Session([tower: [autoLabels: 'runName']]).getAutoTaskLabelNames() == [] as Set
    }

}
