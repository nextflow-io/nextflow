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

import com.beust.jcommander.Parameter
import com.beust.jcommander.Parameters
import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import nextflow.exception.AbortOperationException
import nextflow.plugin.Plugins
import nextflow.scm.AssetManager

/**
 * CLI sub-command VIEW -- Print a pipeline script to console
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Slf4j
@CompileStatic
@Parameters(commandDescription = "View project script file(s)")
class CmdView extends CmdBase {

    static final public NAME = 'view'

    @Override
    String getName() { NAME }

    @Parameter(description = 'project name', required = true)
    List<String> args = []

    @Parameter(names=['-r','-revision'], description = 'Revision of the project (either a git branch, tag or commit SHA number)')
    String revision

    @Parameter(names = '-q', description = 'Hide header line', arity = 0)
    boolean quiet

    @Parameter(names = '-l', description = 'List repository content', arity = 0)
    boolean all

    @Parameter(names=['-hub'], description = 'Registry host of a registry pipeline')
    String hubProvider

    @Override
    void run() {
        Plugins.init()
        // for a registry pipeline `-r` is a registry version, not a Git revision
        final name = RegistrySupport.registryName(this, args[0], hubProvider)
        if( name ) {
            final dir = RegistrySupport.cachedDir(name, revision)
            if( all )
                listFiles(dir.toFile())
            else
                printScript(RegistrySupport.scriptFile(name, dir, null).main.toFile())
            return
        }
        try (final manager = new AssetManager(args[0], revision)) {
            if( !manager.isLocal() )
                throw new AbortOperationException("Unknown project `${manager.getProjectWithRevision()}`")
            if( all )
                listFiles(manager.localPath)
            else
                printScript(manager.getMainScriptFile())
        }
    }

    private void listFiles(File dir) {
        if( !quiet )
            println "== content of path: ${dir}"
        dir.eachFile { File it -> println it.name }
    }

    private void printScript(File script) {
        if( !script.exists() )
            throw new AbortOperationException("Missing script file: '${script}'")
        if( !quiet )
            println "== content of file: $script"
        script.readLines().each { println it }
    }
}
