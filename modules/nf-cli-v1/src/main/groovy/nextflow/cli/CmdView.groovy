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

    @Override
    void run() {
        Plugins.init()
        // a registry pipeline is served by its registry provider; `-r` is a version or a Git revision
        final address = RegistrySupport.registryAddress(args[0], null) { RegistrySupport.registryConfig(this) }
        final name = address?.name
        try (final manager = new AssetManager(name ?: args[0], revision, null, address ? RegistrySupport.hubOptions(address) : null)) {
            if( address )
                RegistrySupport.checkDownloaded(address.name, manager)
            if( !manager.isLocal() && name && !revision )
                throw RegistrySupport.missingRevision(name, manager)
            if( !manager.isLocal() )
                throw new AbortOperationException("Unknown project `${manager.getProjectWithRevision()}`")
            if( all ) {
                if( !quiet )
                    println "== content of path: ${manager.localPath}"

                manager.localPath.eachFile { File it ->
                    println it.name
                }
            }

            else {
                /*
                 * prints the script main file
                 */
                final script = manager.getMainScriptFile()
                if( !script.exists() )
                    throw new AbortOperationException("Missing script file: '${script}'")

                if( !quiet )
                    println "== content of file: $script"

                script.readLines().each { println it }
            }
        }
    }
}
