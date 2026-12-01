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
import nextflow.plugin.Plugins
import nextflow.scm.AssetManager

/**
 * CLI sub-command DROP
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Slf4j
@CompileStatic
@Parameters(commandDescription = "Delete the local copy of a project")
class CmdDrop extends CmdBase {

    static final public NAME = 'drop'

    @Parameter(required=true, description = 'name of the project to drop')
    List<String> args

    @Parameter(names=['-r','-revision'], description = 'Revision of the project to drop (either a git branch, tag or commit SHA number)')
    String revision

    @Parameter(names='-f', description = 'Delete the repository without taking care of local changes')
    boolean force

    @Override
    final String getName() { NAME }

    @Override
    void run() {
        Plugins.init()
        // a registry pipeline is served by its registry provider; `-r` is a version or a Git revision
        final address = RegistrySupport.registryAddress(args[0], null) { RegistrySupport.registryConfig(this) }
        final name = address?.name
        try (final manager = new AssetManager(name ?: args[0], null, null, address ? RegistrySupport.hubOptions(address) : null)) {
            if( address )
                RegistrySupport.checkDownloaded(address.name, manager)
            manager.drop(revision, force)
        }
    }
}
