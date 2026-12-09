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
import io.seqera.npr.client.RegistryClient
import nextflow.exception.AbortOperationException
import nextflow.module.ModuleInfo
import nextflow.plugin.Plugins
import nextflow.scm.AssetManager
import nextflow.util.TestOnly
/**
 * CLI sub-command PULL
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Slf4j
@CompileStatic
@Parameters(commandDescription = "Download or update a project")
class CmdPull extends CmdBase implements HubAware {

    static final public NAME = 'pull'

    @Parameter(description = 'project name or repository url to pull', arity = 1)
    List<String> args

    @Parameter(names=['-a','-all'], description = 'Update all downloaded projects', arity = 0)
    boolean all

    @Parameter(names=['-r','-revision'], description = 'Revision of the project to pull (a git branch, tag or commit SHA number, or a registry version)')
    String revision

    @Override
    final String getName() { NAME }

    @TestOnly
    protected File root

    @TestOnly
    protected RegistryClient registryClient

    @Override
    void run() {

        if( !all && !args )
            throw new AbortOperationException('Missing argument')

        if( all && args )
            throw new AbortOperationException('Option `all` requires no arguments')

        if( all && revision )
            throw new AbortOperationException('Option `all` is not compatible with `revision`')

        def list = all ? AssetManager.list() : args.toList()
        final registry = all ? RegistrySupport.runCache().list() : []
        if( !list && !registry ) {
            log.info "(nothing to do)"
            return
        }

        if( root ) {
            AssetManager.root = root
        }

        // init plugin system
        Plugins.init()

        for( String proj : list ) {
            if( all ) {
                try (def mgr = new AssetManager(proj)) {
                    def branches = mgr.getBranchesAndTags(false).pulled as List<String>
                    branches.each { rev -> pullProjectRevision(proj, rev) }
                }
            } else {
                pullProject(proj, revision)
            }
        }
        for( String name : registry )
            pullRegistryRelease(cachedAddress(name), null)
    }

    /** The registry a cached pipeline was installed from, with the API key when it is the primary registry */
    private RegistrySupport.RegistryAddress cachedAddress(String name) {
        final cache = RegistrySupport.runCache()
        final url = ModuleInfo.load(cache.dir(name, cache.versions(name)[0])).registryUrl
        final config = RegistrySupport.registryConfig(this)
        return new RegistrySupport.RegistryAddress(url, name, url == config.url ? config.apiKey : null)
    }

    private void pullProject(String project, String revision) {
        final address = RegistrySupport.registryAddress(project, hubProvider) { RegistrySupport.registryConfig(this) }
        if( address )
            pullRegistryRelease(address, revision)
        else
            pullProjectRevision(project, revision)
    }

    /** Install a registry release in the run cache, as `run` does */
    private void pullRegistryRelease(RegistrySupport.RegistryAddress address, String revision) {
        final dir = RegistrySupport.installRelease(address, revision, false, registryClient)
        log.info " done - ${address.name}@${dir.fileName}"
    }

    private pullProjectRevision(String project, String revision) {
        try (final manager = new AssetManager(project, toHubOptions())) {
            if( revision )
                manager.setRevision(revision)

            log.info "Checking ${manager.getProjectWithRevision()} ..."

            def result = manager.download(revision)
            manager.updateModules()

            def scriptFile = manager.getScriptFile()
            String message = !result ? " done" : " $result"
            message += " - revision: ${scriptFile.revisionInfo}"
            log.info message
        }
    }

}
