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
import nextflow.plugin.Plugins
import nextflow.module.RegistryPipelineRepository
import nextflow.scm.AssetManager
import nextflow.scm.HubOptions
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
        if( !list ) {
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
    }

    private void pullProject(String project, String revision) {
        final address = RegistrySupport.registryAddress(project, hubProvider) { RegistrySupport.registryConfig(this) }
        if( address )
            pullRegistryRelease(address, revision)
        else
            pullProjectRevision(project, revision)
    }

    /** Download a registry release at its pinned commit, cached under its registry name as `run` does */
    private void pullRegistryRelease(RegistrySupport.RegistryAddress address, String revision) {
        final release = RegistrySupport.resolveRelease(address, revision, registryClient)
        // same revision as `run`: a version tag, or the branch of the latest version
        final rev = revision ?: RegistryPipelineRepository.BRANCH
        try (final manager = new AssetManager(release.name, rev, null, RegistrySupport.hubOptions(address, registryClient))) {
            log.info "Checking ${release.name}@${release.version} ..."
            final result = manager.download(rev)
            manager.updateModules()
            log.info "${result ? ' ' + result : ' done'} - revision: ${manager.getScriptFile().revisionInfo}"
        }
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
