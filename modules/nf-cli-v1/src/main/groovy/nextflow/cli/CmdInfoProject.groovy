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

import groovy.json.JsonOutput
import groovy.transform.CompileStatic
import nextflow.exception.AbortOperationException
import nextflow.module.ModuleInfo
import nextflow.plugin.Plugins
import nextflow.scm.AssetManager
import org.yaml.snakeyaml.Yaml

/**
 * Print the info of a project for the `info` command
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@CompileStatic
class CmdInfoProject {

    private CmdBase cmd

    private PrintStream out

    private boolean checkForUpdates

    private String hubProvider

    CmdInfoProject(CmdBase cmd, PrintStream out, boolean checkForUpdates, String hubProvider) {
        this.cmd = cmd
        this.out = out
        this.checkForUpdates = checkForUpdates
        this.hubProvider = hubProvider
    }

    void print(String project, String format, int level) {
        Plugins.init()
        final name = RegistrySupport.registryName(cmd, project, hubProvider)
        if( name ) {
            printRegistry(name, format)
            return
        }
        try (final manager = new AssetManager(project)) {
            if( manager.isNotInitialized() ) {
                throw new AbortOperationException("Unknown project `${project}`")
            }

            if( !format || format == 'text' ) {
                printText(manager,level)
                return
            }

            def map = createMap(manager)
            if( format == 'json' ) {
                printJson(map)
            }
            else if( format == 'yaml' ) {
                printYaml(map)
            }
            else
                throw new AbortOperationException("Unknown output format: $format");
        }
    }

    protected printText(AssetManager manager, int level) {
        final manifest = manager.getManifest()

        out.println " project name: ${manager.project}"
        out.println " repository  : ${manager.repositoryUrl}"
        out.println " local path  : ${manager.projectPath}"
        out.println " main script : ${manager.mainScriptName}"
        if( manager.homePage && manager.homePage != manager.repositoryUrl )
            out.println " home page   : ${manager.homePage}"
        if( manifest.description )
            out.println " description : ${manifest.description}"
        if( manifest.author )
            out.println " author      : ${manifest.author}"

        def revs = manager.getRevisions(level)
        if( revs.size() == 1 )
            out.println " revision    : ${revs[0]}"
        else {
            out.println " revisions   : "
            revs.each { out.println " $it" }
        }

        if( !checkForUpdates )
            return

        def updates = manager.getUpdates(level)
        if( updates ) {
            if( updates.size() == 1 && revs.size() == 1 )
                out.println " updates     : ${updates[0]}"
            else {
                out.println " updates     : "
                updates.each { out.println " $it" }
            }
        }

        out.flush()
    }

    protected Map createMap(AssetManager manager) {
        def result = [:]
        result.projectName = manager.project
        result.repository = manager.repositoryUrl
        result.localPath = manager.projectPath?.toString()
        result.manifest = manager.manifest.toMap()
        result.revisions = manager.getBranchesAndTags(checkForUpdates)
        return result
    }

    private void printRegistry(String name, String format) {
        final cache = RegistrySupport.runCache()
        final dir = RegistrySupport.cachedDir(name, null)
        final info = ModuleInfo.load(dir)
        final manifest = new AssetManager().setLocalPath(dir.toFile()).getManifest()
        final versions = cache.versions(name)
        if( format == 'json' || format == 'yaml' ) {
            final map = [projectName: name, registry: info.registryUrl, repository: info.repositoryUrl, localPath: cache.root.resolve(name).toString(), manifest: manifest.toMap(), versions: versions]
            format == 'json' ? printJson(map) : printYaml(map)
            return
        }
        if( format && format != 'text' )
            throw new AbortOperationException("Unknown output format: $format")
        out.println " project name: ${name}"
        out.println " registry    : ${info.registryUrl}"
        if( info.repositoryUrl )
            out.println " repository  : ${info.repositoryUrl}"
        out.println " local path  : ${cache.root.resolve(name)}"
        if( manifest.description )
            out.println " description : ${manifest.description}"
        out.println " versions    : ${versions.join(', ')}"
        out.flush()
    }

    protected printJson(Map map) {
        out.println JsonOutput.prettyPrint(JsonOutput.toJson(map))
        out.flush()
    }

    protected printYaml(Map map) {
        out.println new Yaml().dump(map).toString()
        out.flush()
    }

}
