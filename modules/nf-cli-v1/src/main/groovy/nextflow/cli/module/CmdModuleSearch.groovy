/*
 * Copyright 2013-2024, Seqera Labs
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

package nextflow.cli.module

import com.beust.jcommander.IParameterValidator
import com.beust.jcommander.Parameter
import com.beust.jcommander.ParameterException
import com.beust.jcommander.Parameters
import groovy.json.JsonOutput
import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import io.seqera.npr.api.schema.v1.ModuleKind
import io.seqera.npr.api.schema.v1.ModuleSearchResult
import io.seqera.npr.api.schema.v1.PipelineSummary
import io.seqera.npr.api.schema.v1.SearchModulesResponse
import io.seqera.npr.client.RegistryClient
import nextflow.cli.CmdBase
import nextflow.config.ConfigCmdAdapter
import nextflow.config.RegistryConfig
import nextflow.exception.AbortOperationException
import nextflow.module.ModuleSpec
import nextflow.module.RegistryClientFactory
import nextflow.util.TestOnly

import java.nio.file.Paths

/**
 * Module search subcommand
 *
 * @author Jorge Ejarque <jorge.ejarque@seqera.io>
 */
@Slf4j
@CompileStatic
@Parameters(commandDescription = "Search for modules and pipelines in the registry")
class CmdModuleSearch extends CmdBase {

    private static final int MAX_PAGE_SIZE = 100

    private static final String KIND_PROCESS = 'process'

    private static final String KIND_WORKFLOW = 'workflow'

    private static final String KIND_PIPELINE = 'pipeline'

    private static final List<String> KINDS = List.of(KIND_PROCESS, KIND_WORKFLOW, KIND_PIPELINE)

    @Parameter(names = ["-limit"], description = "Maximum number of results")
    int limit = 20

    @Parameter(
        names = ['-o', '-output'],
        description = 'Output mode for reporting search results: simple, json',
        validateWith = OutputModeValidator
    )
    String output = 'simple'

    static class OutputModeValidator implements IParameterValidator {

        private static final List<String> MODES = List.of('simple', 'json')

        @Override
        void validate(String name, String value) {
            if( !MODES.contains(value) )
                throw new ParameterException("Output mode must be one of $MODES (found: $value)")
        }
    }

    @Parameter(
        names = ['-kind'],
        description = 'Kind of results to search for: process, workflow, pipeline',
        validateWith = KindValidator
    )
    String kind = KIND_PROCESS

    static class KindValidator implements IParameterValidator {

        @Override
        void validate(String name, String value) {
            if( !KINDS.contains(value?.toLowerCase()) )
                throw new ParameterException("Search kind must be one of $KINDS (found: $value)")
        }
    }

    @Parameter(description = "<query>", required = true)
    List<String> args

    @TestOnly
    protected RegistryClient client

    @Override
    String getName() {
        return 'search'
    }

    @Override
    void run() {
        if( !args || args.size() != 1 ) {
            throw new AbortOperationException("Unexpected number of parameters")
        }
        String query = args[0]

        // Get config
        def baseDir = Paths.get('.').toAbsolutePath().normalize()
        def config = new ConfigCmdAdapter()
            .setOptions(launcher.options)
            .setBaseDir(baseDir)
            .build()

        final registryConfig = config.navigate('registry') as RegistryConfig ?: new RegistryConfig()

        // Create client to search
        final client = this.client ?: RegistryClientFactory.forConfig(registryConfig)

        final searchKind = kind.toLowerCase()
        final pipeline = searchKind == KIND_PIPELINE
        try {
            println "Searching for '${query}'..."
            if( pipeline )
                searchPipelines(client, query)
            else
                searchModules(client, query, searchKind == KIND_WORKFLOW ? ModuleKind.WORKFLOW : ModuleKind.PROCESS)
        }
        catch( AbortOperationException e ) {
            throw e
        }
        catch( Exception e ) {
            log.error("Failed to search ${pipeline ? 'pipelines' : 'modules'}", e)
            throw new AbortOperationException("Search failed: ${e.message}", e)
        }
    }

    private void searchModules(RegistryClient client, String query, ModuleKind kind) {
        final results = client.searchModules(query, limit, kind)

        if( !results || results.totalResults == 0 || !results.results || results.results.isEmpty() ) {
            println "No modules found"
            return
        }

        if( !output || output == 'simple' ) {
            printFormattedResults(results)
        } else if( output == 'json' ) {
            printJsonResults(results)
        } else {
            throw new AbortOperationException("Not implemented output mode $output)")
        }
    }

    private void searchPipelines(RegistryClient client, String query) {
        // the registry caps the page size, and the size must be the same on every page
        final size = Math.min(limit, MAX_PAGE_SIZE)
        final pipelines = new ArrayList<PipelineSummary>()
        Long total = null
        for( int page = 1; pipelines.size() < limit; page++ ) {
            final response = client.listPipelines(query, page, size)
            if( total == null )
                total = response?.totalSize
            if( !response?.pipelines )
                break
            pipelines.addAll(response.pipelines)
            if( response.last )
                break
        }
        final results = pipelines.take(limit)

        if( !results ) {
            println "No pipelines found"
            return
        }

        if( !output || output == 'simple' ) {
            printFormattedPipelines(results)
        } else if( output == 'json' ) {
            printJsonPipelines(query, total ?: results.size(), results)
        } else {
            throw new AbortOperationException("Not implemented output mode $output)")
        }
    }

    /**
     * The module kind, defaulting to {@code Process} when the registry does not
     * report one (older registries or process modules that predate the field).
     */
    private static String kindOf(ModuleSearchResult result) {
        return result.kind != null ? result.kind.toString() : 'Process'
    }

    private void printFormattedResults(SearchModulesResponse response) {
        println ""
        println "Top ${response.totalResults} matching module(s):"
        println ""

        response.results.each { ModuleSearchResult result ->
            println "  ${result.name}"
            println "    Kind: ${kindOf(result)}"
            if( result.description ) {
                println "    Description: ${result.description}"
            }
            println ""
        }
    }

    private void printJsonResults(SearchModulesResponse response) {
        final modules = response.results.collect { ModuleSearchResult result ->
            [
                name          : result.name,
                repositoryPath: result.repositoryPath,
                kind          : kindOf(result),
                description   : result.description,
                relevanceScore: result.relevanceScore,
                keywords      : result.keywords,
                tools         : result.tools,
                revoked       : result.revoked
            ]
        }

        println JsonOutput.prettyPrint(JsonOutput.toJson(
            query: response.query,
            totalResults: response.totalResults,
            results: modules
        ))
    }

    private void printFormattedPipelines(List<PipelineSummary> pipelines) {
        println ""
        println "Top ${pipelines.size()} matching pipeline(s):"
        println ""

        pipelines.each { PipelineSummary p ->
            println "  ${p.name}"
            println "    Kind: ${ModuleSpec.KIND_PIPELINE}"
            println "    Version: ${p.latestVersion}"
            if( p.metadata?.description ) {
                println "    Description: ${p.metadata.description}"
            }
            println ""
        }
    }

    private void printJsonPipelines(String query, long total, List<PipelineSummary> pipelines) {
        final rows = pipelines.collect { PipelineSummary p ->
            [
                name         : p.name,
                kind         : ModuleSpec.KIND_PIPELINE,
                latestVersion: p.latestVersion,
                description  : p.metadata?.description,
                keywords     : p.metadata?.keywords
            ]
        }

        println JsonOutput.prettyPrint(JsonOutput.toJson(
            query: query,
            totalResults: total,
            results: rows
        ))
    }
}
