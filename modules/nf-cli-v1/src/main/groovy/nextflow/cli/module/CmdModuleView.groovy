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

package nextflow.cli.module

import com.beust.jcommander.IParameterValidator
import com.beust.jcommander.Parameter
import com.beust.jcommander.ParameterException
import com.beust.jcommander.Parameters
import groovy.json.JsonOutput
import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import io.seqera.npr.client.RegistryClient
import io.seqera.npr.api.schema.v1.ModuleChannel
import io.seqera.npr.api.schema.v1.ModuleChannelItem
import io.seqera.npr.api.schema.v1.ModuleMetadata
import io.seqera.npr.api.schema.v1.ModuleRelease
import io.seqera.npr.api.schema.v1.ModuleTool
import io.seqera.npr.api.schema.v1.Pipeline
import io.seqera.npr.api.schema.v1.PipelineRelease
import io.seqera.npr.client.RegistryException
import nextflow.cli.CmdBase
import nextflow.cli.RegistrySupport
import nextflow.config.ConfigCmdAdapter
import nextflow.config.RegistryConfig
import nextflow.exception.AbortOperationException
import nextflow.module.ModuleReference
import nextflow.module.ModuleSpec
import nextflow.module.PipelineSource
import nextflow.module.RegistryClientFactory
import nextflow.util.TestOnly

import java.nio.file.Path
import java.nio.file.Paths

/**
 * Module view subcommand - displays module info and usage template
 *
 * @author Jorge Ejarque <jorge.ejarque@seqera.io>
 */
@Slf4j
@CompileStatic
@Parameters(commandDescription = "Show module or pipeline information and usage template")
class CmdModuleView extends CmdBase {

    @Parameter(names = ["-version"], description = "Module or pipeline version")
    String version

    @Parameter(
        names = ['-o', '-output'],
        description = 'Output mode for reporting search results: text, json',
        validateWith = OutputModeValidator
    )
    String output = 'text'

    static class OutputModeValidator implements IParameterValidator {

        private static final List<String> MODES = List.of('text', 'json')

        @Override
        void validate(String name, String value) {
            if( !MODES.contains(value) )
                throw new ParameterException("Output mode must be one of $MODES (found: $value)")
        }
    }

    @Parameter(description = "[scope/name]", required = true)
    List<String> args

    @TestOnly
    protected Path root

    @TestOnly
    protected RegistryClient client

    @Override
    String getName() {
        return 'view'
    }

    @Override
    List<String> getAliases() {
        return List.of('info')
    }

    @Override
    void run() {
        if( !args || args.size() != 1 ) {
            throw new AbortOperationException("Incorrect number of arguments")
        }

        def reference = ModuleReference.parse(args[0])

        // Get config
        def baseDir = root ?: Paths.get('.').toAbsolutePath().normalize()
        def config = new ConfigCmdAdapter()
            .setOptions(launcher.options)
            .setBaseDir(baseDir)
            .build()
        final registryConfig = config.navigate('registry') as RegistryConfig ?: new RegistryConfig()


        // Fetch full metadata from registry to get input/output parameters
        def registryClient = this.client ?: RegistryClientFactory.forConfig(registryConfig)
        ModuleRelease release = null

        try {
            if( version ) {
                release = registryClient.getModuleRelease(reference.fullName, version)

            } else {
                release = registryClient.getModule(reference.fullName).latest
            }
        }
        catch( RegistryException e ) {
            // the module exists without this version, or it is not a module: try the pipeline
            if( e.statusCode == 404 && version && moduleExists(registryClient, reference) )
                throw PipelineSource.versionNotFound(reference.toString(), version, e)
            if( e.statusCode == 404 ) {
                viewPipeline(registryClient, registryConfig, reference)
                return
            }
            log.warn "Failed to fetch metadata from registry: ${e.message}"
        }
        catch( Exception e ) {
            log.warn "Failed to fetch metadata from registry: ${e.message}"
        }
        if( !release ) {
            throw new AbortOperationException("No release information available for ${reference}")
        }
        if( !release.metadata ) {
            throw new AbortOperationException("No metadata found for ${reference}${release.version ? " (${release.version})" : ''}")
        }
        def moduleUrl = buildModuleUrl(registryConfig.url, reference, release.version)
        if( !output || output == 'text' ) {
            printFormattedInfo(reference, release, moduleUrl)
        } else if( output == 'json' ) {
            printJsonInfo(reference, release, moduleUrl)
        } else {
            throw new AbortOperationException("Not implemented output mode $output)")
        }
    }

    private static boolean moduleExists(RegistryClient client, ModuleReference reference) {
        try {
            client.getModule(reference.fullName)
            return true
        }
        catch( RegistryException e ) {
            if( e.statusCode == 404 )
                return false
            throw e
        }
    }

    private void viewPipeline(RegistryClient client, RegistryConfig registryConfig, ModuleReference reference) {
        final name = reference.fullName
        Pipeline pipeline = null
        PipelineRelease release = null
        try {
            pipeline = client.getPipeline(name)
            release = version ? client.getPipelineRelease(name, version) : pipeline?.latest
        }
        catch( RegistryException e ) {
            if( e.statusCode != 404 )
                log.warn "Failed to fetch metadata from registry: ${e.message}"
            else if( !pipeline )
                throw PipelineSource.notFound(reference.toString(), e)
            else
                throw PipelineSource.versionNotFound(reference.toString(), version, e)
        }
        catch( Exception e ) {
            log.warn "Failed to fetch metadata from registry: ${e.message}"
        }
        if( !pipeline || !release )
            throw new AbortOperationException("No release information available for ${reference}")

        final url = "${RegistrySupport.pageUrl(registryConfig.url)}/pipelines/${name}".toString()
        final params = schemaParams(release.schema)
        final include = "include { workflow as ${reference.name.toUpperCase().replaceAll(/[^A-Z0-9]/, '_')} } from '${name}'".toString()
        final usage = "nextflow run ${url} -r ${release.version}".toString()

        if( output == 'json' ) {
            final info = [
                name         : name,
                version      : release.version,
                kind         : ModuleSpec.KIND_PIPELINE,
                repositoryUrl: pipeline.repositoryUrl,
                gitRevision  : release.gitRevision,
                commitId     : release.commitId,
                url          : url,
                description  : pipeline.metadata?.description,
                keywords     : pipeline.metadata?.keywords,
                params       : params,
                usage        : usage
            ]
            println JsonOutput.prettyPrint(JsonOutput.toJson(info))
            return
        }

        println ""
        println "Pipeline:    ${name}"
        println "Version:     ${release.version}"
        println "Kind:        ${ModuleSpec.KIND_PIPELINE}"
        println "URL:         ${url}"
        println "Repository:  ${pipeline.repositoryUrl}"
        println "Revision:    ${release.gitRevision}"
        if( release.commitId )
            println "Commit:      ${release.commitId}"
        if( pipeline.metadata?.description )
            println "Description: ${pipeline.metadata.description}"
        if( pipeline.metadata?.keywords )
            println "Keywords:    ${pipeline.metadata.keywords.join(', ')}"
        if( params ) {
            println ""
            println "Parameters:"
            params.each { p ->
                println "  --${p.name}${p.type ? ' (' + p.type + ')' : ''}"
                if( p.description )
                    println "      ${p.description}"
            }
        }
        println ""
        println "Usage:"
        println "  ${include}"
        println "  ${usage}"
        println ""
    }

    /** Lists params from `$defs`/`definitions` groups and top-level `properties`; types may be missing. */
    protected static List<Map<String,String>> schemaParams(Map schema) {
        final result = new ArrayList<Map<String,String>>()
        if( !schema )
            return result
        final groups = (schema['$defs'] ?: schema['definitions']) as Map<String,Object>
        final props = new ArrayList<Map>()
        groups?.values()?.each { g ->
            final p = (g as Map)?.get('properties')
            if( p instanceof Map )
                props << (p as Map)
        }
        if( schema.get('properties') instanceof Map )
            props << (schema.get('properties') as Map)
        props.each { Map m ->
            m.each { k, v ->
                final d = v instanceof Map ? (Map) v : [:]
                result << [
                    name       : k as String,
                    type       : d['type'] as String,
                    description: (d['description'] as String)?.replaceAll(/\R/, ' ')
                ]
            }
        }
        return result
    }

    /**
     * The module kind, defaulting to {@code Process} when the registry does not report one
     * (older registries or process modules that predate the field).
     */
    private static String kindOf(ModuleMetadata metadata) {
        return metadata.kind != null ? metadata.kind.toString() : 'Process'
    }

    private void printFormattedInfo(ModuleReference reference, ModuleRelease release, String moduleUrl) {
        ModuleMetadata metadata = release.metadata
        println ""
        println "Module:      ${reference}"
        println "Version:     ${release.version}"
        println "Kind:        ${kindOf(metadata)}"
        println "URL:         ${moduleUrl}"
        println "Description: ${metadata.description ?: release.description ?: 'N/A'}"

        if( metadata.componentName ) {
            println "Component:   ${metadata.componentName}"
        }

        if( metadata.authors ) {
            println "Authors:     ${metadata.authors.join(', ')}"
        }

        if( metadata.maintainers ) {
            println "Maintainers: ${metadata.maintainers.join(', ')}"
        }

        if( metadata.keywords ) {
            println "Keywords:    ${metadata.keywords.join(', ')}"
        }

        printToolsInfo(metadata?.tools ?: [])

        printInputsInfo(metadata.input ?: [])

        printOutputsInfo(metadata.output ?: [:])

        // Generate and display usage template
        println ""
        println "Usage Template:"
        println "---------------"
        println generateUsageTemplate(reference, metadata).join(" \\\n    ")
        println ""
    }

    private void printOutputsInfo(Map<String, ModuleChannel> outputs) {
        if( outputs ) {
            println ""
            println "Output:"
            outputs.each { name, output ->
                println "- ${name} ${output.tuple ? '(tuple)' : ''}"
                displayChannel("\t", output)
            }
        }
    }

    private void printInputsInfo(List<ModuleChannel> inputs) {
        if( inputs ) {
            println ""
            println "Input:"
            inputs.each { input ->
                if( input.tuple ) {
                    println "- (tuple)"
                    displayChannel("\t", input)
                } else
                    displayChannel("", input)
            }
        }
    }

    private void printToolsInfo(List<ModuleTool> toolsList) {
        if( toolsList ) {
            println ""
            println "Tools:"
            toolsList.each { tool ->
                println "  - ${tool.name}${tool.version ? ' v' + tool.version : ''}"
                if( tool.homepage ) {
                    println "    Homepage: ${tool.homepage}"
                }
            }
        }
    }

    private void displayChannel(String prefix, ModuleChannel channel) {
        channel.items.each { ModuleChannelItem item ->
            println "${prefix}- ${item.name}${item.type ? ' (' + item.type + ')' : ''}"
            if( item.description ) {
                println "${prefix}\t${item.description.replaceAll(/\R/, ' ')}"
            }
            if( item.pattern ) {
                println "${prefix}\tPattern: ${item.pattern}"
            }
        }
    }

    private List<String> generateUsageTemplate(ModuleReference reference, ModuleMetadata metadata) {
        def template = new ArrayList<String>()
        template.add("nextflow module run ${reference}".toString())
        if( version )
            template.add(" -version $version".toString())

        def inputs = metadata?.input ?: []
        inputs.each { input ->
            input.items.each { ModuleChannelItem item ->
                template.add(reference.scope == 'nf-core'
                    ? inferNfCoreParam(item.name, item.type)
                    : inferNormalParam(item.name, item.type))

            }
        }
        if( reference.scope == 'nf-core' ) {
            template.add('--outdir <OUTPUT_DIRECTORY>')
        }
        return template
    }

    private static String inferNfCoreParam(String paramName, String type) {
        if( type?.equalsIgnoreCase("map") && paramName.equalsIgnoreCase("meta") ) {
            return "--${paramName}.id <ID>"
        }
        if( type?.equalsIgnoreCase("file") || type?.equalsIgnoreCase("path") ) {
            return "--${paramName} ${inferBioFilePlaceholder(paramName)}"
        }
        return inferNormalParam(paramName, type)
    }

    private static String inferBioFilePlaceholder(String paramName) {
        final String lower = paramName.toLowerCase()
        if( lower.contains("fasta") ) return "<FASTA_FILE>"
        if( lower.contains("bam") ) return "<BAM_FILE>"
        if( lower.contains("fastq") || lower.equals("reads") ) return "<FASTQ_FILE>"
        if( lower.contains("vcf") ) return "<VCF_FILE>"
        if( lower.contains("ref") ) return "<REFERENCE_FILE>"
        if( lower.contains("bed") ) return "<BED_FILE>"
        if( lower.contains("gff") || lower.contains("gtf") ) return "<ANNOTATION_FILE>"

        return "<${paramName.toUpperCase().replaceAll(/[^A-Z0-9]/, '_')}_PATH>"
    }

    private static String inferNormalParam(String paramName, String type) {
        final paramPlaceholder = paramName.toUpperCase().replaceAll(/[^A-Z0-9]/, '_')
        if( type?.equalsIgnoreCase("map") ) {
            return "--${paramName}.<KEY> <${paramPlaceholder}_KEY_VALUE>"
        }
        if( type?.equalsIgnoreCase("file") || type?.equalsIgnoreCase("path") ) {
            return "--${paramName} <${paramPlaceholder}_PATH>"
        }
        return "--${paramName} <${paramPlaceholder}>"
    }

    private static String buildModuleUrl(String registryUrl, ModuleReference reference, String version) {
        // Strip /api suffix to get the base UI URL
        def baseUrl = registryUrl.endsWith('/api') ? registryUrl[0..-5] : registryUrl
        return "${baseUrl}/modules/${reference.fullName}@${version}"
    }

    private void printJsonInfo(ModuleReference reference, ModuleRelease release, String moduleUrl) {
        def metadata = release?.metadata
        def info = [
            name       : reference.toString(),
            fullName   : reference.fullName,
            version    : release.version,
            kind       : kindOf(metadata),
            url        : moduleUrl,
            description: metadata.description ?: release.description,
            componentName: metadata.componentName,
            authors    : metadata.authors,
            keywords   : metadata.keywords,
        ]

        def toolsList = metadata.tools ?: []
        if( toolsList ) {
            info.tools = toolsList.collect { tool ->
                return [
                    name         : tool.name,
                    version      : tool.version,
                    homepage     : tool.homepage,
                    documentation: tool.documentation
                ]
            }
        }

        def inputs = metadata.input ?: []
        if( inputs ) {
            info.input = inputs.collect { input ->
                return [
                    tuple: input.tuple,
                    items: input.items?.collect { item ->
                        [
                            name       : item.name,
                            type       : item.type,
                            description: item.description,
                            pattern    : item.pattern
                        ]
                    }
                ]
            }
        }

        def outputs = metadata.output ?: [:]
        if( outputs ) {
            info.output = outputs.collectEntries { name, output ->
                return [name, [
                    tuple: output.tuple,
                    items: output.items?.collect { item ->
                        [
                            name       : item.name,
                            type       : item.type,
                            description: item.description,
                            pattern    : item.pattern
                        ]
                    }
                ]]
            }
        }

        info.usageTemplate = generateUsageTemplate(reference, metadata).join(" ")

        println JsonOutput.prettyPrint(JsonOutput.toJson(info))
    }
}
