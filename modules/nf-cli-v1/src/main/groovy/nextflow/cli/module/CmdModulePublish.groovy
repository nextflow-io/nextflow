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

import com.beust.jcommander.Parameter
import com.beust.jcommander.Parameters
import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import io.seqera.npr.api.schema.v1.CreatePipelineReleaseRequest
import io.seqera.npr.client.RegistryClient
import io.seqera.npr.client.RegistryException
import nextflow.Const
import nextflow.cli.CmdBase
import nextflow.config.ConfigBuilder
import nextflow.config.ConfigCmdAdapter
import nextflow.config.ConfigMap
import nextflow.config.Manifest
import nextflow.config.RegistryConfig
import nextflow.exception.AbortOperationException
import nextflow.module.ModuleChecksum
import nextflow.module.ModuleInfo
import nextflow.module.ModuleSchemaValidator
import nextflow.module.ModuleSpec
import nextflow.module.ModuleSpecFactory
import nextflow.module.ModuleReference
import nextflow.module.ModuleResolver
import nextflow.module.ModuleValidator
import nextflow.module.PipelineBundle
import nextflow.module.PipelineSource
import nextflow.module.RegistryClientFactory
import nextflow.module.ModuleStorage
import nextflow.script.ast.ScriptNode
import nextflow.script.control.ModuleResolver as ScriptModuleResolver
import nextflow.script.control.ScriptParser
import nextflow.util.MemoryUnit
import nextflow.util.TestOnly

import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.Paths

/**
 * Module publish subcommand
 *
 * @author Jorge Ejarque <jorge.ejarque@seqera.io>
 */
@Slf4j
@CompileStatic
@Parameters(commandDescription = "Publish a module or pipeline to the registry")
class CmdModulePublish extends CmdBase {

    // same rule as the registry server
    private static final String SEMVER = /^\d{1,9}\.\d{1,9}\.\d{1,9}(-[a-zA-Z0-9.]+)?(\+[a-zA-Z0-9.]+)?$/

    private static final MemoryUnit MAX_PIPELINE_BUNDLE_SIZE = MemoryUnit.of('50 MB')

    @Parameter(names = ["-dry-run"], description = "Validate without uploading", arity=0)
    boolean dryRun = false

    @Parameter(names = ["-registry"], description = "Target registry URL.")
    String registryUrl

    @Parameter(names = ["-schema"], description = "URL or local path of the JSON schema used to validate meta.yml")
    String schema

    @Parameter(description = "Module or pipeline directory path, or module scope/name")
    List<String> args

    @TestOnly
    protected Path root

    @TestOnly
    protected RegistryClient client

    // The scope/name argument, null for a folder path: it must match the published name, and gets a fresh .module-info
    private ModuleReference moduleReference

    @Override
    String getName() {
        return 'publish'
    }

    @Override
    void run() {
        if (!args || args.size() != 1) {
            throw new AbortOperationException("Incorrect number of arguments")
        }

        Path moduleDir = determineModuleDir(args[0])
        // a pipeline has no meta.yml: its metadata is in the manifest
        if( !Files.exists(moduleDir.resolve(ModuleStorage.MODULE_MANIFEST_FILE)) && Files.exists(moduleDir.resolve('nextflow.config')) ) {
            publishPipeline(moduleDir)
            return
        }

        log.info "Publishing module from: ${moduleDir}"

        // Step 1: Validate module structure and spec
        def manifestPath = moduleDir.resolve(ModuleStorage.MODULE_MANIFEST_FILE)
        def schemaLocation = ModuleSchemaValidator.resolveSchemaLocation(manifestPath, schema)
        def validationErrors = ModuleValidator.validate(moduleDir, schemaLocation)
        if (!validationErrors.isEmpty()) {
            throw new AbortOperationException(
                "Module validation failed:\n" + validationErrors.collect { "  - ${it}" }.join('\n')
            )
        }

        // Step 2: Load spec for publish metadata
        def spec = ModuleSpecFactory.fromYaml(manifestPath)
        requireSameName(spec.name, '`meta.yml`')

        // Config / registry access (needed to verify dependencies and to publish)
        def config = projectConfig(moduleDir)
        def registryConfig = config.navigate('registry') as RegistryConfig ?: new RegistryConfig()

        // Step 3: Verify declared dependencies resolve in the registry. Dependencies are not
        // bundled with the module -- consumers re-resolve them from the registry at install time --
        // so each declared `requires.modules` reference must exist there at its pinned version.
        if( spec.requiresModules ) {
            def resolver = new ModuleResolver(moduleDir, client ?: RegistryClientFactory.forConfig(registryConfig))
            def missing = resolver.findMissingDependencies(spec.requiresModules)
            if( missing ) {
                throw new AbortOperationException(
                    "Module validation failed:\n" + missing.collect {
                        "  - Declared dependency '${it}' was not found in the registry".toString()
                    }.join('\n')
                )
            }
        }

        log.info "Module validated: ${spec.name}@${spec.version}"

        if (dryRun) {
            printDryRunInfo(spec)
            return
        }

        publishModule(moduleDir, registryConfig, spec)

    }

    private void publishModule(Path moduleDir, RegistryConfig registryConfig, ModuleSpec spec){
        log.info "Creating module bundle..."
        def tempBundleFile = Files.createTempFile("nf-module-publish-", ".tar.gz")

        try {
            def checksum = ModuleStorage.createBundle(moduleDir, tempBundleFile)
            log.info "Bundle checksum: ${checksum}"

            // Read bundle content as bytes
            def bundleBytes = Files.readAllBytes(tempBundleFile)

            // Create publish request as a map (npr-api will serialize it)
            def request = [
                version: spec.version,
                bundle: bundleBytes
            ]

            // Publish to registry
            final registry = registryUrl ?: registryConfig.url
            log.info "Publishing module to registry: ${registryUrl ?: registryConfig.url}"
            def registryClient = RegistryClientFactory.forConfig(registryConfig)
            def response = registryClient.publishModuleRelease(spec.name, request, registry)

            if (moduleReference) {
                // If publish is performed using the module reference we should create/update the .module-info with the correct checksum
                try {
                    ModuleInfo.save(moduleDir, [checksum: ModuleChecksum.compute(moduleDir), registryUrl: registry] )
                }catch (Exception e){
                    log.warn("Unable to save the checksum - ${e.message}")
                }
            }
            println "✓ Module published successfully!"
            println ""
            println "Module details:"
            println "  Name: ${spec.name}"
            println "  Version: ${spec.version}"
            println "  DownloadUrl: ${response.downloadUrl}"

            println ""
            println "Others can now install this module using:"
            println "  nextflow module install ${spec.name}"

        } finally {
            // Clean up temporary bundle file
            if (Files.exists(tempBundleFile)) {
                try {
                    Files.delete(tempBundleFile)
                } catch (Exception e) {
                    log.warn "Failed to clean up temporary bundle file: ${e.message}"
                }
            }
        }
    }

    /** A `scope/name` argument must be the name the folder publishes under. */
    private void requireSameName(String published, String source) {
        if( moduleReference && published != moduleReference.fullName )
            throw new AbortOperationException("The name in ${source} (${published}) does not match ${moduleReference.fullName}")
    }

    /** Contributors of the type as `@handle`, or name; authors fall back to `manifest.author`. */
    static List<String> people(Manifest manifest, Manifest.ContributionType type) {
        final result = manifest.contributors
            .findAll { it.contribution.contains(type) }
            .collect { it.github ? '@' + it.github.replaceFirst(/^@/, '') : it.name }
            .findAll()
        return result ?: (type == Manifest.ContributionType.AUTHOR ? listOf(manifest.author) : null)
    }

    /** A list, or a comma-separated string as `manifest.author`; null when empty. */
    static List<String> listOf(Object value) {
        final items = value instanceof Collection ? value as Collection : value?.toString()?.tokenize(',') ?: []
        final result = items.collect { it?.toString()?.trim() }.findAll()
        return result ?: null
    }

    private ConfigMap projectConfig(Path dir) {
        return new ConfigCmdAdapter()
            .setOptions(launcher.options)
            .setBaseDir(dir)
            .build()
    }

    private void publishPipeline(Path dir) {
        log.info "Publishing pipeline from: ${dir}"
        // only the pipeline's own config, so the metadata matches the manifest in the bundle
        final manifest = new Manifest(new ConfigBuilder().setBaseDir(dir).build([dir.resolve('nextflow.config')]).manifest as Map)
        if( !PipelineSource.isValidName(manifest.name) )
            throw new AbortOperationException("Pipeline name must be set in `manifest.name` in the form `scope/name` (found: ${manifest.name ?: 'none'})")
        if( !(manifest.version ==~ SEMVER) )
            throw new AbortOperationException("Pipeline version must be set in `manifest.version` as a semantic version, e.g. `1.0.0` (found: ${manifest.version ?: 'none'})")
        requireSameName(manifest.name, '`manifest.name`')
        // required as for modules: search matches it, and the registry refuses a draft without it
        if( !manifest.description?.trim() )
            throw new AbortOperationException("Pipeline description must be set in `manifest.description`")
        final files = PipelineBundle.files(dir)
        if( !files.contains(dir.fileSystem.getPath(ModuleStorage.MODULE_README_FILE)) )
            throw new AbortOperationException("Pipeline `${ModuleStorage.MODULE_README_FILE}` is missing or ignored by Git")
        // the registry rejects a bundle without it, and an include always uses it
        final main = dir.resolve(Const.DEFAULT_MAIN_FILE_NAME)
        if( !files.contains(dir.fileSystem.getPath(Const.DEFAULT_MAIN_FILE_NAME)) || !hasEntryWorkflow(main) )
            throw new AbortOperationException("Pipeline `${Const.DEFAULT_MAIN_FILE_NAME}` is missing, ignored by Git, or has no entry workflow")

        final bundle = Files.createTempFile("nf-pipeline-publish-", ".tar.gz")
        try {
            final checksum = PipelineBundle.create(dir, bundle)
            final size = MemoryUnit.of(Files.size(bundle))
            if( size > MAX_PIPELINE_BUNDLE_SIZE )
                throw new AbortOperationException("The pipeline bundle is ${size}, over the ${MAX_PIPELINE_BUNDLE_SIZE} limit")
            final request = new CreatePipelineReleaseRequest()
                .version(manifest.version)
                .checksum(checksum)
                .size(size.toBytes())
                .description(manifest.description)
                .homePage(manifest.homePage)
                .license(manifest.license)
                .authors(people(manifest, Manifest.ContributionType.AUTHOR))
                .maintainers(people(manifest, Manifest.ContributionType.MAINTAINER))
            if( dryRun ) {
                println "Pipeline details:"
                println "  Name: ${manifest.name}"
                println "  Version: ${manifest.version}"
                println "  Files: ${files.size()}"
                println "  Size: ${size}"
                println "  Checksum: ${checksum}"
                println ""
                println "Dry run complete. Run without -dry-run to publish to the registry."
                return
            }
            final registryConfig = projectConfig(dir).navigate('registry') as RegistryConfig ?: new RegistryConfig()
            final registry = client ?: RegistryClientFactory.forConfig(registryUrl ? new RegistryConfig(url: registryUrl, apiKey: registryConfig.apiKey) : registryConfig)
            final ref = "${manifest.name}@${manifest.version}"
            println "Publishing pipeline ${ref}..."
            final long releaseId
            try {
                releaseId = registry.createPipelineRelease(manifest.name, request).releaseId
            }
            catch( RegistryException e ) {
                throw new AbortOperationException("Cannot publish pipeline ${ref}: ${e.message}", e)
            }
            try {
                upload(registry, releaseId, bundle)
            }
            catch( RegistryException e ) {
                throw new AbortOperationException("Upload of pipeline ${ref} failed: ${e.message} -- publish again; an unfinished upload blocks this version for up to 5 minutes", e)
            }
            println "Published pipeline ${ref}"
        }
        finally {
            Files.deleteIfExists(bundle)
        }
    }

    private static boolean hasEntryWorkflow(Path main) {
        final source = new ScriptParser().parse(main.toFile())
        return !source.errorCollector.hasErrors() && (source.AST as ScriptNode)?.entry != null
    }

    // the draft still accepts an upload after a server or network error
    private static void upload(RegistryClient registry, long releaseId, Path bundle) {
        try {
            registry.uploadPipelineRelease(releaseId, bundle)
        }
        catch( RegistryException e ) {
            if( e.statusCode in 1..499 )
                throw e
            registry.uploadPipelineRelease(releaseId, bundle)
        }
    }

    private void printDryRunInfo(ModuleSpec spec) {
        println "✓ Module structure is valid"
        println ""
        println "Module details:"
        println "  Name: ${spec.name}"
        println "  Version: ${spec.version}"
        println "  Description: ${spec.description}"
        println "  License: ${spec.license}"
        if( spec.authors ) {
            println "  Authors: ${spec.authors.join(', ')}"
        }
        if( spec.keywords ) {
            println "  Keywords: ${spec.keywords.join(', ')}"
        }
        if( spec.requires || spec.requiresModules ) {
            println "  Requires:"
            spec.requires?.each { name, version ->
                println "    - ${name}: ${version}"
            }
            spec.requiresModules?.each { module ->
                println "    - module: ${module}"
            }
        }
        println ""
        println "Dry run complete. Module is ready to publish."
        println "Run without -dry-run to publish to the registry."
    }

    /**
     * Determine if the specified module is a local path or a reference
     * @param module
     * @return
     */
    private Path determineModuleDir(String module) {
        //If local path exists return this path as module dir
        if( Paths.get(module).exists() )
            return Paths.get(module).toAbsolutePath().normalize()
        if( ScriptModuleResolver.isLocalModule(module) )
            throw new AbortOperationException("Module path not found: $module")

        final ref =  ModuleReference.parse(module)
        final localStorage = new ModuleStorage(root ?: Paths.get('.').toAbsolutePath().normalize())

        if (!localStorage.isInstalled(ref)){
            throw new AbortOperationException("No module directory found for $module")
        }
        moduleReference = ref
        return localStorage.getModuleDir(ref)
    }
}
