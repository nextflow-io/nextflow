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

package nextflow.module

import java.nio.file.Files
import java.nio.file.Path

import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import nextflow.exception.AbortOperationException
import nextflow.lang.analysis.ScriptAnalysis
import nextflow.lang.ast.Decl
import nextflow.lang.ast.Expr
import nextflow.lang.ast.ScriptFile
import nextflow.lang.ast.Section
import nextflow.lang.diag.Diagnostic
import nextflow.lang.parse.Lexer
import nextflow.lang.parse.Parser
import nextflow.lang.resolve.FileSourceLoader
import nextflow.lang.resolve.IncludePaths
import nextflow.lang.resolve.Module
import nextflow.lang.source.SourceFile
import nextflow.lang.types.Stdlib
import org.yaml.snakeyaml.Yaml

import static nextflow.module.ModuleSpec.ModuleParam

/**
 * Factory methods for module specs.
 *
 * @author Jorge Ejarque <jorge.ejarque@seqera.io>
 * @author Ben Sherman <bentshermann@gmail.com>
 */
@Slf4j
@CompileStatic
class ModuleSpecFactory {

    private static final List<String> MODULE_SPEC_FIELDS = [
        'name',
        'version',
        'kind',
        'description',
        'keywords',
        'license',
        'authors',
        'maintainers',
        'requires',
        'tools',
        'input',
        'output',
        'topics'
    ]

    private static final List<String> PARAM_SPEC_FIELDS = [
        'name',
        'type',
        'description',
    ]

    /**
     * Generate a module spec from the module script.
     *
     * The module name is inferred from the process name. The
     * module input/output spec is inferred from the process
     * input/output declarations.
     *
     * Additional overrides can be provided as named arguments:
     *
     * - namespace: String
     * - name: String
     * - version: String
     * - description: String
     * - license: String
     * - authors: List<String>
     *
     * @param opts
     * @param path
     * @param oldSpec
     */
    static ModuleSpec fromScript(Map opts = [:], Path path, ModuleSpec oldSpec) {
        // parse process or workflow definition from script
        final script = analyzeScript(path)
        final decls = script.module.root().decls()
        final processes = decls.findAll { it instanceof Decl.Process } as List<Decl.Process>
        final workflows = decls.findAll { it instanceof Decl.Workflow } as List<Decl.Workflow>

        if( processes.size() + workflows.size() != 1 )
            throw new AbortOperationException("Module script should define a single process or workflow: ${path}")

        // determine module kind
        final kind = !processes.isEmpty() ? ModuleSpec.KIND_PROCESS : ModuleSpec.KIND_WORKFLOW

        // create initial module spec
        final spec = new ModuleSpec()
        spec.kind = kind
        spec.version = opts.version as String ?: oldSpec.version
        spec.description = opts.description as String ?: oldSpec.description
        spec.keywords = oldSpec.keywords
        spec.license = opts.license as String ?: oldSpec.license
        spec.authors = opts.authors as List<String> ?: oldSpec.authors
        spec.maintainers = oldSpec.maintainers
        spec.requires = oldSpec.requires
        spec.requiresModules = inferRequiresModules(path, oldSpec)
        spec._passthrough = oldSpec._passthrough

        // infer remaining properties from module script
        return kind == ModuleSpec.KIND_PROCESS
            ? fromProcessScript(opts, oldSpec, spec, script, processes[0])
            : fromWorkflowScript(opts, oldSpec, spec, script, workflows[0])
    }

    private static ModuleSpec fromProcessScript(Map opts, ModuleSpec oldSpec, ModuleSpec spec, AnalyzedScript script, Decl.Process process) {
        spec.name = opts.name ?: "${opts.namespace}/${process.name().text().toLowerCase()}"
        spec.tools = oldSpec.tools

        if( !isTyped(script.module.root(), process) ) {
            final visitor = new ModuleSpecVisitorV1(oldSpec)
            spec.inputs = visitor.visitInputs(process)
            spec.outputs = visitor.visitOutputs(process)
            spec.topics = visitor.visitTopics(process)
        }
        else {
            final visitor = new ModuleSpecVisitorV2(oldSpec, script.analysis, script.module)
            spec.inputs = visitor.visitInputs(process)
            spec.outputs = visitor.visitOutputs(process)
            spec.topics = visitor.visitTopics(process)
        }

        return spec
    }

    private static ModuleSpec fromWorkflowScript(Map opts, ModuleSpec oldSpec, ModuleSpec spec, AnalyzedScript script, Decl.Workflow workflow) {
        spec.name = opts.name ?: "${opts.namespace}/${workflow.name().text().toLowerCase()}"

        final visitor = new ModuleSpecVisitorV2(oldSpec, script.analysis, script.module)
        spec.inputs = visitor.visitTakes(workflow)
        spec.outputs = visitor.visitEmits(workflow)

        return spec
    }

    /**
     * Whether a declaration comes after a feature flag that enables static
     * typing, i.e. a process is a typed process.
     */
    private static boolean isTyped(ScriptFile root, Decl decl) {
        for( final d : root.decls() ) {
            if( d.is(decl) )
                return false
            if( d instanceof Decl.FeatureFlag && ((Decl.FeatureFlag) d).name().text() == 'nextflow.enable.types' && ((Decl.FeatureFlag) d).value() instanceof Expr.BoolLit && ((Expr.BoolLit) ((Decl.FeatureFlag) d).value()).value() )
                return true
        }
        return false
    }

    /**
     * The modules included by a module script, split into remote modules (registry references)
     * and local modules (a relative or absolute path).
     */
    static class ScriptIncludes {
        final List<String> remote
        final List<String> local

        ScriptIncludes(List<String> remote, List<String> local) {
            this.remote = remote
            this.local = local
        }
    }

    /**
     * The modules included by the given module script, in declaration order and de-duplicated.
     * Parsing is syntactic only, so includes of not-yet-installed modules do not cause a failure.
     */
    static ScriptIncludes includes(Path path) {
        final remote = new LinkedHashSet<String>()
        final local = new LinkedHashSet<String>()
        for( final decl : parseScript(path).decls() ) {
            if( decl !instanceof Decl.Include )
                continue
            final source = ((Decl.Include) decl).source().value()
            // a plugin extension is not a module and is resolved by the plugin system, so it is
            // neither a local include nor a registry dependency
            if( source.startsWith('plugin/') )
                continue
            // a script path is a local include, whether or not it is prefixed with `./`
            if( IncludePaths.isLocalModule(source) || source.endsWith('.nf') )
                local.add(source)
            else
                remote.add(source)
        }
        return new ScriptIncludes(new ArrayList<String>(remote), new ArrayList<String>(local))
    }

    /**
     * Infer a module's {@code requires.modules} dependencies from the include declarations in its
     * script, so that the declared dependencies cannot drift from what the module actually
     * includes. A module can only include registry modules -- a module is distributed on its own,
     * so a local include would not resolve for a consumer.
     *
     * An include declares only the module name, so each dependency is pinned to an exact version
     * taken from the previous spec if the module is still included, otherwise from the locally
     * vendored copy of the dependency.
     *
     * @param path    the module script
     * @param oldSpec the previous module spec, whose pinned versions are preserved
     */
    static List<String> inferRequiresModules(Path path, ModuleSpec oldSpec) {
        final includes = includes(path)
        if( includes.local )
            throw new AbortOperationException("Module script cannot include local modules: ${includes.local.join(', ')} -- a module can only include registry modules")

        // versions pinned by the previous spec
        final pinned = new HashMap<String, String>()
        for( final dep : oldSpec.requiresModules ) {
            final parsed = ModuleResolver.parseDependency(dep)
            pinned.put(parsed.reference.fullName, parsed.version)
        }

        // the module's dependencies are vendored under its own `modules` directory
        final storage = new ModuleStorage(path.parent)

        final result = new ArrayList<String>()
        for( final source : includes.remote ) {
            final reference = ModuleReference.parse(source)
            final name = reference.fullName
            final version = pinned.get(name)
                ?: (storage.isInstalled(reference) ? storage.getInstalledModule(reference).installedVersion : null)
            if( !version )
                throw new AbortOperationException("Cannot determine the version of module dependency '${name}' -- install it with 'nextflow module install ${name}' and try again")
            result.add("${name}@${version}".toString())
        }
        return result
    }

    static ModuleSpec fromScript(Map opts = [:], Path path) {
        return fromScript(opts, path, new ModuleSpec())
    }

    /**
     * A module script, analyzed with the scripts that it includes.
     */
    private static class AnalyzedScript {
        final ScriptAnalysis analysis
        final Module module

        AnalyzedScript(ScriptAnalysis analysis, Module module) {
            this.analysis = analysis
            this.module = module
        }
    }

    /**
     * Parse and analyze a module script (incl. include resolution), failing
     * on errors.
     *
     * @param path the module script
     */
    private static AnalyzedScript analyzeScript(Path path) {
        final analysis = new ScriptAnalysis(Stdlib.standard(), new FileSourceLoader(), null)
        final module = analysis.add(path)
        if( module == null )
            throw new AbortOperationException("Module script not found: ${path}")
        analysis.analyze()
        if( !module.isWellFormed() || analysis.diagnostics(module).any { Diagnostic d -> d.isError() } )
            throw new AbortOperationException("Error parsing module script -- run `nextflow lint ${path}` to check for errors")
        return new AnalyzedScript(analysis, module)
    }

    /**
     * Parse a module script, failing on parse errors. Parsing is syntactic
     * only, so that includes of not-yet-installed modules do not cause a
     * failure.
     *
     * @param path the module script
     */
    private static ScriptFile parseScript(Path path) {
        final source = new SourceFile(path.toString(), Files.readString(path))
        final parse = Parser.parseScript(Lexer.lex(source, true))
        final hasErrors = parse.diagnostics().any { Diagnostic d -> d.isError() && (parse.wellFormed() || parse.isSyntaxError(d)) }
        if( hasErrors )
            throw new AbortOperationException("Error parsing module script -- run `nextflow lint ${path}` to check for errors")
        return parse.root()
    }

    /**
     * The workflows of a script: its named workflows, its entry workflow, or
     * its statements if it has no declarations.
     */
    private static List<Decl> workflows(ScriptFile root) {
        return root.decls().findAll { Decl d -> d instanceof Decl.Workflow || d instanceof Decl.UnnamedWorkflow || d instanceof Decl.Snippet }
    }

    /**
     * @return true if the given module script defines at least one workflow. Parsing is
     * syntactic only, so a workflow that includes not-yet-installed modules still validates.
     */
    static boolean definesWorkflow(Path path) {
        return !workflows(parseScript(path)).isEmpty()
    }

    /**
     * The take/emit arity of a workflow, used to reconcile a workflow module's
     * {@code take:}/{@code emit:} interface with its meta.yml input/output.
     */
    static class WorkflowInterface {
        final int takes
        final int emits

        WorkflowInterface(int takes, int emits) {
            this.takes = takes
            this.emits = emits
        }
    }

    /**
     * The take/emit arity of every workflow defined by the given script. Parsing is
     * syntactic only, so a workflow that includes not-yet-installed modules still parses.
     */
    static List<WorkflowInterface> workflowInterfaces(Path path) {
        final List<WorkflowInterface> result = []
        for( final decl : workflows(parseScript(path)) ) {
            if( decl instanceof Decl.Workflow ) {
                final wf = (Decl.Workflow) decl
                final takes = wf.take() != null ? wf.take().params().size() : 0
                final emits =
                    wf.emit() instanceof Section.EmitValue ? 1 :
                    wf.emit() instanceof Section.EmitNamed ? ((Section.EmitNamed) wf.emit()).outputs().size() :
                    0
                result.add(new WorkflowInterface(takes, emits))
            }
            else {
                result.add(new WorkflowInterface(0, 0))
            }
        }
        return result
    }

    /**
     * Load a module spec from a yaml file
     *
     * @param path
     */
    static ModuleSpec fromYaml(Path path) {
        if( !Files.exists(path) ) {
            throw new AbortOperationException("Module spec not found: ${path}")
        }

        try( final stream = Files.newInputStream(path) ) {
            final data = new Yaml().load(stream) as Map<String, Object>

            final spec = new ModuleSpec()
            spec.name = data.name as String
            spec.version = data.version as String
            spec.kind = data.kind as String
            spec.description = data.description as String
            spec.keywords = data.keywords as List<String> ?: []
            spec.license = data.license as String
            spec.authors = data.authors as List<String> ?: []
            spec.maintainers = data.maintainers as List<String> ?: []
            parseRequires(data.requires, spec)
            spec.tools = data.tools as List<Map> ?: []

            final inputs = data.input
            if( inputs instanceof List )
                spec.inputs = inputs.collect { moduleParam(it) }
            else if( inputs != null )
                throw new Exception("invalid spec inputs")

            final outputs = data.output
            if( outputs instanceof List )
                spec.outputs = outputs.collect { moduleParam(it) }
            else if( outputs instanceof Map )
                spec.outputs = outputs.entrySet().collect { e -> moduleParam(e.value) }
            else if( outputs != null )
                throw new Exception("invalid spec outputs")

            final topics = data.topics
            if( topics instanceof List )
                spec.topics = topics.collect { moduleParam(it) }
            else if( topics instanceof Map )
                spec.topics = topics.entrySet().collect { e -> moduleParam(e.value) }
            else if( topics != null )
                throw new Exception("invalid spec topics")

            spec._passthrough = data.subMap(data.keySet() - MODULE_SPEC_FIELDS)

            return spec
        }
        catch( AbortOperationException e ) {
            throw e
        }
        catch( Exception e ) {
            throw new AbortOperationException("Failed to parse module spec: ${path}", e)
        }
    }

    /**
     * Parse the `requires` block, separating the transitive module dependency
     * list (`requires.modules`) from scalar constraints (e.g. `requires.nextflow`).
     *
     * @param requires the raw `requires` value from the parsed yaml
     * @param spec the module spec to populate
     */
    private static void parseRequires(Object requires, ModuleSpec spec) {
        if( requires == null ) {
            spec.requires = [:]
            spec.requiresModules = []
            return
        }
        if( requires !instanceof Map )
            throw new Exception("invalid spec requires")
        final reqMap = requires as Map<String, Object>
        final mods = reqMap.get('modules')
        if( mods instanceof List )
            spec.requiresModules = mods.collect { it as String }
        else if( mods != null )
            throw new Exception("invalid spec requires.modules")
        else
            spec.requiresModules = []
        final scalar = new LinkedHashMap<String, String>()
        for( final entry : reqMap.entrySet() ) {
            if( entry.key == 'modules' )
                continue
            if( entry.value != null )
                scalar[entry.key as String] = entry.value as String
        }
        spec.requires = scalar
    }

    /**
     * Load a module input/output from the YAML representation.
     *
     * Supports multiple structures:
     * - Tuples/records: list of param specs
     * - New module spec format: {name: "...", type: "..."}
     * - Old nf-core format: {<name>: {type: "...", ...}}
     *
     * @param item
     */
    private static ModuleParam moduleParam(Object item) {
        if( item instanceof List ) {
            // tuple/record param
            return moduleParamList(item)
        }

        if( item instanceof Map ) {
            // paramSpec or nf-core param
            return moduleParamMap(item)
        }

        throw new Exception("Invalid module param spec")
    }

    private static ModuleParam moduleParamList(List item) {
        final components = item.collect { moduleParam(it) }
        if( components.size() == 1 )
            return components[0]
        return new ModuleParam(
            name: null,
            type: null,
            components: components
        )
    }

    private static ModuleParam moduleParamMap(Map item) {
        if( item.size() == 1 && item.values().first() instanceof Map ) {
            // Old nf-core format: {<name>: {type: "...", description: "..."}}
            final name = item.keySet().first()
            final value = item[name] as Map
            return new ModuleParam(
                name: name,
                type: value['type'] as String,
                description: value['description'] as String,
                _passthrough: value.subMap(value.keySet() - PARAM_SPEC_FIELDS)
            )
        }
        else {
            // New paramSpec format: {name: "...", type: "..."}
            return new ModuleParam(
                name: item['name'] as String,
                type: item['type'] as String,
                description: item['description'] as String,
                _passthrough: item.subMap(item.keySet() - PARAM_SPEC_FIELDS)
            )
        }
    }

}
