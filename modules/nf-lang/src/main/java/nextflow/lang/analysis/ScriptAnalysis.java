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
package nextflow.lang.analysis;

import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.Comparator;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.function.Predicate;

import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Node;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.resolve.CallArity;
import nextflow.lang.resolve.LibIndex;
import nextflow.lang.resolve.Module;
import nextflow.lang.resolve.ModuleGraph;
import nextflow.lang.resolve.PluginFunctions;
import nextflow.lang.resolve.Resolution;
import nextflow.lang.resolve.Resolver;
import nextflow.lang.resolve.SourceLoader;
import nextflow.lang.resolve.Symbol;
import nextflow.lang.types.Assignability;
import nextflow.lang.types.ClassResolver;
import nextflow.lang.types.MethodDecl;
import nextflow.lang.types.ParamDecl;
import nextflow.lang.types.PropertyDecl;
import nextflow.lang.types.Stdlib;
import nextflow.lang.types.Type;
import nextflow.lang.types.TypeChecker;
import nextflow.lang.types.TypeDecl;
import nextflow.lang.types.Typing;

/**
 * The analysis of the scripts of a program, for lint, the language server,
 * and the runtime.
 *
 * <pre>
 * var analysis = new ScriptAnalysis(Stdlib.standard(), new FileSourceLoader(), projectDir);
 * var module = analysis.add(path);   // parse, and load includes transitively
 * analysis.analyze();
 * analysis.diagnostics(module);
 * </pre>
 *
 * <p>The language server parses scripts itself, possibly in parallel, and
 * analyzes them with a new analysis for each build:
 *
 * <pre>
 * var module = Module.parse(path, text);   // thread-safe
 * analysis.add(List.of(module, ...));     // parse missing includes through the loader
 * analysis.analyze();
 * </pre>
 *
 * <p>Typed modules without errors are type-checked, after the modules they
 * include. A module with syntax errors is not checked: only its syntax errors
 * are reported, but its names are resolved as far as possible, on demand
 * (see {@link #resolution}), and the types of its expressions can be queried.
 *
 * <p>An analysis is not thread-safe. It does not change the modules, so the
 * same modules analyzed again give the same results, in which nodes and
 * declarations have the same ids.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class ScriptAnalysis {

    private final ModuleGraph graph;

    private final Resolver resolver;

    private final TypeChecker typeChecker;

    private final Map<Module,List<Diagnostic>> checks = new IdentityHashMap<>();

    private final Set<Module> lazilyResolved = Collections.newSetFromMap(new IdentityHashMap<>());

    private boolean analyzed;

    /**
     * @param stdlib
     * @param loader
     * @param projectDir the project directory, whose {@code lib/} classes and
     *     remote modules scripts can use, or null
     */
    public ScriptAnalysis(Stdlib stdlib, SourceLoader loader, Path projectDir) {
        this(stdlib, loader, projectDir, LibIndex.of(projectDir));
    }

    public ScriptAnalysis(Stdlib stdlib, SourceLoader loader, Path projectDir, LibIndex lib) {
        this(stdlib, loader, projectDir, lib, PluginFunctions.NONE);
    }

    /**
     * @param stdlib
     * @param loader
     * @param projectDir
     * @param lib the classes declared in {@code lib/}
     * @param plugins the functions of the plugins that scripts include
     */
    public ScriptAnalysis(Stdlib stdlib, SourceLoader loader, Path projectDir, LibIndex lib, PluginFunctions plugins) {
        this(stdlib, loader, projectDir, lib, null, false, plugins);
    }

    /**
     * @param stdlib
     * @param loader
     * @param projectDir
     * @param lib the classes declared in {@code lib/}
     * @param runtimeClasses the classes of the runtime, which decide whether a
     *     qualified name that is not in the JDK is a class, so that a misspelled
     *     class name is not defined; or null if they are not known (then such a
     *     name is an opaque class)
     * @param includesLib whether the runtime classes include the classes of
     *     {@code lib/} (the runtime), which then decide the {@code lib/}
     *     classes instead of the index; if not (lint), a qualified name that
     *     {@code lib/} may declare is an opaque class
     */
    public ScriptAnalysis(Stdlib stdlib, SourceLoader loader, Path projectDir, LibIndex lib, ClassResolver runtimeClasses, boolean includesLib) {
        this(stdlib, loader, projectDir, lib, runtimeClasses, includesLib, PluginFunctions.NONE);
    }

    private ScriptAnalysis(Stdlib stdlib, SourceLoader loader, Path projectDir, LibIndex lib, ClassResolver runtimeClasses, boolean includesLib, PluginFunctions plugins) {
        Predicate<String> libClasses = lib::mayDeclareSimple;
        Predicate<String> classes = null;
        if( runtimeClasses != null && includesLib ) {
            // the runtime has the lib/ classes, including those that the index
            // does not have (e.g. in a jar or in a lib directory given with
            // `-lib`), and not those that it cannot load (e.g. in a subdirectory)
            libClasses = name -> runtimeClasses.resolve(name) != null;
            classes = name -> runtimeClasses.resolveQualified(name) != null;
        }
        else if( runtimeClasses != null ) {
            classes = name -> runtimeClasses.resolveQualified(name) != null || lib.mayDeclare(name);
        }
        this.graph = new ModuleGraph(loader, projectDir);
        this.resolver = new Resolver(stdlib, graph, libClasses, classes, plugins);
        this.typeChecker = new TypeChecker(resolver);
    }

    /**
     * Parse a script and the scripts that it includes.
     *
     * @param path
     * @return the module, or null if the file does not exist
     */
    public Module add(Path path) {
        if( analyzed )
            throw new IllegalStateException("Scripts cannot be added after the analysis");
        return graph.add(path);
    }

    /**
     * Parse the text of a script and the scripts that it includes. The path
     * is used to resolve includes and need not exist.
     *
     * @param path
     * @param text
     */
    public Module add(Path path, String text) {
        if( analyzed )
            throw new IllegalStateException("Scripts cannot be added after the analysis");
        return graph.add(path, text);
    }

    /**
     * Add scripts that were parsed already, then parse the scripts that they
     * include and that were not added, through the loader.
     *
     * @param modules scripts parsed with {@link Module#parse}
     * @throws IllegalArgumentException if another script with the same path
     *     was added already
     */
    public void add(Collection<Module> modules) {
        if( analyzed )
            throw new IllegalStateException("Scripts cannot be added after the analysis");
        graph.add(modules);
    }

    /**
     * Declare the type of {@code params} in the entry workflow of a script
     * without a params block, e.g. from the parameter schema of the pipeline
     * (see {@link TypeDecl#ofParams}), so that typed scripts check the
     * params against it. A param that it does not declare is not reported.
     *
     * @param module
     * @param type the type of {@code params}, whose declaration is a {@code ParamsMap}
     */
    public void declareParams(Module module, Type type) {
        if( analyzed )
            throw new IllegalStateException("Params cannot be declared after the analysis");
        if( !Assignability.isParams(type) )
            throw new IllegalArgumentException("Not a params type: " + type);
        typeChecker.declareParams(module, type);
    }

    /** The modules, including the included modules, in the order in which they were parsed. */
    public Collection<Module> modules() {
        return graph.modules();
    }

    public Module module(Path path) {
        return graph.get(path);
    }

    /**
     * Order the given modules so that a module appears after every module
     * it includes.
     *
     * @param modules
     */
    public List<Module> orderByDependencies(Collection<Module> modules) {
        return graph.orderByDependencies(modules);
    }

    /**
     * Resolve the names of every well-formed module, then check the call
     * arity of each untyped module and the types of each typed module,
     * if the module has no errors.
     */
    public void analyze() {
        if( analyzed )
            return;
        analyzed = true;
        var modules = graph.modules().stream().filter(Module::isWellFormed).toList();
        for( var module : modules )
            resolver.resolver(module).resolve();
        var typed = new ArrayList<Module>();
        for( var module : modules ) {
            var resolution = resolver.resolver(module).finish();
            var result = new ArrayList<>(resolution.diagnostics());
            var hasErrors = module.parse().hasErrors() || result.stream().anyMatch(Diagnostic::isError);
            if( !module.root().typed() && !hasErrors )
                result.addAll(CallArity.check(resolver, module));
            if( module.root().typed() && !hasErrors )
                typed.add(module);
            checks.put(module, result);
        }
        // included modules are checked before the modules that include them
        for( var module : graph.orderByDependencies(typed) )
            checks.get(module).addAll(typeChecker.check(module).diagnostics());
        typeChecker.freeze();
    }

    /**
     * Check the call arity of a typed module, which the analysis checks only
     * for untyped modules (the type checker checks the calls of typed
     * modules). The runtime fails on these errors in any module, as before
     * it ran the type checker.
     *
     * @param module a well-formed module
     */
    public List<Diagnostic> callArity(Module module) {
        requireAnalyzed();
        return CallArity.check(resolver, module);
    }

    /**
     * The resolved names of a module. The names of a module with syntax
     * errors are resolved on first use, as far as possible; their
     * diagnostics are not reported.
     *
     * @param module a module of this analysis
     * @throws IllegalStateException if resolving the module failed before
     */
    public Resolution resolution(Module module) {
        requireAnalyzed();
        if( graph.get(module.path()) != module )
            throw new IllegalArgumentException("The script is not part of the analysis: " + module);
        var result = resolver.resolver(module);
        if( result.resolution() == null ) {
            // only a module with syntax errors is not resolved by analyze();
            // it is resolved once, so a failure is not retried on partial state
            if( !lazilyResolved.add(module) )
                throw new IllegalStateException("The names of the script could not be resolved: " + module);
            result.resolve();
            result.finish();
        }
        return result.resolution();
    }

    /**
     * The types of a typed module without errors, or null. The tables do not
     * change after the analysis: the results of later queries (such as
     * {@link #typeOf}) are cached apart.
     *
     * @param module
     */
    public Typing typing(Module module) {
        requireAnalyzed();
        return typeChecker.typing(module);
    }

    /**
     * The type of an expression of a module. The expressions of a module
     * that was not type-checked (an untyped module, or one with errors) have
     * the types that can be computed without checking it.
     *
     * @param module a module of this analysis
     * @param expr
     */
    public Type typeOf(Module module, Expr expr) {
        resolution(module);
        return typeChecker.typeOf(module, expr);
    }

    /**
     * The type of a local variable or param of a module: its inferred type,
     * or else its declared type.
     *
     * @param module a module of this analysis
     * @param local a variable of the module
     */
    public Type typeOf(Module module, Symbol.Local local) {
        resolution(module);
        return typeChecker.typeOf(module, local);
    }

    /**
     * The method of the standard library (or the function of the script)
     * that a call ({@code Expr.Call}, {@code Expr.Invoke}) or a directive
     * of a module resolves to, or null. The target of a call that was not
     * type-checked is resolved from the types that can be computed without
     * checking the module. A call of a process, workflow or agent has no
     * target (see {@link Resolution#refs()}).
     *
     * @param module a module of this analysis
     * @param node
     */
    public MethodDecl methodTarget(Module module, Node node) {
        resolution(module);
        return typeChecker.methodTarget(module, node);
    }

    /**
     * The property that a property access of a module resolves to, or null
     * (e.g. a field of a record type, which has no declaration).
     *
     * @param module a module of this analysis
     * @param node
     */
    public PropertyDecl propertyTarget(Module module, Expr.Property node) {
        resolution(module);
        return typeChecker.propertyTarget(module, node);
    }

    /**
     * The named param that a named argument of a module resolves to, or null.
     *
     * @param module a module of this analysis
     * @param node
     */
    public ParamDecl.NamedParam namedParam(Module module, Expr.NamedArg node) {
        resolution(module);
        return typeChecker.namedParam(module, node);
    }

    /**
     * The diagnostics of the analysis of a module (not of the parser), in
     * the order of the checks.
     *
     * @param module
     */
    public List<Diagnostic> analysisDiagnostics(Module module) {
        requireAnalyzed();
        return checks.getOrDefault(module, List.of());
    }

    /**
     * All diagnostics of a module, sorted by position: those of the parser
     * (only the syntax errors if the module is not well-formed), and those
     * of the analysis.
     *
     * @param module
     */
    public List<Diagnostic> diagnostics(Module module) {
        requireAnalyzed();
        var parse = module.parse();
        var result = new ArrayList<Diagnostic>();
        for( var d : parse.diagnostics() ) {
            if( module.isWellFormed() || parse.isSyntaxError(d) )
                result.add(d);
        }
        result.addAll(analysisDiagnostics(module));
        result.sort(Comparator.comparingInt(d -> d.span().start()));
        return result;
    }

    private void requireAnalyzed() {
        if( !analyzed )
            throw new IllegalStateException("The scripts are not analyzed yet");
    }
}
