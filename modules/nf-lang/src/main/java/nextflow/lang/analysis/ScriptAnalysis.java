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
import java.util.Comparator;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.function.Predicate;

import nextflow.lang.ast.Expr;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.resolve.CallArity;
import nextflow.lang.resolve.LibIndex;
import nextflow.lang.resolve.Module;
import nextflow.lang.resolve.ModuleGraph;
import nextflow.lang.resolve.Resolution;
import nextflow.lang.resolve.Resolver;
import nextflow.lang.resolve.SourceLoader;
import nextflow.lang.types.ClassResolver;
import nextflow.lang.types.Stdlib;
import nextflow.lang.types.Type;
import nextflow.lang.types.TypeChecker;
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
 * <p>Typed modules without errors are type-checked, after the modules they
 * include.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class ScriptAnalysis {

    private final ModuleGraph graph;

    private final Resolver resolver;

    private final TypeChecker typeChecker;

    private final Map<Module,List<Diagnostic>> checks = new IdentityHashMap<>();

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
        this(stdlib, loader, projectDir, lib, null, false);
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
        this.resolver = new Resolver(stdlib, graph, libClasses, classes);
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
     * The resolved names of a well-formed module, or null.
     *
     * @param module
     */
    public Resolution resolution(Module module) {
        requireAnalyzed();
        return module.isWellFormed() ? resolver.resolver(module).resolution() : null;
    }

    /**
     * The types of a typed module without errors, or null.
     *
     * @param module
     */
    public Typing typing(Module module) {
        requireAnalyzed();
        return typeChecker.typing(module);
    }

    /**
     * The type of an expression of a well-formed module. The expressions of
     * a module that was not type-checked have the types that can be computed
     * without checking it.
     *
     * @param module
     * @param expr
     */
    public Type typeOf(Module module, Expr expr) {
        requireAnalyzed();
        return typeChecker.typeOf(module, expr);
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
