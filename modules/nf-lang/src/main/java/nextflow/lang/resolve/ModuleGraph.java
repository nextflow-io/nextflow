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
package nextflow.lang.resolve;

import java.io.IOException;
import java.net.URI;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Collection;
import java.util.HashSet;
import java.util.IdentityHashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import nextflow.lang.ast.Decl;

/**
 * The scripts of a program: the scripts that are added, and the scripts
 * that they include, directly or indirectly. Each script is parsed once.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class ModuleGraph {

    private final SourceLoader loader;

    private final Path projectDir;

    private final Map<Path,Module> modules = new LinkedHashMap<>();

    // resolving a remote module may install it, so each include is resolved once
    private final Map<Decl.Include,IncludeTarget> targets = new IdentityHashMap<>();

    /**
     * @param loader
     * @param projectDir the project directory, used to resolve remote modules
     */
    public ModuleGraph(SourceLoader loader, Path projectDir) {
        this.loader = loader;
        this.projectDir = projectDir;
    }

    /**
     * Parse a script and the scripts that it includes, unless they were
     * parsed already.
     *
     * @param path
     * @return the module, or null if the file does not exist
     */
    public Module add(Path path) {
        return addIncludes(load(normalize(path)));
    }

    /**
     * Parse the text of a script, unless a script with the same path was
     * parsed already, and the scripts that it includes.
     *
     * @param path the path of the script, which need not exist
     * @param text
     */
    public Module add(Path path, String text) {
        var normal = normalize(path);
        var result = modules.get(normal);
        if( result == null ) {
            result = Module.parse(normal, text);
            modules.put(normal, result);
        }
        return addIncludes(result);
    }

    /**
     * Add scripts that were parsed already, then parse the scripts that they
     * include, unless they were added or parsed already.
     *
     * @param parsed scripts parsed with {@link Module#parse}
     * @throws IllegalArgumentException if another script with the same path
     *     was added or parsed already
     */
    public void add(Collection<Module> parsed) {
        for( var module : parsed ) {
            var existing = modules.putIfAbsent(module.path(), module);
            if( existing != null && existing != module )
                throw new IllegalArgumentException("Another script with the same path was added: " + module.path());
        }
        for( var module : parsed )
            addIncludes(module);
    }

    private Module addIncludes(Module result) {
        if( result == null )
            return null;
        var queue = new ArrayDeque<Module>();
        queue.add(result);
        while( !queue.isEmpty() ) {
            var module = queue.remove();
            // the includes of a script with syntax errors are not resolved
            if( !module.isWellFormed() )
                continue;
            for( var decl : module.root().decls() ) {
                if( !(decl instanceof Decl.Include include) )
                    continue;
                if( !(target(module, include) instanceof IncludeTarget.Script s) )
                    continue;
                var path1 = Path.of(s.uri());
                if( modules.containsKey(path1) )
                    continue;
                var included = load(path1);
                if( included != null )
                    queue.add(included);
            }
        }
        return result;
    }

    private Module load(Path path) {
        var existing = modules.get(path);
        if( existing != null )
            return existing;
        String text;
        try {
            text = loader.read(path);
        }
        catch( IOException e ) {
            text = null;
        }
        if( text == null )
            return null;
        var result = Module.parse(path, text);
        modules.put(path, result);
        return result;
    }

    /**
     * The module with the given path, or null.
     *
     * @param path
     */
    public Module get(Path path) {
        return modules.get(normalize(path));
    }

    public Module get(URI uri) {
        return modules.get(Path.of(uri).normalize());
    }

    /** The modules, in the order in which they were parsed. */
    public Collection<Module> modules() {
        return modules.values();
    }

    public Path projectDir() {
        return projectDir;
    }

    /**
     * What the source of an include refers to.
     *
     * @param module the including module
     * @param include
     */
    public IncludeTarget target(Module module, Decl.Include include) {
        return targets.computeIfAbsent(include, k -> resolve(module, include));
    }

    private IncludeTarget resolve(Module module, Decl.Include include) {
        var source = include.source().value();
        if( source.startsWith("plugin/") )
            return new IncludeTarget.Plugin(source.substring("plugin/".length()));
        try {
            return new IncludeTarget.Script(IncludePaths.getIncludeUri(module.uri(), source, projectDir));
        }
        catch( Exception e ) {
            return new IncludeTarget.Invalid(e.getMessage());
        }
    }

    /**
     * Order the given modules so that a module appears after every module
     * it includes, via depth-first post-order traversal. Only includes
     * among the given modules are considered.
     *
     * @param modules
     */
    public List<Module> orderByDependencies(Collection<Module> modules) {
        var given = new HashSet<Module>(modules);
        var result = new ArrayList<Module>(modules.size());
        var visited = new HashSet<Module>();
        for( var module : modules )
            visit(module, given, visited, result);
        return result;
    }

    private void visit(Module module, Set<Module> given, Set<Module> visited, List<Module> result) {
        if( !visited.add(module) )
            return;
        for( var decl : module.root().decls() ) {
            if( !(decl instanceof Decl.Include include) )
                continue;
            if( !(target(module, include) instanceof IncludeTarget.Script s) )
                continue;
            var dep = get(s.uri());
            if( dep != null && given.contains(dep) )
                visit(dep, given, visited, result);
        }
        result.add(module);
    }

    private static Path normalize(Path path) {
        return path.toAbsolutePath().normalize();
    }
}
