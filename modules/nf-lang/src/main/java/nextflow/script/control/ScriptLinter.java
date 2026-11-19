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
package nextflow.script.control;

import java.io.File;
import java.net.URI;
import java.nio.file.Path;
import java.util.Collection;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import nextflow.lang.analysis.ScriptAnalysis;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.format.Formatter;
import nextflow.lang.format.FormattingOptions;
import nextflow.lang.resolve.FileSourceLoader;
import nextflow.lang.resolve.LibIndex;
import nextflow.lang.resolve.Module;
import nextflow.lang.types.ClassResolver;
import nextflow.lang.types.Stdlib;

/**
 * Analyze scripts for lint ({@link ScriptAnalysis}) and collect the errors
 * and warnings of each script ({@link LintSource}). Scripts are formatted
 * with {@link Formatter}.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class ScriptLinter {

    private final ScriptAnalysis analysis;

    private final Map<Module,LintSource> sources = new LinkedHashMap<>();

    public ScriptLinter(Path projectDir) {
        this(projectDir, null);
    }

    /**
     * @param projectDir
     * @param runtimeClasses the classes of the runtime without {@code lib/}
     *     (lint does not compile {@code lib/}), which decide whether a
     *     qualified name is a class, as in the runtime; a qualified name that
     *     {@code lib/} may declare is an opaque class
     */
    public ScriptLinter(Path projectDir, ClassResolver runtimeClasses) {
        this.analysis = new ScriptAnalysis(Stdlib.standard(), new FileSourceLoader(), projectDir, LibIndex.of(projectDir), runtimeClasses, false);
    }

    public ScriptAnalysis analysis() {
        return analysis;
    }

    /**
     * Add a script, and the scripts that it includes.
     *
     * @param file
     */
    public void add(File file) {
        analysis.add(file.toPath());
    }

    /**
     * Analyze the scripts and collect the diagnostics of each one. The
     * analysis of a malformed script is not reported.
     */
    public void analyze() {
        analysis.analyze();
        for( var module : analysis.modules() ) {
            var diagnostics = module.isWellFormed() ? analysis.analysisDiagnostics(module) : List.<Diagnostic>of();
            sources.put(module, LintSource.of(new File(module.uri()).toURI(), module.source(), module.parse(), diagnostics));
        }
    }

    /**
     * The scripts with their errors and warnings, including the included
     * scripts.
     */
    public Collection<LintSource> sources() {
        return Collections.unmodifiableCollection(sources.values());
    }

    /**
     * The errors and warnings of a script, or null.
     *
     * @param uri
     */
    public LintSource source(URI uri) {
        var module = analysis.module(Path.of(uri));
        return module != null ? sources.get(module) : null;
    }

    /**
     * Format a script that was added and analyzed.
     *
     * @param uri
     * @param options
     */
    public Formatter.Result format(URI uri, FormattingOptions options) {
        var module = analysis.module(Path.of(uri));
        return Formatter.format(module.root(), analysis.resolution(module), options);
    }

    /** The paths of the scripts, for tests. */
    List<Path> paths() {
        return analysis.modules().stream().map(Module::path).toList();
    }
}
