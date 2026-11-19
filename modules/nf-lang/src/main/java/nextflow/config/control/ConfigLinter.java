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
package nextflow.config.control;

import java.io.File;
import java.net.URI;
import java.nio.file.Path;
import java.util.Collection;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.Map;

import nextflow.lang.analysis.ConfigAnalysis;
import nextflow.lang.format.Formatter;
import nextflow.lang.format.FormattingOptions;
import nextflow.lang.resolve.ConfigModule;
import nextflow.lang.resolve.FileSourceLoader;
import nextflow.lang.types.ClassResolver;
import nextflow.lang.types.Stdlib;
import nextflow.script.control.LintSource;

/**
 * Analyze config files for lint ({@link ConfigAnalysis}) and collect the
 * errors and warnings of each file ({@link LintSource}). Config files are
 * formatted with {@link Formatter}.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class ConfigLinter {

    private final ConfigAnalysis analysis;

    private final Map<ConfigModule,LintSource> sources = new LinkedHashMap<>();

    public ConfigLinter() {
        this(null);
    }

    /**
     * @param runtimeClasses the classes of the runtime, which decide whether
     *     a qualified name that is not in the JDK is a class, as in the runtime
     *     config compiler, or null if they are not known
     */
    public ConfigLinter(ClassResolver runtimeClasses) {
        this.analysis = new ConfigAnalysis(Stdlib.standard(), new FileSourceLoader(), runtimeClasses);
    }

    public ConfigAnalysis analysis() {
        return analysis;
    }

    /**
     * Add a config file.
     *
     * @param file
     */
    public void add(File file) {
        analysis.add(file.toPath());
    }

    /**
     * Analyze the config files and collect the diagnostics of each one.
     */
    public void analyze() {
        analysis.analyze();
        for( var config : analysis.configs() )
            sources.put(config, LintSource.of(new File(config.uri()).toURI(), config.source(), config.parse(), analysis.analysisDiagnostics(config)));
    }

    /**
     * The config files with their errors and warnings.
     */
    public Collection<LintSource> sources() {
        return Collections.unmodifiableCollection(sources.values());
    }

    /**
     * The errors and warnings of a config file, or null.
     *
     * @param uri
     */
    public LintSource source(URI uri) {
        var config = analysis.config(Path.of(uri));
        return config != null ? sources.get(config) : null;
    }

    /**
     * Format a config file that was added and analyzed.
     *
     * @param uri
     * @param options
     */
    public Formatter.Result format(URI uri, FormattingOptions options) {
        var config = analysis.config(Path.of(uri));
        return Formatter.format(config.root(), analysis.resolution(config), options);
    }
}
