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

import groovy.lang.GroovyClassLoader;
import nextflow.lang.analysis.ConfigAnalysis;
import nextflow.lang.resolve.ConfigModule;
import nextflow.lang.resolve.FileSourceLoader;
import nextflow.lang.types.Stdlib;
import nextflow.script.control.LazyErrorCollector;
import nextflow.script.control.ScriptLinter;
import org.codehaus.groovy.control.CompilerConfiguration;
import org.codehaus.groovy.control.SourceUnit;
import org.codehaus.groovy.control.messages.WarningMessage;

/**
 * Analyze config files for lint with the Groovy-free analysis
 * ({@link ConfigAnalysis}), and report the diagnostics of each file as the
 * errors and warnings of a Groovy source unit, which lint prints.
 *
 * <p>The Groovy AST of a config file is built only to format it, since the
 * formatter has not moved to the new AST yet. Temporary, until lint reports
 * diagnostics directly and the formatter moves to the new AST.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class ConfigLinter {

    private static final CompilerConfiguration CONFIG = new CompilerConfiguration();

    static {
        CONFIG.setWarningLevel(WarningMessage.POSSIBLE_ERRORS);
    }

    private final ConfigAnalysis analysis = new ConfigAnalysis(Stdlib.standard(), new FileSourceLoader());

    private final GroovyClassLoader classLoader = new GroovyClassLoader();

    private final Map<ConfigModule,SourceUnit> sources = new LinkedHashMap<>();

    private ConfigParser formattingParser;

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
     * Analyze the config files and report the diagnostics of each one.
     */
    public void analyze() {
        analysis.analyze();
        for( var config : analysis.configs() ) {
            var source = new SourceUnit(new File(config.uri()), CONFIG, classLoader, new LazyErrorCollector(CONFIG));
            sources.put(config, source);
            ScriptLinter.reportParse(source, config.parse(), config.source());
            for( var d : analysis.analysisDiagnostics(config) )
                ScriptLinter.report(source, d);
        }
    }

    /**
     * The source units of the config files, with their errors and warnings.
     */
    public Collection<SourceUnit> sources() {
        return Collections.unmodifiableCollection(sources.values());
    }

    /**
     * The source unit of a config file, or null.
     *
     * @param uri
     */
    public SourceUnit source(URI uri) {
        var config = analysis.config(Path.of(uri));
        return config != null ? sources.get(config) : null;
    }

    /**
     * The analyzed Groovy AST of a config file, for the formatter. The
     * Groovy AST of every config file is built and resolved on first use.
     *
     * @param uri
     */
    public SourceUnit formattingSource(URI uri) {
        if( formattingParser == null ) {
            formattingParser = new ConfigParser();
            for( var config : analysis.configs() )
                formattingParser.parse(new File(config.uri()));
            // the formatter reads the names resolved in the Groovy AST
            formattingParser.analyze();
        }
        return formattingParser.compiler().getSource(uri);
    }
}
