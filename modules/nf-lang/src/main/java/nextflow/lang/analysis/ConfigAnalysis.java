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

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;

import nextflow.lang.diag.Diagnostic;
import nextflow.lang.parse.Lexer;
import nextflow.lang.parse.Parser;
import nextflow.lang.resolve.ConfigModule;
import nextflow.lang.resolve.ConfigResolver;
import nextflow.lang.resolve.Resolution;
import nextflow.lang.resolve.SourceLoader;
import nextflow.lang.source.SourceFile;
import nextflow.lang.types.ClassResolver;
import nextflow.lang.types.Stdlib;

/**
 * The analysis of config files, for lint, the runtime and the language
 * server.
 *
 * <pre>
 * var analysis = new ConfigAnalysis(Stdlib.standard(), new FileSourceLoader());
 * var config = analysis.add(path);
 * analysis.analyze();
 * analysis.diagnostics(config);
 * </pre>
 *
 * <p>Each config file is analyzed on its own: the files that it includes are
 * not loaded, only checked to exist.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class ConfigAnalysis {

    private final Stdlib stdlib;

    private final SourceLoader loader;

    private final ClassResolver runtimeClasses;

    private final List<ConfigModule> configs = new ArrayList<>();

    private final Map<Path,ConfigModule> configsByPath = new HashMap<>();

    private final Map<ConfigModule,Resolution> resolutions = new IdentityHashMap<>();

    private boolean analyzed;

    public ConfigAnalysis(Stdlib stdlib, SourceLoader loader) {
        this(stdlib, loader, null);
    }

    /**
     * @param stdlib
     * @param loader
     * @param runtimeClasses the classes of the runtime (e.g. its class loader),
     *     so that a qualified name that is not a JDK class and that the runtime
     *     does not have is not a class (e.g. a misspelled
     *     {@code nextflow.util.Duration}), or null if they are not known
     */
    public ConfigAnalysis(Stdlib stdlib, SourceLoader loader, ClassResolver runtimeClasses) {
        this.stdlib = stdlib;
        this.loader = loader;
        this.runtimeClasses = runtimeClasses;
    }

    /**
     * Parse a config file.
     *
     * @param path
     * @return the config file, or null if it does not exist
     */
    public ConfigModule add(Path path) {
        if( analyzed )
            throw new IllegalStateException("Config files cannot be added after the analysis");
        var key = path.toAbsolutePath().normalize();
        var existing = configsByPath.get(key);
        if( existing != null )
            return existing;
        String text;
        try {
            text = loader.read(key);
        }
        catch( IOException e ) {
            throw new UncheckedIOException(e);
        }
        if( text == null )
            return null;
        return add(key, text);
    }

    /**
     * Parse a config file from its text, e.g. a file that the runtime has
     * already read, which may not be on the default file system.
     *
     * <p>The path is used to check the files that are included. It may be
     * null for a config text without a file, whose includes are not checked.
     *
     * @param path
     * @param text
     */
    public ConfigModule add(Path path, String text) {
        if( analyzed )
            throw new IllegalStateException("Config files cannot be added after the analysis");
        var key = path != null ? path.toAbsolutePath().normalize() : null;
        var existing = key != null ? configsByPath.get(key) : null;
        if( existing != null )
            return existing;
        var source = new SourceFile(String.valueOf(key), text);
        var tokens = Lexer.lex(source, false);
        var config = new ConfigModule(key, source, tokens, Parser.parseConfig(tokens));
        configs.add(config);
        if( key != null )
            configsByPath.put(key, config);
        return config;
    }

    /** The config files, in the order in which they were added. */
    public Collection<ConfigModule> configs() {
        return Collections.unmodifiableList(configs);
    }

    public ConfigModule config(Path path) {
        return configsByPath.get(path.toAbsolutePath().normalize());
    }

    /**
     * Resolve the names of every well-formed config file.
     */
    public void analyze() {
        if( analyzed )
            return;
        analyzed = true;
        for( var config : configs ) {
            if( config.isWellFormed() )
                resolutions.put(config, new ConfigResolver(stdlib, loader, config, runtimeClasses).resolve());
        }
    }

    /**
     * The resolved names of a well-formed config file, or null.
     *
     * @param config
     */
    public Resolution resolution(ConfigModule config) {
        requireAnalyzed();
        return resolutions.get(config);
    }

    /**
     * The diagnostics of the analysis of a config file (not of the parser),
     * in the order of the checks.
     *
     * @param config
     */
    public List<Diagnostic> analysisDiagnostics(ConfigModule config) {
        requireAnalyzed();
        var resolution = resolutions.get(config);
        return resolution != null ? resolution.diagnostics() : List.of();
    }

    /**
     * All diagnostics of a config file, sorted by position: those of the
     * parser and those of the analysis.
     *
     * @param config
     */
    public List<Diagnostic> diagnostics(ConfigModule config) {
        requireAnalyzed();
        var result = new ArrayList<>(config.parse().diagnostics());
        result.addAll(analysisDiagnostics(config));
        result.sort(Comparator.comparingInt(d -> d.span().start()));
        return result;
    }

    private void requireAnalyzed() {
        if( !analyzed )
            throw new IllegalStateException("The config files are not analyzed yet");
    }
}
