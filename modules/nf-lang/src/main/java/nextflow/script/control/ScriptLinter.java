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

import groovy.lang.GroovyClassLoader;
import nextflow.lang.analysis.ScriptAnalysis;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.diag.Severity;
import nextflow.lang.format.Formatter;
import nextflow.lang.format.FormattingOptions;
import nextflow.lang.parse.ParseResult;
import nextflow.lang.resolve.FileSourceLoader;
import nextflow.lang.resolve.LibIndex;
import nextflow.lang.resolve.Module;
import nextflow.lang.source.SourceFile;
import nextflow.lang.types.ClassResolver;
import nextflow.lang.types.Stdlib;
import org.codehaus.groovy.control.CompilerConfiguration;
import org.codehaus.groovy.control.SourceUnit;
import org.codehaus.groovy.control.messages.SyntaxErrorMessage;
import org.codehaus.groovy.control.messages.WarningMessage;
import org.codehaus.groovy.syntax.SyntaxException;
import org.codehaus.groovy.syntax.Token;

/**
 * Analyze scripts for lint with the Groovy-free analysis
 * ({@link ScriptAnalysis}), and report the diagnostics of each script as the
 * errors and warnings of a Groovy source unit, which lint prints.
 *
 * <p>Scripts are formatted with {@link Formatter} on the new AST. The
 * source units are temporary, until lint reports diagnostics directly.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class ScriptLinter {

    private static final CompilerConfiguration CONFIG = new CompilerConfiguration();

    static {
        CONFIG.setWarningLevel(WarningMessage.POSSIBLE_ERRORS);
    }

    private final GroovyClassLoader classLoader = new GroovyClassLoader();

    private final ScriptAnalysis analysis;

    private final Map<Module,SourceUnit> sources = new LinkedHashMap<>();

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
     * Analyze the scripts and report the diagnostics of each one.
     */
    public void analyze() {
        analysis.analyze();
        for( var module : analysis.modules() ) {
            var source = new SourceUnit(new File(module.uri()), CONFIG, classLoader, new LazyErrorCollector(CONFIG));
            sources.put(module, source);
            reportParse(source, module.parse(), module.source());
            if( module.isWellFormed() ) {
                for( var d : analysis.analysisDiagnostics(module) )
                    report(source, d);
            }
        }
    }

    /**
     * The source units of the scripts, including the included scripts, with
     * their errors and warnings.
     */
    public Collection<SourceUnit> sources() {
        return Collections.unmodifiableCollection(sources.values());
    }

    /**
     * The source unit of a script, or null.
     *
     * @param uri
     */
    public SourceUnit source(URI uri) {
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

    /**
     * Report the diagnostics of the parser: only the syntax errors if the
     * file is not well-formed, as the Groovy AST builder did.
     *
     * @param source
     * @param parse
     * @param file
     */
    public static void reportParse(SourceUnit source, ParseResult<?> parse, SourceFile file) {
        var errors = source.getErrorCollector();
        for( var d : parse.diagnostics() ) {
            if( !parse.wellFormed() && !parse.isSyntaxError(d) )
                continue;
            var span = d.span();
            if( !d.isError() ) {
                var token = new Token(0, file.text(span), file.line(span.start()), file.column(span.start()));
                errors.addWarning(WarningMessage.POSSIBLE_ERRORS, d.message(), token, source);
                continue;
            }
            var se = new SyntaxException(message(d), file.line(span.start()), file.column(span.start()), file.line(span.end()), file.column(span.end()));
            errors.addErrorAndContinue(new SyntaxErrorMessage(se, source));
        }
    }

    /**
     * Report a diagnostic of the analysis: an error, a warning, or a hint,
     * which lint drops (a paranoid warning).
     *
     * @param source
     * @param d
     */
    public static void report(SourceUnit source, Diagnostic d) {
        var file = d.source();
        var span = d.span();
        var startLine = file.line(span.start());
        var startColumn = file.column(span.start());
        var errors = source.getErrorCollector();
        if( d.severity() == Severity.ERROR ) {
            var cause = new SyntaxException(message(d), startLine, startColumn, file.line(span.end()), file.column(span.end()));
            errors.addErrorAndContinue(new SyntaxErrorMessage(cause, source));
            return;
        }
        // a soft type error is shown with a width of at least 1, and of 1 if
        // it spans several lines, as before
        var text = file.text(span);
        String tokenText;
        if( text.indexOf('\n') < 0 )
            tokenText = isTypeWarning(d.code()) && text.isEmpty() ? " " : text;
        else
            tokenText = isTypeWarning(d.code()) ? " " : " ".repeat(span.length());
        var token = new Token(0, tokenText, startLine, startColumn);
        if( d.severity() == Severity.WARNING )
            errors.addWarning(new WarningMessage(WarningMessage.POSSIBLE_ERRORS, message(d), token, source));
        else
            errors.addWarning(new ParanoidWarning(WarningMessage.POSSIBLE_ERRORS, message(d), token, source));
    }

    private static boolean isTypeWarning(ErrorCode code) {
        return code == ErrorCode.W0301 || code == ErrorCode.W0302;
    }

    private static String message(Diagnostic d) {
        return d.hint() != null ? d.message() + " -- " + d.hint() : d.message();
    }

    /** The paths of the scripts, for tests. */
    List<Path> paths() {
        return analysis.modules().stream().map(Module::path).toList();
    }
}
