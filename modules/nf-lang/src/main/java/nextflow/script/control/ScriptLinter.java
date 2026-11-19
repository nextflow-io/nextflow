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
import java.util.ArrayList;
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
import nextflow.lang.parse.ParseResult;
import nextflow.lang.resolve.FileSourceLoader;
import nextflow.lang.resolve.Module;
import nextflow.lang.source.SourceFile;
import nextflow.lang.types.Stdlib;
import nextflow.script.dsl.Types;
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
 * <p>The Groovy AST of a script is built only to format it, since the
 * formatter has not moved to the new AST yet. Temporary, until lint reports
 * diagnostics directly and the formatter moves to the new AST.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class ScriptLinter {

    private static final CompilerConfiguration CONFIG = new CompilerConfiguration();

    static {
        CONFIG.setWarningLevel(WarningMessage.POSSIBLE_ERRORS);
    }

    private final Path projectDir;

    private final GroovyClassLoader classLoader;

    private final ScriptAnalysis analysis;

    private final Map<Module,SourceUnit> sources = new LinkedHashMap<>();

    private ScriptParser formattingParser;

    public ScriptLinter(Path projectDir, GroovyClassLoader classLoader) {
        this.projectDir = projectDir;
        this.classLoader = classLoader;
        this.analysis = new ScriptAnalysis(Stdlib.standard(), new FileSourceLoader(), projectDir);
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
     * The analyzed Groovy AST of a script, for the formatter. The Groovy AST
     * of every script is built and resolved on first use.
     *
     * @param uri
     */
    public SourceUnit formattingSource(URI uri) {
        if( formattingParser == null )
            formattingParser = parseForFormatting();
        return formattingParser.compiler().getSource(uri);
    }

    private ScriptParser parseForFormatting() {
        var parser = new ScriptParser(projectDir, classLoader);
        var compiler = parser.compiler();
        for( var module : analysis.modules() )
            parser.parse(new File(module.uri()));
        // the formatter reads the names resolved in the Groovy AST
        for( var source : new ArrayList<>(compiler.getSources().values()) ) {
            new ResolveIncludeVisitor(source, projectDir, compiler).visit();
            new ScriptResolveVisitor(source, compiler.compilationUnit(), Types.DEFAULT_SCRIPT_IMPORTS, Collections.emptyList()).visit();
        }
        return parser;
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
