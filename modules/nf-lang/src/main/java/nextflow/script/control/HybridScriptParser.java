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
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;

import groovy.lang.GroovyClassLoader;
import nextflow.lang.analysis.ScriptAnalysis;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.diag.Severity;
import nextflow.lang.resolve.FileSourceLoader;
import nextflow.lang.types.Stdlib;
import nextflow.script.ast.ScriptNode;
import nextflow.script.dsl.Types;
import org.codehaus.groovy.control.SourceUnit;
import org.codehaus.groovy.control.messages.SyntaxErrorMessage;
import org.codehaus.groovy.control.messages.WarningMessage;
import org.codehaus.groovy.syntax.SyntaxException;
import org.codehaus.groovy.syntax.Token;

/**
 * Parse and analyze scripts for lint, with the name resolution of the
 * Groovy-free analysis ({@link ScriptAnalysis}) and the type checking of
 * the Groovy-based analysis.
 *
 * <p>The Groovy-based name resolution still runs, since the type checker
 * and the formatter read its results from the Groovy AST, but its
 * diagnostics are replaced by those of the new analysis. Temporary, until
 * type checking moves to the new analysis.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class HybridScriptParser extends ScriptParser {

    private final Path projectDir;

    private final ScriptAnalysis analysis;

    public HybridScriptParser(Path projectDir, GroovyClassLoader classLoader) {
        super(projectDir, classLoader);
        this.projectDir = projectDir;
        this.analysis = new ScriptAnalysis(Stdlib.standard(), new FileSourceLoader(), projectDir);
    }

    public ScriptAnalysis analysis() {
        return analysis;
    }

    @Override
    public SourceUnit parse(File file) {
        var result = super.parse(file);
        analysis.add(file.toPath());
        return result;
    }

    @Override
    public SourceUnit parse(String name, String contents) {
        throw new UnsupportedOperationException();
    }

    @Override
    public void analyze() {
        var compiler = compiler();
        var moduleResolver = new ModuleResolver(projectDir, compiler);
        var sources = new ArrayList<>(compiler.getSources().values());
        for( var source : sources )
            moduleResolver.resolve(source, (uri) -> compiler.createSourceUnit(new File(uri)));

        // resolve names in the Groovy AST, for the type checker and the
        // formatter, and drop the diagnostics
        for( var source : compiler.getSources().values() ) {
            var errors = (LazyErrorCollector) source.getErrorCollector();
            var errorCount = errors.getErrorCount();
            var warningCount = errors.getWarningCount();
            new ResolveIncludeVisitor(source, projectDir, compiler).visit();
            new ScriptResolveVisitor(source, compiler.compilationUnit(), Types.DEFAULT_SCRIPT_IMPORTS, Collections.emptyList()).visit();
            errors.truncate(errorCount, warningCount);
        }

        // report the diagnostics of the new analysis
        analysis.analyze();
        for( var source : compiler.getSources().values() ) {
            var module = analysis.module(Path.of(source.getSource().getURI()));
            if( module == null || !module.isWellFormed() )
                continue;
            for( var d : analysis.analysisDiagnostics(module) )
                report(source, d);
        }

        // type checking -- included modules must be checked before the files
        // that include them
        for( var source : moduleResolver.orderByDependencies(compiler.getSources().values()) ) {
            if( source.getErrorCollector().hasErrors() )
                continue;
            if( source.getAST() instanceof ScriptNode sn && sn.isTypingEnabled() )
                new TypeCheckingVisitor(source).visit();
        }
    }

    private static void report(SourceUnit source, Diagnostic d) {
        var file = d.source();
        var span = d.span();
        var startLine = file.line(span.start());
        var startColumn = file.column(span.start());
        var message = d.hint() != null ? d.message() + " -- " + d.hint() : d.message();
        var errors = source.getErrorCollector();
        if( d.severity() == Severity.ERROR ) {
            var cause = new AnalysisError(message, startLine, startColumn, file.line(span.end()), file.column(span.end()), phase(d.code()));
            errors.addErrorAndContinue(new SyntaxErrorMessage(cause, source));
            return;
        }
        var text = file.text(span);
        var token = new Token(0, text.indexOf('\n') < 0 ? text : " ".repeat(span.length()), startLine, startColumn);
        if( d.severity() == Severity.WARNING )
            errors.addWarning(new WarningMessage(WarningMessage.POSSIBLE_ERRORS, message, token, source));
        else
            errors.addWarning(new ParanoidWarning(WarningMessage.POSSIBLE_ERRORS, message, token, source));
    }

    private static int phase(ErrorCode code) {
        if( code == ErrorCode.E0240 )
            return Phases.TYPE_CHECKING;
        if( code.compareTo(ErrorCode.E0210) < 0 )
            return Phases.INCLUDE_RESOLUTION;
        return Phases.NAME_RESOLUTION;
    }

    private static class AnalysisError extends SyntaxException implements PhaseAware {

        private final int phase;

        AnalysisError(String message, int startLine, int startColumn, int endLine, int endColumn, int phase) {
            super(message, startLine, startColumn, endLine, endColumn);
            this.phase = phase;
        }

        @Override
        public int getPhase() {
            return phase;
        }
    }
}
