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
import java.util.Collections;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.Map;

import groovy.lang.GroovyClassLoader;
import nextflow.lang.analysis.ScriptAnalysis;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.diag.Severity;
import nextflow.lang.resolve.FileSourceLoader;
import nextflow.lang.resolve.Module;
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

    private final Map<Module,SourceUnit> sources = new LinkedHashMap<>();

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
        var module = analysis.add(file.toPath());
        if( module != null )
            sources.putIfAbsent(module, result);
        return result;
    }

    @Override
    public SourceUnit parse(String name, String contents) {
        throw new UnsupportedOperationException();
    }

    @Override
    public void analyze() {
        // parse the included scripts into the Groovy AST, following the
        // includes resolved by the new analysis (an invalid include is a
        // diagnostic there, whereas ModuleResolver throws)
        var compiler = compiler();
        for( var module : analysis.modules() ) {
            if( sources.containsKey(module) )
                continue;
            var source = compiler.getSource(module.uri());
            if( source == null ) {
                source = compiler.createSourceUnit(new File(module.uri()));
                compiler.addSource(source);
                compiler.compile(source);
            }
            sources.put(module, source);
        }

        // resolve names in the Groovy AST, for the type checker and the
        // formatter, and drop the diagnostics
        var oldErrors = new HashSet<SourceUnit>();
        for( var source : compiler.getSources().values() ) {
            var errors = (LazyErrorCollector) source.getErrorCollector();
            var errorCount = errors.getErrorCount();
            var warningCount = errors.getWarningCount();
            new ResolveIncludeVisitor(source, projectDir, compiler).visit();
            new ScriptResolveVisitor(source, compiler.compilationUnit(), Types.DEFAULT_SCRIPT_IMPORTS, Collections.emptyList()).visit();
            if( errors.getErrorCount() > errorCount )
                oldErrors.add(source);
            errors.truncate(errorCount, warningCount);
        }

        // report the diagnostics of the new analysis
        analysis.analyze();
        for( var entry : sources.entrySet() ) {
            var module = entry.getKey();
            if( !module.isWellFormed() )
                continue;
            for( var d : analysis.analysisDiagnostics(module) )
                report(entry.getValue(), d);
        }

        // type checking -- included modules must be checked before the files
        // that include them. A module whose names the Groovy-based resolution
        // could not resolve (e.g. a lib/ class in a subdirectory, which the new
        // analysis finds) is not checked, since the type checker would report
        // errors on the unresolved names.
        for( var module : analysis.orderByDependencies(sources.keySet()) ) {
            var source = sources.get(module);
            if( source.getErrorCollector().hasErrors() || oldErrors.contains(source) )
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
