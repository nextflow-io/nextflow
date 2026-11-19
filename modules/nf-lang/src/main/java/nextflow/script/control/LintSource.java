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

import java.io.BufferedReader;
import java.io.IOException;
import java.io.StringReader;
import java.io.UncheckedIOException;
import java.net.URI;
import java.util.ArrayList;
import java.util.List;

import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.Severity;
import nextflow.lang.parse.ParseResult;
import nextflow.lang.source.SourceFile;

/**
 * The errors and warnings that lint reports for a source file, in the order
 * of the checks (lint sorts them by position).
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public record LintSource(URI uri, SourceFile file, List<LintMessage> errors, List<LintMessage> warnings) {

    public LintSource {
        errors = List.copyOf(errors);
        warnings = List.copyOf(warnings);
    }

    /**
     * The diagnostics of the parser and of the analysis of a source file. Of
     * the parser, only the syntax errors if the file is not well-formed; of
     * the analysis, errors and warnings (hints are only for the language
     * server).
     *
     * @param uri
     * @param file
     * @param parse
     * @param analysis
     */
    public static LintSource of(URI uri, SourceFile file, ParseResult<?> parse, List<Diagnostic> analysis) {
        var errors = new ArrayList<LintMessage>();
        var warnings = new ArrayList<LintMessage>();
        for( var d : parse.diagnostics() ) {
            if( !parse.wellFormed() && !parse.isSyntaxError(d) )
                continue;
            if( d.isError() )
                errors.add(LintMessage.error(d));
            else
                warnings.add(LintMessage.warning(d));
        }
        for( var d : analysis ) {
            if( d.severity() == Severity.ERROR )
                errors.add(LintMessage.error(d));
            else if( d.severity() == Severity.WARNING )
                warnings.add(LintMessage.warning(d));
        }
        return new LintSource(uri, file, errors, warnings);
    }

    /**
     * The lines of the source text, split at any line terminator.
     */
    public List<String> lines() {
        try( var reader = new BufferedReader(new StringReader(file.text())) ) {
            return reader.lines().toList();
        }
        catch( IOException e ) {
            throw new UncheckedIOException(e);
        }
    }
}
