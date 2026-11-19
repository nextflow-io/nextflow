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
package nextflow.lang.format;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;

import nextflow.lang.ast.ConfigFile;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.ScriptFile;
import nextflow.lang.ast.TypeRef;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.format.Comments.Comment;
import nextflow.lang.parse.Lexer;
import nextflow.lang.parse.Parser;
import nextflow.lang.resolve.Resolution;
import nextflow.lang.source.SourceFile;

/**
 * Format scripts and config files.
 *
 * The formatter reads the name resolution of a file: a method chain on a
 * namespace (e.g. {@code channel.of(...)}) is not broken after the
 * namespace, and an {@code Object} type annotation is dropped. Lint
 * formats only files without errors; a file with analysis errors can be
 * formatted, but not a file with syntax errors.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class Formatter {

    private Formatter() {}

    /**
     * The formatted text of a file, the comments that the formatter failed
     * to print unchanged, and the syntax errors of the text. Both lists
     * should always be empty; otherwise the text must not replace the
     * source, since it would lose or alter comments, or break the code.
     */
    public record Result(String text, List<Comment> missingComments, List<Diagnostic> syntaxErrors) {

        /**
         * Whether the text can safely replace the source.
         */
        public boolean isValid() {
            return missingComments.isEmpty() && syntaxErrors.isEmpty();
        }
    }

    public static Result format(ScriptFile file, Resolution resolution, FormattingOptions options) {
        var formatter = new ScriptFormatter(file, resolution, options);
        formatter.visit();
        return result(formatter.printer(), true);
    }

    public static Result format(ConfigFile file, Resolution resolution, FormattingOptions options) {
        var formatter = new ConfigFormatter(file, resolution, options);
        formatter.visit();
        return result(formatter.printer(), false);
    }

    /**
     * Format an expression of a script or config file, without its comments,
     * e.g. for a label, as the value of an expression statement (a method
     * chain is wrapped as in the file). A multi-line expression is indented
     * from column 0. A call is printed with parentheses, also a DSL statement
     * that the file formatter prints without them (e.g. {@code path 'x'} in
     * an output block).
     *
     * @param expr
     * @param source the file of the expression
     * @param resolution the resolution of the file, or null (then a
     *     namespace such as {@code channel} is not told apart from a value,
     *     e.g. to wrap a method chain)
     * @param options
     */
    public static String format(Expr expr, SourceFile source, Resolution resolution, FormattingOptions options) {
        var comments = Comments.of(source, true).withoutComments();
        var layout = new Layout(source, expr, comments);
        var printer = new Printer(options, layout, CommentAttacher.none(layout), resolution, false);
        printer.visitRootExpression(expr);
        return printer.toString();
    }

    /**
     * Format a type annotation as written, e.g. {@code List<String>?}.
     *
     * @param type
     */
    public static String format(TypeRef type) {
        var printer = new Printer(new FormattingOptions(4, true), null, null, null, false);
        printer.visitType(type);
        return printer.toString();
    }

    /**
     * The result of formatting, verified by parsing the output: a comment is
     * missing if it was not printed, or if the output does not have the same
     * comments as the source, i.e. a comment was altered or duplicated.
     */
    private static Result result(Printer printer, boolean script) {
        var text = printer.toString();
        var missing = new ArrayList<>(printer.comments.missingComments());
        var source = printer.layout.comments;
        var tokens = Lexer.lex(new SourceFile("", text), script);
        var parse = script ? Parser.parseScript(tokens) : Parser.parseConfig(tokens);
        var syntaxErrors = parse.diagnostics().stream().filter(parse::isSyntaxError).toList();
        var output = Comments.collect(tokens);
        var counts = new HashMap<String,Integer>();
        if( output.shebang() != null )
            counts.merge(Comments.normalize(output.shebang()), 1, Integer::sum);
        for( var comment : output.comments() )
            counts.merge(Comments.normalize(comment.text()), 1, Integer::sum);
        if( source.shebang() != null )
            counts.merge(Comments.normalize(source.shebang()), -1, Integer::sum);
        for( var comment : source.comments() )
            counts.merge(Comments.normalize(comment.text()), -1, Integer::sum);
        if( counts.values().stream().anyMatch(n -> n != 0) ) {
            for( var comment : source.comments() ) {
                var n = counts.get(Comments.normalize(comment.text()));
                if( n != 0 && !missing.contains(comment) )
                    missing.add(comment);
            }
            // a comment that is not in the source at all
            for( var comment : output.comments() ) {
                var n = counts.get(Comments.normalize(comment.text()));
                if( n > 0 && missing.stream().noneMatch(c -> c.text().equals(comment.text())) )
                    missing.add(comment);
            }
        }
        return new Result(text, missing, syntaxErrors);
    }

}
