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
import nextflow.lang.ast.ScriptFile;
import nextflow.lang.format.Comments.Comment;
import nextflow.lang.resolve.Resolution;
import nextflow.lang.source.SourceFile;

/**
 * Format scripts and config files.
 *
 * The formatter reads the name resolution of a file: a method chain on a
 * namespace (e.g. {@code channel.of(...)}) is not broken after the
 * namespace, and a class is shown by its canonical name. Lint formats only
 * files without errors; a file with analysis errors can be formatted, but
 * not a file with syntax errors.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class Formatter {

    private Formatter() {}

    /**
     * The formatted text of a file, and the comments that the formatter
     * failed to print unchanged. The comments should always be empty;
     * otherwise the text must not replace the source, since it would lose
     * or alter comments.
     */
    public record Result(String text, List<Comment> missingComments) {}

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
     * The result of formatting, verified by lexing the output: a comment is
     * missing if it was not printed, or if the output does not have the same
     * comments as the source, i.e. a comment was altered or duplicated.
     */
    private static Result result(Printer printer, boolean script) {
        var text = printer.toString();
        var missing = new ArrayList<>(printer.comments.missingComments());
        var source = printer.layout.comments;
        var output = Comments.of(new SourceFile("", text), script);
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
            if( missing.isEmpty() )
                missing.addAll(source.comments());
        }
        return new Result(text, missing);
    }

}
