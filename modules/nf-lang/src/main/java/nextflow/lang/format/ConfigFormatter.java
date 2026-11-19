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

import java.util.List;
import java.util.Set;
import java.util.regex.Pattern;
import java.util.stream.Collectors;

import nextflow.lang.ast.ConfigFile;
import nextflow.lang.ast.ConfigStmt;
import nextflow.lang.ast.Name;
import nextflow.lang.parse.GroovyKeywords;
import nextflow.lang.resolve.Resolution;

/**
 * Format a config file.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
final class ConfigFormatter {

    private static final Pattern IDENTIFIER = Pattern.compile("[a-zA-Z_]+[a-zA-Z0-9_]*");

    private final ConfigFile file;

    private final FormattingOptions options;

    private final Printer fmt;

    private int currentAlignmentWidth = 0;

    ConfigFormatter(ConfigFile file, Resolution resolution, FormattingOptions options) {
        this.file = file;
        this.options = options;
        var comments = Comments.of(file.source(), false);
        var layout = new Layout(file.source(), file, comments);
        this.fmt = new Printer(options, layout, CommentAttacher.of(file, layout), resolution, true);
    }

    Printer printer() {
        return fmt;
    }

    void visit() {
        visitStatements(file.stmts());
        fmt.appendDanglingComments(file);
    }

    private void visitStatements(List<ConfigStmt> stmts) {
        for( var stmt : stmts ) {
            // TODO(java21): pattern switch
            if( stmt instanceof ConfigStmt.Plugins s )
                visitPlugins(s);
            else if( stmt instanceof ConfigStmt.Assign s )
                visitAssign(s);
            else if( stmt instanceof ConfigStmt.Scope s )
                visitBlock(s, null, s.name(), s.body());
            else if( stmt instanceof ConfigStmt.Selector s )
                visitBlock(s, s.kind().text(), s.pattern(), s.body());
            else if( stmt instanceof ConfigStmt.Include s )
                visitInclude(s);
        }
    }

    private void visitPlugins(ConfigStmt.Plugins node) {
        fmt.appendLeadingComments(node);
        fmt.appendIndent();
        fmt.append(node.name().text());
        fmt.append(" {");
        fmt.appendNewLine();

        fmt.incIndent();
        for( var plugin : node.body() ) {
            fmt.appendLeadingComments(plugin);
            fmt.visitDirective(plugin, plugin, plugin.span().start(), plugin.name().text(), plugin.args());
        }
        fmt.appendDanglingComments(node);
        fmt.decIndent();

        fmt.appendIndent();
        fmt.append('}');
        fmt.appendTrailingComment(node);
        fmt.appendNewLine();
    }

    private void visitAssign(ConfigStmt.Assign node) {
        fmt.appendLeadingComments(node);
        fmt.appendIndent();
        var name = name(node);
        fmt.append(name);
        if( currentAlignmentWidth > 0 ) {
            var padding = currentAlignmentWidth - name.length();
            fmt.append(" ".repeat(padding));
        }
        fmt.append(" = ");
        var sid = fmt.beginStatement(node.span().start());
        fmt.visit(node.value());
        fmt.endStatement(sid);
        fmt.appendTrailingComment(node);
        fmt.appendNewLine();
    }

    /**
     * The dotted name of a setting. A name that cannot be written as a bare
     * name is printed as written, i.e. quoted.
     */
    private String name(ConfigStmt.Assign node) {
        return node.path().stream()
            .map(name -> isBareName(name.text()) ? name.text() : fmt.layout.text(name.span()))
            .collect(Collectors.joining("."));
    }

    /**
     * Whether a name can be written without quotes: an identifier that is
     * not a keyword.
     */
    private static boolean isBareName(String text) {
        return IDENTIFIER.matcher(text).matches() && !KEYWORDS.contains(text) && !GroovyKeywords.contains(text);
    }

    private static final Set<String> KEYWORDS = Set.of(
        "as", "assert", "catch", "def", "else", "enum", "false", "if", "in", "instanceof",
        "new", "null", "return", "throw", "true", "try");

    private void visitBlock(ConfigStmt node, String kind, Name name, List<ConfigStmt> body) {
        fmt.appendLeadingComments(node);
        fmt.appendIndent();
        if( kind != null ) {
            fmt.append(kind);
            fmt.append(": ");
        }
        var text = name.text();
        if( isBareName(text) ) {
            fmt.append(text);
        }
        else if( fmt.layout.isQuoted(name.span()) && text.chars().noneMatch(c -> c == '\\' || c == '\'' || c == '\n') ) {
            fmt.append('\'');
            fmt.append(text);
            fmt.append('\'');
        }
        else {
            // e.g. a pattern with escapes
            fmt.append(fmt.layout.text(name.span()));
        }
        fmt.append(" {");
        fmt.appendNewLine();

        int caw = currentAlignmentWidth;
        if( options.harshilAlignment() ) {
            int maxWidth = 0;
            for( var stmt : body ) {
                if( stmt instanceof ConfigStmt.Assign s ) {
                    var width = name(s).length();
                    if( maxWidth < width )
                        maxWidth = width;
                }
            }
            currentAlignmentWidth = maxWidth;
        }

        fmt.incIndent();
        visitStatements(body);
        fmt.appendDanglingComments(node);
        fmt.decIndent();

        if( options.harshilAlignment() )
            currentAlignmentWidth = caw;

        fmt.appendIndent();
        fmt.append('}');
        fmt.appendTrailingComment(node);
        fmt.appendNewLine();
    }

    private void visitInclude(ConfigStmt.Include node) {
        fmt.appendLeadingComments(node);
        fmt.appendIndent();
        fmt.append("includeConfig ");
        fmt.visit(node.path());
        fmt.appendTrailingComment(node);
        fmt.appendNewLine();
    }

}
