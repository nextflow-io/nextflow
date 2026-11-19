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
package nextflow.lang.resolve;

import java.net.URI;
import java.nio.file.Path;

import nextflow.lang.ast.ScriptFile;
import nextflow.lang.parse.Lexer;
import nextflow.lang.parse.ParseResult;
import nextflow.lang.parse.Parser;
import nextflow.lang.parse.Tokens;
import nextflow.lang.source.SourceFile;

/**
 * A script of a program: its path, source, tokens and parse result.
 * Immutable, and compared by identity: the results of an analysis are
 * stored by the analysis, so the same module can be analyzed again.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class Module {

    private final Path path;
    private final SourceFile source;
    private final Tokens tokens;
    private final ParseResult<ScriptFile> parse;

    Module(Path path, SourceFile source, Tokens tokens, ParseResult<ScriptFile> parse) {
        this.path = path;
        this.source = source;
        this.tokens = tokens;
        this.parse = parse;
    }

    /**
     * Parse the text of a script. Safe to call from any thread.
     *
     * @param path the path of the script, which need not exist
     * @param text
     */
    public static Module parse(Path path, String text) {
        var normal = path.toAbsolutePath().normalize();
        var source = new SourceFile(normal.toString(), text);
        var tokens = Lexer.lex(source, true);
        return new Module(normal, source, tokens, Parser.parseScript(tokens));
    }

    /** The absolute, normalized path. */
    public Path path() {
        return path;
    }

    public URI uri() {
        return path.toUri();
    }

    public SourceFile source() {
        return source;
    }

    public Tokens tokens() {
        return tokens;
    }

    public ParseResult<ScriptFile> parse() {
        return parse;
    }

    public ScriptFile root() {
        return parse.root();
    }

    /**
     * True if the script has no syntax errors, so that it can be analyzed
     * (the errors of the checks made by the parser are allowed).
     */
    public boolean isWellFormed() {
        return parse.wellFormed();
    }

    @Override
    public String toString() {
        return path.toString();
    }
}
