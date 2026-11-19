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

import nextflow.lang.ast.ConfigFile;
import nextflow.lang.parse.Lexer;
import nextflow.lang.parse.ParseResult;
import nextflow.lang.parse.Parser;
import nextflow.lang.parse.Tokens;
import nextflow.lang.source.SourceFile;

/**
 * A config file: its path, source, tokens and parse result. Compared by
 * identity.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class ConfigModule {

    private final Path path;
    private final SourceFile source;
    private final Tokens tokens;
    private final ParseResult<ConfigFile> parse;

    public ConfigModule(Path path, SourceFile source, Tokens tokens, ParseResult<ConfigFile> parse) {
        this.path = path;
        this.source = source;
        this.tokens = tokens;
        this.parse = parse;
    }

    /**
     * Parse the text of a config file. Safe to call from any thread.
     *
     * @param path the path of the file, which need not exist, or null for
     *     a config text without a file
     * @param text
     */
    public static ConfigModule parse(Path path, String text) {
        var normal = path != null ? path.toAbsolutePath().normalize() : null;
        var source = new SourceFile(String.valueOf(normal), text);
        var tokens = Lexer.lex(source, false);
        return new ConfigModule(normal, source, tokens, Parser.parseConfig(tokens));
    }

    /** The absolute, normalized path, or null for a config text without a file. */
    public Path path() {
        return path;
    }

    /** The URI of the file, or null for a config text without a file. */
    public URI uri() {
        return path != null ? path.toUri() : null;
    }

    public SourceFile source() {
        return source;
    }

    public Tokens tokens() {
        return tokens;
    }

    public ParseResult<ConfigFile> parse() {
        return parse;
    }

    public ConfigFile root() {
        return parse.root();
    }

    /** True if the file has no syntax errors, so that it can be analyzed. */
    public boolean isWellFormed() {
        return parse.wellFormed();
    }

    @Override
    public String toString() {
        return String.valueOf(path);
    }
}
