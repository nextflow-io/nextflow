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
package nextflow.test;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Comparator;
import java.util.List;

import nextflow.script.control.LintMessage;
import nextflow.script.control.LintSource;
import nextflow.script.control.ScriptLinter;
import org.assertj.core.groups.Tuple;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * Helpers to parse and analyze sources and collect their diagnostics.
 */
public final class TestUtils {

    private TestUtils() {}

    /**
     * Parse and analyze a script as lint does, and return its errors.
     */
    public static List<LintMessage> check(String contents) {
        var linter = new ScriptLinter(null);
        var path = Path.of("main.nf").toAbsolutePath();
        linter.analysis().add(path, contents);
        linter.analyze();
        return getErrors(linter.source(path.toUri()));
    }

    /**
     * Parse and analyze the given scripts as lint does, and return their
     * errors, in the order of the files.
     */
    public static List<LintMessage> check(List<Path> files) {
        var linter = new ScriptLinter(null);
        for( var path : files )
            linter.add(path.toFile());
        linter.analyze();
        return files.stream()
            .flatMap(file -> getErrors(linter.source(file.toUri())).stream())
            .toList();
    }

    public static final Comparator<LintMessage> ERROR_COMPARATOR = Comparator
        .comparingInt(LintMessage::startLine)
        .thenComparingInt(LintMessage::startColumn);

    /**
     * Get the errors of a source file, sorted by position.
     */
    public static List<LintMessage> getErrors(LintSource source) {
        return source.errors().stream()
            .sorted(ERROR_COMPARATOR)
            .toList();
    }

    public static List<String> getWarnings(LintSource source) {
        return source.warnings().stream()
            .map(LintMessage::message)
            .toList();
    }

    /**
     * Assert the errors by line, column and message, in order.
     */
    public static void assertErrors(List<LintMessage> errors, Tuple... expected) {
        assertThat(errors)
            .extracting(LintMessage::startLine, LintMessage::startColumn, LintMessage::message)
            .containsExactly(expected);
    }

    /**
     * Create a file (and its parent directories) under {@code parent}.
     */
    public static Path tempFile(Path parent, String name, String contents) {
        try {
            var result = parent.resolve(name);
            Files.createDirectories(result.getParent());
            Files.createFile(result);
            if( contents != null )
                Files.writeString(result, contents);
            return result;
        }
        catch( IOException e ) {
            throw new UncheckedIOException(e);
        }
    }

    public static Path tempFile(Path parent, String name) {
        return tempFile(parent, name, null);
    }

}
