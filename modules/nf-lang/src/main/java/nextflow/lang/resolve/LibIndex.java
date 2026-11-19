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

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Collections;
import java.util.HashSet;
import java.util.Set;
import java.util.regex.Pattern;
import java.util.stream.Stream;

/**
 * The classes that a pipeline declares in the default package of its
 * {@code lib/} directory, by name. Scripts can name these classes without an
 * import, but their members are not known (they are opaque): nf-lang does not
 * compile {@code lib/}.
 *
 * <p>The index is a scan for declarations ({@code class}, {@code interface},
 * {@code enum}, {@code trait}, {@code record}) in the {@code .groovy} and
 * {@code .java} files without a {@code package} line. Nested classes are
 * indexed too, which can only hide an error.
 * It uses the declared names, not the file names. Classes in a package (or
 * in a jar) can only be named by their qualified name, which is opaque
 * anyway.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class LibIndex {

    public static final LibIndex EMPTY = new LibIndex(Set.of());

    private static final Pattern PACKAGE = Pattern.compile("^\\s*package\\s+[\\w.]+", Pattern.MULTILINE);

    private static final Pattern DECLARATION = Pattern.compile(
        "^\\s*(?:(?:public|protected|private|abstract|final|static|sealed|non-sealed|strictfp)\\s+)*"
        + "(?:@interface|class|interface|enum|trait|record)\\s+([A-Za-z_$][\\w$]*)",
        Pattern.MULTILINE);

    private final Set<String> names;

    private LibIndex(Set<String> names) {
        this.names = names;
    }

    /**
     * Index the {@code lib/} directory of a project.
     *
     * @param projectDir the project directory, or null
     */
    public static LibIndex of(Path projectDir) {
        if( projectDir == null )
            return EMPTY;
        var libDir = projectDir.resolve("lib");
        if( !Files.isDirectory(libDir) )
            return EMPTY;
        var result = new HashSet<String>();
        try( Stream<Path> files = Files.walk(libDir) ) {
            files.filter(LibIndex::isSource).forEach(file -> scan(file, result));
        }
        catch( IOException e ) {
            throw new UncheckedIOException(e);
        }
        return new LibIndex(Collections.unmodifiableSet(result));
    }

    /**
     * Index the given source texts, for tests.
     *
     * @param texts
     */
    public static LibIndex ofSources(Iterable<String> texts) {
        var result = new HashSet<String>();
        for( var text : texts )
            scan(text, result);
        return new LibIndex(Collections.unmodifiableSet(result));
    }

    private static boolean isSource(Path file) {
        var name = file.getFileName().toString();
        return Files.isRegularFile(file) && (name.endsWith(".groovy") || name.endsWith(".java"));
    }

    private static void scan(Path file, Set<String> result) {
        try {
            scan(Files.readString(file), result);
        }
        catch( IOException e ) {
            // an unreadable file declares nothing
        }
    }

    private static void scan(String text, Set<String> result) {
        if( PACKAGE.matcher(text).find() )
            return;
        var m = DECLARATION.matcher(text);
        while( m.find() )
            result.add(m.group(1));
    }

    /**
     * True if a class with the given simple name is declared.
     *
     * @param name
     */
    public boolean contains(String name) {
        return names.contains(name);
    }

    public Set<String> names() {
        return names;
    }
}
