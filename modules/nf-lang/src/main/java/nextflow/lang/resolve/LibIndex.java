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
 * {@code .java} files. Nested classes are indexed too, which can only hide
 * an error. It uses the declared names, not the file names. Classes in a
 * package can only be named by their qualified name: they are indexed by
 * qualified name, so that lint, which checks qualified names against the
 * runtime classes but not against {@code lib/}, treats them as opaque
 * instead of not defined (see {@link #mayDeclare}). Jar files are not
 * indexed: if {@code lib/} has one, any class name may be one of its
 * classes.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class LibIndex {

    public static final LibIndex EMPTY = new LibIndex(Set.of(), Set.of(), false);

    private static final Pattern PACKAGE = Pattern.compile("^\\s*package\\s+([\\w.]+)", Pattern.MULTILINE);

    private static final Pattern DECLARATION = Pattern.compile(
        "^\\s*(?:(?:public|protected|private|abstract|final|static|sealed|non-sealed|strictfp)\\s+)*"
        + "(?:@interface|class|interface|enum|trait|record)\\s+([A-Za-z_$][\\w$]*)",
        Pattern.MULTILINE);

    private final Set<String> names;

    private final Set<String> qualifiedNames;

    private final boolean hasJars;

    private LibIndex(Set<String> names, Set<String> qualifiedNames, boolean hasJars) {
        this.names = names;
        this.qualifiedNames = qualifiedNames;
        this.hasJars = hasJars;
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
        var qualified = new HashSet<String>();
        var hasJars = false;
        try( Stream<Path> files = Files.walk(libDir) ) {
            for( var file : (Iterable<Path>) files::iterator ) {
                if( isSource(file) )
                    scan(file, result, qualified);
                else if( file.getFileName().toString().endsWith(".jar") )
                    hasJars = true;
            }
        }
        catch( IOException e ) {
            throw new UncheckedIOException(e);
        }
        return new LibIndex(Collections.unmodifiableSet(result), Collections.unmodifiableSet(qualified), hasJars);
    }

    /**
     * Index the given source texts, for tests.
     *
     * @param texts
     */
    public static LibIndex ofSources(Iterable<String> texts) {
        var result = new HashSet<String>();
        var qualified = new HashSet<String>();
        for( var text : texts )
            scan(text, result, qualified);
        return new LibIndex(Collections.unmodifiableSet(result), Collections.unmodifiableSet(qualified), false);
    }

    private static boolean isSource(Path file) {
        var name = file.getFileName().toString();
        return Files.isRegularFile(file) && (name.endsWith(".groovy") || name.endsWith(".java"));
    }

    private static void scan(Path file, Set<String> result, Set<String> qualified) {
        try {
            scan(Files.readString(file), result, qualified);
        }
        catch( IOException e ) {
            // an unreadable file declares nothing
        }
    }

    /**
     * Index the classes declared in a source file: by simple name in the
     * default package, and by qualified name in any other package.
     */
    private static void scan(String text, Set<String> result, Set<String> qualified) {
        var pm = PACKAGE.matcher(text);
        var packageName = pm.find() ? pm.group(1) : null;
        var m = DECLARATION.matcher(text);
        while( m.find() ) {
            if( packageName == null )
                result.add(m.group(1));
            else
                qualified.add(packageName + "." + m.group(1));
        }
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

    /**
     * True if a simple name that is not otherwise defined may name a class
     * of {@code lib/}: a class declared in the default package of a source
     * file, or any class-like (not lowercase) name if {@code lib/} has jar
     * files, which are not indexed and may have classes in the default
     * package (as for qualified names, see {@link #mayDeclare}).
     *
     * @param name
     */
    public boolean mayDeclareSimple(String name) {
        return names.contains(name) || hasJars && !name.isEmpty() && !Character.isLowerCase(name.charAt(0));
    }

    /**
     * True if a class with the given qualified name may be declared in
     * {@code lib/}: a class of a source file in a package, or a class
     * nested in one, or any class if {@code lib/} has jar files (which
     * are not indexed).
     *
     * @param name
     */
    public boolean mayDeclare(String name) {
        if( hasJars || qualifiedNames.contains(name) )
            return true;
        for( var q : qualifiedNames ) {
            if( name.startsWith(q) && name.length() > q.length() && name.charAt(q.length()) == '.' )
                return true;
        }
        return false;
    }
}
