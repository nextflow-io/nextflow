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
package nextflow.lang.types;

/**
 * Finds the Java classes that a script names, other than the standard types
 * and the types declared in scripts.
 *
 * <p>The default ({@link #JDK}) finds only JDK classes, so that the analysis
 * does not depend on Groovy or the pipeline's {@code lib/} directory; other
 * names have the unknown type. The runtime can supply a resolver backed by its
 * class loader to resolve every class, including Groovy and {@code lib/}
 * classes.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
@FunctionalInterface
public interface ClassResolver {

    /**
     * The class with the given binary name (e.g. {@code java.util.Map$Entry}),
     * or null if there is none. Must not initialize the class.
     *
     * @param name
     */
    Class<?> resolve(String name);

    /**
     * The class with the given qualified name, or null if there is none. A
     * nested class can be named with dots ({@code java.util.Map.Entry}).
     *
     * @param name
     */
    default Class<?> resolveQualified(String name) {
        var c = resolve(name);
        int dot = name.lastIndexOf('.');
        while( c == null && dot > 0 ) {
            name = name.substring(0, dot) + '$' + name.substring(dot + 1);
            c = resolve(name);
            dot = name.lastIndexOf('.', dot - 1);
        }
        return c;
    }

    /** A resolver that finds no class. */
    ClassResolver NONE = name -> null;

    /** A resolver for the classes of the JDK (platform class loader). */
    ClassResolver JDK = of(ClassLoader.getPlatformClassLoader());

    /**
     * A resolver for the classes visible to a class loader.
     *
     * @param loader
     */
    static ClassResolver of(ClassLoader loader) {
        return name -> {
            try {
                return Class.forName(name, false, loader);
            }
            catch( ClassNotFoundException | LinkageError e ) {
                return null;
            }
        };
    }
}
