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

import static org.assertj.core.api.Assertions.assertThat;

import java.net.URL;
import java.net.URLClassLoader;
import java.nio.charset.StandardCharsets;
import java.nio.file.FileSystems;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Collections;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;
import java.util.TreeMap;
import java.util.TreeSet;

import nextflow.script.types.Record;
import org.junit.jupiter.api.Test;

/**
 * Specifies that nf-lang does not depend on Groovy: its classes do not
 * reference Groovy, and the type model of every declaration and lint
 * (analysis and formatting) give the same results in a class loader
 * without Groovy.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class GroovyFreeTest {

    /**
     * Class references in bytecode use slashes, so string constants such as
     * {@code "groovy.lang.GString"} do not match.
     */
    static final List<String> FORBIDDEN = List.of(
        "groovy/",
        "org/codehaus/groovy/"
    );

    @Test
    void classesDoNotReferenceGroovy() throws Exception {
        var location = Path.of(Stdlib.class.getProtectionDomain().getCodeSource().getLocation().toURI());
        var checked = 0;
        // every class of nf-lang's main source set, in a directory or a jar
        try( var fs = Files.isDirectory(location) ? null : FileSystems.newFileSystem(location);
             var files = Files.walk(fs != null ? fs.getPath("/") : location) ) {
            for( var file : files.filter(f -> f.toString().endsWith(".class")).toList() ) {
                var bytes = new String(Files.readAllBytes(file), StandardCharsets.ISO_8859_1);
                for( var name : FORBIDDEN )
                    assertThat(bytes.contains(name)).as(file + " references " + name).isFalse();
                checked++;
            }
        }
        assertThat(checked).isGreaterThan(300);
    }

    @Test
    void modelIsBuiltWithoutGroovy() throws Exception {
        var expected = new TreeMap<String,String>();
        for( var c : StdlibSnapshotTest.declarations() )
            expected.put(c.getName(), Probe.describe(Stdlib.standard(), c));

        // a fresh class loader for each declaration, since the JVM caches failed lookups
        var location = Record.class.getProtectionDomain().getCodeSource().getLocation();
        var actual = new TreeMap<String,String>();
        var groovy = new TreeSet<String>();
        for( var name : expected.keySet() ) {
            try( var loader = new NoGroovyClassLoader(location) ) {
                var stdlib = loader.loadClass(Stdlib.class.getName()).getMethod("standard").invoke(null);
                var describe = loader.loadClass(Probe.class.getName()).getMethod("describe", Object.class, Class.class);
                String result;
                try {
                    result = (String) describe.invoke(null, stdlib, loader.loadClass(name));
                }
                catch( java.lang.reflect.InvocationTargetException e ) {
                    if( !(e.getCause() instanceof NoClassDefFoundError) )
                        throw e;
                    result = null;
                }
                if( !loader.requested.isEmpty() )
                    groovy.add(name);
                else
                    actual.put(name, result);
            }
        }

        assertThat(groovy).isEmpty();
        assertThat(actual).isEqualTo(expected);
        assertThat(actual).containsKeys("nextflow.script.types.shim.List", "nextflow.script.types.Value", "nextflow.script.dsl.ProcessDsl");
    }

    @Test
    void lintRunsWithoutGroovy() throws Exception {
        var script = """
            include { HELLO } from './hello.nf'

            workflow {
                HELLO(channel.of(1, 2, 3)).view { v -> v * 2 }
                println(undefined)
            }
            """;
        var module = """
            process HELLO {
                input:
                val x

                output:
                val y

                script:
                y = x as nextflow.util.Duration
                "echo ${x}"
            }
            """;
        var config = """
            process.cpus = 2
            params.x = foo
            """;
        var expected = Probe.lint(script, module, config);
        assertThat(expected).contains("`undefined` is not defined", "`foo` is not defined", "process HELLO {");

        var location = Record.class.getProtectionDomain().getCodeSource().getLocation();
        try( var loader = new NoGroovyClassLoader(location) ) {
            var lint = loader.loadClass(Probe.class.getName()).getMethod("lint", String.class, String.class, String.class);
            assertThat(lint.invoke(null, script, module, config)).isEqualTo(expected);
            assertThat(loader.requested).isEmpty();
        }
    }

    /**
     * Loads the classes of nf-lang (but not Groovy) on top of the JDK, and
     * records the Groovy classes that are requested.
     */
    static class NoGroovyClassLoader extends URLClassLoader {

        final Set<String> requested = Collections.synchronizedSet(new LinkedHashSet<>());

        NoGroovyClassLoader(URL location) throws Exception {
            // nf-lang, the probe, and the other dependencies of nf-lang
            super(new URL[] { location, Probe.location(), locationOf(org.slf4j.Logger.class), locationOf(org.pf4j.ExtensionPoint.class) }, ClassLoader.getPlatformClassLoader());
        }

        static URL locationOf(Class<?> c) {
            return c.getProtectionDomain().getCodeSource().getLocation();
        }

        @Override
        protected Class<?> loadClass(String name, boolean resolve) throws ClassNotFoundException {
            if( name.startsWith("groovy.") || name.startsWith("org.codehaus.groovy.") ) {
                requested.add(name);
                throw new ClassNotFoundException(name);
            }
            return super.loadClass(name, resolve);
        }
    }
}
