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

import java.io.IOException;
import java.net.URL;
import java.net.URLClassLoader;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Collections;
import java.util.LinkedHashSet;
import java.util.Set;
import java.util.TreeMap;
import java.util.TreeSet;
import java.util.regex.Pattern;

import nextflow.script.types.Record;
import org.junit.jupiter.api.Test;

/**
 * Specifies that the type model does not depend on Groovy: its sources do not
 * import Groovy or the Groovy-based nf-lang classes, and it builds the same
 * model in a class loader without Groovy for every declaration that does not
 * itself reference Groovy.
 *
 * @author Ben Sherman <ben.sherman@seqera.io>
 */
class GroovyFreeTest {

    static final Path SOURCES = Path.of("src/main/java/nextflow/lang/types");

    /** The packages that the type model may import from. */
    static final Pattern ALLOWED_IMPORT = Pattern.compile(
        "import (static )?(java\\.|nextflow\\.lang\\.|nextflow\\.script\\.dsl\\.(?!Types;)|nextflow\\.script\\.types\\.(?!TypeCheckingUtils;)).*");

    @Test
    void sourcesDoNotImportGroovy() throws IOException {
        try( var files = Files.list(SOURCES) ) {
            for( var file : files.toList() ) {
                for( var line : Files.readAllLines(file) ) {
                    if( line.startsWith("import ") )
                        assertThat(line).as(file.getFileName().toString()).matches(ALLOWED_IMPORT);
                    assertThat(line).as(file.getFileName().toString()).doesNotContain("org.codehaus.groovy");
                }
            }
        }
    }

    /**
     * The declarations that reference Groovy types in their signatures
     * ({@code Closure}) or annotations ({@code @NamedParams}), directly or
     * through a supertype. They must be made Groovy-free before Groovy is
     * removed from nf-lang (phase 3).
     */
    static final Set<String> GROOVY_DECLARATIONS = Set.of(
        "nextflow.script.dsl.AgentDsl$AgentOutputDsl",
        "nextflow.script.dsl.FileOutputDsl",
        "nextflow.script.dsl.OutputDsl",
        "nextflow.script.dsl.ProcessDsl$DirectiveDsl",
        "nextflow.script.dsl.ProcessDsl$OutputDslV2",
        "nextflow.script.dsl.ScriptDsl",
        "nextflow.script.dsl.WorkflowDslV1",
        "nextflow.script.namespaces.ChannelNamespace",
        "nextflow.script.namespaces.WorkflowNamespace",
        "nextflow.script.types.Channel",
        "nextflow.script.types.shim.Path"
    );

    @Test
    void modelIsBuiltWithoutGroovy() throws Exception {
        var expected = new TreeMap<String,String>();
        for( var c : StdlibEquivalenceTest.declarations() )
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

        assertThat(groovy).isEqualTo(new TreeSet<>(GROOVY_DECLARATIONS));
        expected.keySet().removeAll(GROOVY_DECLARATIONS);
        assertThat(actual).isEqualTo(expected);
        assertThat(actual).containsKeys("nextflow.script.types.shim.List", "nextflow.script.types.Value", "nextflow.script.dsl.ProcessDsl");
    }

    /**
     * Loads the classes of nf-lang (but not Groovy) on top of the JDK, and
     * records the Groovy classes that are requested.
     */
    static class NoGroovyClassLoader extends URLClassLoader {

        final Set<String> requested = Collections.synchronizedSet(new LinkedHashSet<>());

        NoGroovyClassLoader(URL location) throws Exception {
            super(new URL[] { location, Probe.location() }, ClassLoader.getPlatformClassLoader());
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
