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
import java.nio.file.Path;
import java.util.TreeSet;
import java.util.zip.ZipFile;

import org.junit.jupiter.api.Test;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * Keeps {@link GroovyImports} in sync with the Groovy jar.
 */
class GroovyImportsTest {

    @Test
    void namesAreTheClassesOfTheDefaultGroovyPackages() throws Exception {
        var lang = new TreeSet<String>();
        var util = new TreeSet<String>();
        var jar = Path.of(groovy.lang.Closure.class.getProtectionDomain().getCodeSource().getLocation().toURI());
        try( var zip = new ZipFile(jar.toFile()) ) {
            zip.stream().forEach(entry -> {
                var name = entry.getName();
                if( name.contains("$") || !name.endsWith(".class") )
                    return;
                var simple = name.substring(name.lastIndexOf('/') + 1, name.length() - ".class".length());
                if( name.equals("groovy/lang/" + simple + ".class") )
                    lang.add(simple);
                else if( name.equals("groovy/util/" + simple + ".class") )
                    util.add(simple);
            });
        }
        var all = new TreeSet<>(lang);
        all.addAll(util);
        assertThat(new TreeSet<>(GroovyImports.NAMES)).isEqualTo(all);
        for( var name : util ) {
            if( !lang.contains(name) )
                assertThat(GroovyImports.qualifiedName(name)).isEqualTo("groovy.util." + name);
        }
        for( var name : lang )
            assertThat(GroovyImports.qualifiedName(name)).isEqualTo("groovy.lang." + name);
    }
}
