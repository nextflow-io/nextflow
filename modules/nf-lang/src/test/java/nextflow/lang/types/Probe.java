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

import java.net.URL;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.List;

import nextflow.config.control.ConfigLinter;
import nextflow.lang.format.FormattingOptions;
import nextflow.script.control.LintSource;
import nextflow.script.control.ScriptLinter;

/**
 * Describes the model of a declaration, or the results of lint, as text, so
 * that results in different class loaders can be compared. Must not reference test classes
 * other than itself.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class Probe {

    static URL location() throws Exception {
        return Probe.class.getProtectionDomain().getCodeSource().getLocation();
    }

    public static String describe(Object stdlib, Class<?> c) {
        var decl = ((Stdlib) stdlib).decl(c);
        var lines = new ArrayList<String>();
        lines.add(decl.kind() + " " + decl.qualifiedName() + decl.typeParams() + " " + decl.description());
        decl.supertypes().forEach(t -> lines.add("super " + t.display()));
        decl.allMethods().forEach(m -> lines.add(m + " " + m.params().stream().map(p -> p.namedParams().toString()).toList() + " " + m.description()));
        decl.allProperties().forEach(p -> lines.add(p + " " + p.description()));
        if( decl.ops() != null )
            decl.ops().methods().forEach(m -> lines.add("ops " + m));
        return String.join("\n", lines);
    }

    /**
     * Lint and format a script that includes a module, and a config file.
     */
    public static String lint(String script, String module, String config) throws Exception {
        var dir = Files.createTempDirectory("probe");
        var main = Files.writeString(dir.resolve("main.nf"), script);
        Files.writeString(dir.resolve("hello.nf"), module);
        var nextflowConfig = Files.writeString(dir.resolve("nextflow.config"), config);
        var options = new FormattingOptions(4, true, false, false, false);
        var lines = new ArrayList<String>();

        var scripts = new ScriptLinter(dir);
        scripts.add(main.toFile());
        scripts.analyze();
        for( var source : scripts.sources() ) {
            describe(source, lines);
            lines.add(scripts.format(source.uri(), options).text());
        }

        var configs = new ConfigLinter();
        configs.add(nextflowConfig.toFile());
        configs.analyze();
        for( var source : configs.sources() ) {
            describe(source, lines);
            lines.add(configs.format(source.uri(), options).text());
        }
        return String.join("\n", lines).replace(dir.toString(), "$DIR");
    }

    private static void describe(LintSource source, List<String> lines) {
        lines.add(source.uri().toString());
        source.errors().forEach(e -> lines.add("error " + e));
        source.warnings().forEach(w -> lines.add("warning " + w));
    }
}
