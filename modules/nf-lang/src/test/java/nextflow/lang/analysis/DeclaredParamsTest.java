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
package nextflow.lang.analysis;

import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Nodes;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.resolve.LibIndex;
import nextflow.lang.resolve.Module;
import nextflow.lang.types.PropertyDecl;
import nextflow.lang.types.Stdlib;
import nextflow.lang.types.Type;
import nextflow.lang.types.TypeDecl;
import nextflow.script.types.ParamsMap;
import org.junit.jupiter.api.Test;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.assertThatThrownBy;

/**
 * Specifies the type of {@code params} declared for a script without a params
 * block ({@link ScriptAnalysis#declareParams}), e.g. from a parameter schema.
 */
class DeclaredParamsTest {

    private static final Stdlib STDLIB = Stdlib.standard();

    private static final Path ROOT = Path.of("/nf-params").toAbsolutePath();

    /** {@code params} with {@code input: String} and {@code cpus: Integer}. */
    private static Type schemaParams() {
        var decl = TypeDecl.ofParams(STDLIB.decl(ParamsMap.class), null, d -> new TypeDecl.Members(
            List.of(),
            List.of(),
            List.of(
                new PropertyDecl(d, "input", STDLIB.typeOf(String.class), "The input samplesheet", false),
                new PropertyDecl(d, "cpus", STDLIB.typeOf(Integer.class), null, false)),
            List.of(),
            null));
        return new Type.ClassType(decl);
    }

    private record Analyzed(ScriptAnalysis analysis, Module module) {}

    private static Analyzed analyze(String text, Type params) {
        var analysis = new ScriptAnalysis(STDLIB, path -> null, ROOT, LibIndex.EMPTY);
        var module = Module.parse(ROOT.resolve("main.nf"), text);
        analysis.add(List.of(module));
        if( params != null )
            analysis.declareParams(module, params);
        analysis.analyze();
        return new Analyzed(analysis, module);
    }

    private static List<String> errors(Analyzed result) {
        return result.analysis().diagnostics(result.module()).stream()
            .filter(Diagnostic::isError)
            .map(Diagnostic::message)
            .toList();
    }

    private static List<Expr.Property> properties(Module module, String name) {
        var result = new ArrayList<Expr.Property>();
        Nodes.walk(module.root(), node -> {
            if( node instanceof Expr.Property p && p.name().text().equals(name) )
                result.add(p);
            return true;
        });
        return result;
    }

    @Test
    void checkTypedScriptAgainstDeclaredParams() {
        var text = """
            nextflow.enable.types = true

            workflow {
                def n: Integer = params.input
                def s: String = params.input
                def c: Integer = params.cpus
                println params.other
                println n
                println s
                println c
            }
            """;
        var result = analyze(text, schemaParams());
        assertThat(errors(result)).singleElement().asString().contains("cannot be assigned");
        var input = properties(result.module(), "input").get(0);
        assertThat(result.analysis().typeOf(result.module(), input).display()).isEqualTo("String");
        // a param that is not declared is not reported
        var other = properties(result.module(), "other").get(0);
        assertThat(result.analysis().typeOf(result.module(), other)).isEqualTo(Type.UNKNOWN);

        // without declared params, params are not checked
        assertThat(errors(analyze(text, null))).isEmpty();
    }

    @Test
    void preferTheParamsBlockOfTheScript() {
        var result = analyze("""
            nextflow.enable.types = true

            params {
                input: Integer
            }

            workflow {
                def s: String = params.input
                println s
            }
            """, schemaParams());
        assertThat(errors(result)).singleElement().asString().contains("cannot be assigned");
        var input = properties(result.module(), "input").get(0);
        assertThat(result.analysis().typeOf(result.module(), input).display()).isEqualTo("Integer");
    }

    @Test
    void rejectDeclarationsAfterTheAnalysisOrOfOtherTypes() {
        var analysis = new ScriptAnalysis(STDLIB, path -> null, ROOT, LibIndex.EMPTY);
        var module = Module.parse(ROOT.resolve("main.nf"), "workflow {}\n");
        analysis.add(List.of(module));
        assertThatThrownBy(() -> analysis.declareParams(module, STDLIB.typeOf(String.class)))
            .isInstanceOf(IllegalArgumentException.class);
        analysis.analyze();
        assertThatThrownBy(() -> analysis.declareParams(module, schemaParams()))
            .isInstanceOf(IllegalStateException.class);
    }
}
