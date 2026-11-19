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

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Random;
import java.util.function.Consumer;
import java.util.stream.Stream;

import nextflow.lang.Golden;
import nextflow.lang.ast.Directive;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Nodes;
import nextflow.lang.ast.Param;
import nextflow.lang.format.Formatter;
import nextflow.lang.format.FormattingOptions;
import nextflow.lang.resolve.ConfigModule;
import nextflow.lang.resolve.ConfigResolver;
import nextflow.lang.resolve.LibIndex;
import nextflow.lang.resolve.Module;
import nextflow.lang.resolve.Resolution;
import nextflow.lang.resolve.Symbol;
import nextflow.lang.types.ConfigTypes;
import nextflow.lang.types.Stdlib;
import org.junit.jupiter.api.Test;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * Analyzes the scripts and config files of the test corpora, truncated at
 * many offsets or with a range deleted in the middle (deterministic), as the
 * language server does while a file is edited: the analysis, the resolution
 * and the type of every expression must not fail.
 */
class MalformedModuleFuzzTest {

    private static final int EDITS_PER_FILE = 300;

    private static final int MAX_DELETION = 40;

    private static final Path ROOT = Path.of("/nf-fuzz").toAbsolutePath();

    @Test
    void analyzeEditedScripts() {
        fuzz(".nf", MalformedModuleFuzzTest::analyzeScript);
    }

    @Test
    void resolveEditedConfigs() {
        fuzz(".config", MalformedModuleFuzzTest::resolveConfig);
    }

    private static void fuzz(String extension, Consumer<String> analyze) {
        var random = new Random(42);
        var failures = new ArrayList<String>();
        var count = 0;
        for( var file : corpus(extension) ) {
            var text = Golden.read(file);
            var edits = new ArrayList<String>();
            edits.add(text);
            for( int i = 0; i < EDITS_PER_FILE && text.length() > 0; i++ ) {
                var offset = random.nextInt(text.length());
                if( i % 2 == 0 )
                    edits.add(text.substring(0, offset));
                else
                    edits.add(text.substring(0, offset) + text.substring(Math.min(text.length(), offset + 1 + random.nextInt(MAX_DELETION))));
            }
            for( int i = 0; i < edits.size(); i++ ) {
                count++;
                try {
                    analyze.accept(edits.get(i));
                }
                catch( RuntimeException | StackOverflowError e ) {
                    failures.add(file + " edit " + i + ": " + e + " at " + origin(e));
                }
            }
        }
        assertThat(count).isGreaterThan(1000);
        assertThat(failures).isEmpty();
    }

    private static void analyzeScript(String text) {
        var analysis = new ScriptAnalysis(Stdlib.standard(), path -> null, ROOT, LibIndex.EMPTY);
        var module = Module.parse(ROOT.resolve("main.nf"), text);
        analysis.add(List.of(module));
        analysis.analyze();
        var diagnostics = analysis.diagnostics(module);
        assertThat(analysis.resolution(module)).isNotNull();
        if( !module.isWellFormed() ) {
            assertThat(analysis.typing(module)).isNull();
            assertThat(diagnostics).allMatch(module.parse()::isSyntaxError);
        }
        var resolution = analysis.resolution(module);
        var parents = Nodes.parents(module.root(), module.root().nodeCount());
        Nodes.walk(module.root(), node -> {
            if( node instanceof Expr expr )
                analysis.typeOf(module, expr);
            if( node instanceof Expr.Call || node instanceof Expr.Invoke || node instanceof Directive )
                analysis.methodTarget(module, node);
            if( node instanceof Expr.Property p )
                analysis.propertyTarget(module, p);
            if( node instanceof Expr.NamedArg na )
                analysis.namedParam(module, na);
            if( resolution.decls().get(node) instanceof Symbol.Local local )
                analysis.typeOf(module, local);
            assertThat(resolution.scopeAt(parents, node)).isNotNull();
            return true;
        });
        formatLabels(module, resolution);
    }

    /**
     * Format the parts of hover labels: legacy directive args (a few, since
     * each call lexes the file) and every type annotation.
     */
    private static void formatLabels(Module module, Resolution resolution) {
        var options = new FormattingOptions(2, true);
        var exprs = new ArrayList<Expr>();
        Nodes.walk(module.root(), node -> {
            if( node instanceof Directive d && exprs.size() < 4 ) {
                for( var arg : d.args() )
                    exprs.add(arg instanceof Expr.NamedArg na ? na.value() : (Expr) arg);
            }
            if( node instanceof Param p && p.type() != null )
                Formatter.format(p.type());
            return true;
        });
        for( var expr : exprs )
            Formatter.format(expr, module.source(), resolution, options);
    }

    /** The language server resolves every config file, including a malformed one. */
    private static void resolveConfig(String text) {
        var config = ConfigModule.parse(ROOT.resolve("nextflow.config"), text);
        var resolution = new ConfigResolver(Stdlib.standard(), path -> null, config).resolve();
        var parents = Nodes.parents(config.root(), config.root().nodeCount());
        var types = new ConfigTypes(Stdlib.standard(), config, resolution, ident -> null);
        Nodes.walk(config.root(), node -> {
            assertThat(resolution.scopeAt(parents, node)).isNotNull();
            if( node instanceof Expr.Closure closure )
                types.returnType(closure);
            if( node instanceof Expr expr )
                types.typeOf(expr);
            return true;
        });
    }

    /** The innermost frame of the analysis, to tell failures apart. */
    private static StackTraceElement origin(Throwable e) {
        for( var frame : e.getStackTrace() ) {
            if( frame.getClassName().startsWith("nextflow.lang.") && !frame.getClassName().startsWith("nextflow.lang.source.") )
                return frame;
        }
        return null;
    }

    private static List<Path> corpus(String extension) {
        try( Stream<Path> files = Stream.concat(Files.walk(Golden.ROOT.resolve("parse")), Stream.concat(Files.walk(Path.of("../../tests")), Files.walk(Path.of("../../tests-v1")))) ) {
            return files.filter(p -> p.toString().endsWith(extension) && Files.isRegularFile(p)).sorted().toList();
        }
        catch( IOException e ) {
            throw new UncheckedIOException(e);
        }
    }
}
