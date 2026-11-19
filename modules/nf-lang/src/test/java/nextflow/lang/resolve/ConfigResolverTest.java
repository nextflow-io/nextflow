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

import java.net.URI;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import nextflow.lang.analysis.ConfigAnalysis;
import nextflow.lang.ast.ConfigStmt;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.Nodes;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.types.ClassResolver;
import nextflow.lang.types.Stdlib;
import nextflow.test.TestUtils;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static nextflow.lang.resolve.Scripts.assertErrors;
import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.tuple;

/**
 * Specifies the name resolution of config files ({@link ConfigResolver}),
 * ported from the specs of the former {@code ConfigResolveVisitor} and
 * config {@code ResolveIncludeVisitor}.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class ConfigResolverTest {

    @Test
    void reportUndefinedVariable() {
        var errors = Configs.check("""
            process.clusterOptions = "--cpus ${process.cpus}"
            """);
        assertErrors(errors, tuple(1, 36, "`process` is not defined"));
    }

    @Test
    void reportUndefinedVariableWithEnvHint() {
        var errors = Configs.check("""
            process.clusterOptions = "--cpus $PROCESS_CPUS"
            """);
        assertErrors(errors, tuple(1, 34, "`PROCESS_CPUS` is not defined (hint: use `env('...')` to access environment variable)"));
    }

    @Test
    void reportConfigIncludeInProfilesBlock(@TempDir Path root) {
        var config = TestUtils.tempFile(root, "nextflow.config", """
            profiles {
                includeConfig 'extra.config'
            }
            """);
        TestUtils.tempFile(root, "extra.config", "");
        assertErrors(Configs.check(config), tuple(2, 5, "Config includes are only allowed at the top-level or in a profile"));
    }

    @Test
    void allowConfigIncludeInProfile(@TempDir Path root) {
        var config = TestUtils.tempFile(root, "nextflow.config", """
            profiles {
                extra {
                    includeConfig 'extra.config'
                }
            }
            """);
        TestUtils.tempFile(root, "extra.config", "");
        assertThat(Configs.check(config)).isEmpty();
    }

    @Test
    void reportUndeclaredVariableInClosure() {
        var errors = Configs.check("""
            process {
                clusterOptions = {
                    args_list = []
                    args_list.join(' ')
                }()
            }
            """);
        assertErrors(errors,
            tuple(3, 9, "`args_list` was assigned but not declared"),
            tuple(4, 9, "`args_list` is not defined"));
    }

    @Test
    void allowDeclaredVariableInClosure() {
        var errors = Configs.check("""
            process {
                clusterOptions = {
                    def args_list = []
                    args_list.join(' ')
                }()
            }
            """);
        assertThat(errors).isEmpty();
    }

    @Test
    void allowDynamicProcessDirectivesToReferenceProcessInputs() {
        var errors = Configs.check("""
            process {
                ext.prefix = { "${meta.id}.filter1" }

                publishDir = [
                    path: { "${params.outdir}/${task.process.tokenize(':')[-1].tokenize('_')[0].toLowerCase()}" },
                    mode: params.publish_dir_mode,
                ]

                publishDir = [
                    path: { "${params.outdir}/imputation/${meta.tools}/samples/" },
                    mode: params.publish_dir_mode,
                ]
            }
            """);
        assertThat(errors).isEmpty();
    }

    @Test
    void reportProcessInputReferenceOutsideDynamicDirective() {
        var errors = Configs.check("""
            process {
                ext.prefix = { "${meta.id}.filter1" }()
            }
            """);
        assertErrors(errors, tuple(2, 23, "`meta` is not defined"));
    }

    @Test
    void allowTaskReferenceInExecutorJobName() {
        var errors = Configs.check("""
            executor.jobName = { "$task.name - $task.hash" }
            """);
        assertThat(errors).isEmpty();
    }

    // -- includes

    @Test
    void reportInvalidIncludeSource(@TempDir Path root) {
        var config = TestUtils.tempFile(root, "nextflow.config", """
            includeConfig 'extra.config'
            """);
        var extra = root.resolve("extra.config");
        assertErrors(Configs.check(config), tuple(1, 1, "Invalid include source: '" + extra + "'"));
    }

    @Test
    void resolveInclude(@TempDir Path root) {
        var config = TestUtils.tempFile(root, "nextflow.config", """
            includeConfig 'extra.config'
            """);
        TestUtils.tempFile(root, "extra.config", """
            process.cpus = 8
            """);
        assertThat(Configs.check(config)).isEmpty();
    }

    /** Included files are only checked to exist, so an include cycle or a broken included file is not an error of the includer. */
    @Test
    void doNotLoadIncludedFiles(@TempDir Path root) throws Exception {
        var config = TestUtils.tempFile(root, "nextflow.config", """
            includeConfig 'a.config'
            includeConfig 'conf'
            """);
        TestUtils.tempFile(root, "a.config", """
            includeConfig 'nextflow.config'
            process.cpus = = 8
            """);
        Files.createDirectory(root.resolve("conf"));
        assertThat(Configs.check(config)).isEmpty();
    }

    @Test
    void doNotResolveRemoteInclude(@TempDir Path root) {
        var config = TestUtils.tempFile(root, "nextflow.config", """
            includeConfig 'http://example.com/nextflow.config'
            includeConfig 's3://bucket/nextflow.config'
            """);
        assertThat(Configs.check(config)).isEmpty();
    }

    @Test
    void doNotResolveDynamicInclude(@TempDir Path root) {
        var config = TestUtils.tempFile(root, "nextflow.config", """
            includeConfig ({ 'extra.config' }())
            includeConfig "${params.name}.config"
            """);
        assertThat(Configs.check(config)).isEmpty();
    }

    /** A literal that is not a string is a constant in the Groovy AST, so it was checked as well. */
    @Test
    void reportInvalidLiteralIncludeSource(@TempDir Path root) {
        var config = TestUtils.tempFile(root, "nextflow.config", """
            includeConfig 1
            includeConfig true
            """);
        assertErrors(Configs.check(config),
            tuple(1, 1, "Invalid include source: '" + root.resolve("1") + "'"),
            tuple(2, 1, "Invalid include source: '" + root.resolve("true") + "'"));
    }

    /** The former visitor failed on a file URI that is not a local path. */
    @Test
    void reportIncludeSourceThatIsNotAPath(@TempDir Path root) {
        var config = TestUtils.tempFile(root, "nextflow.config", """
            includeConfig 'file://host/x.config'
            includeConfig 'file:x.config'
            """);
        assertErrors(Configs.check(config),
            tuple(1, 1, "Invalid include source: 'file://host/x.config'"),
            tuple(2, 1, "Invalid include source: 'file:x.config'"));
    }

    @Test
    void includeUri() {
        var base = URI.create("file:///work/conf/nextflow.config");
        assertThat(ConfigResolver.includeUri(base, "base.config")).isEqualTo(URI.create("file:///work/conf/base.config"));
        assertThat(ConfigResolver.includeUri(base, "../x.config")).isEqualTo(URI.create("file:///work/x.config"));
        assertThat(ConfigResolver.includeUri(base, "https://example.com/x.config")).isEqualTo(URI.create("https://example.com/x.config"));
        assertThat(ConfigResolver.isLocal(URI.create("s3://bucket/x.config"))).isFalse();
        assertThat(ConfigResolver.isLocal(base)).isTrue();
    }

    // -- deviations from the former visitors

    /** Without the runtime classes, a qualified name that is not in the JDK is an opaque class, as in scripts. */
    @Test
    void qualifiedNamesAreOpaque() {
        assertThat(Configs.check("""
            params.a = nextflow.util.Duration.of('1h')
            params.b = foo.bar.Baz
            params.c = javax.foo.Bar
            """)).isEmpty();
    }

    /**
     * With the runtime classes, a qualified name is a class only if the
     * runtime has it, so that a misspelled class reports the first name, as
     * the runtime did before.
     */
    @Test
    void qualifiedNamesAreCheckedAgainstRuntimeClasses() {
        ClassResolver runtime = name -> "nextflow.util.Duration".equals(name) || "groovy.json.JsonGenerator$Options".equals(name) ? Object.class : null;
        var analysis = new ConfigAnalysis(Stdlib.standard(), new FileSourceLoader(), runtime);
        var config = analysis.add(null, """
            params.a = nextflow.util.Duration.of('1h')
            params.b = nextflow.util.Duraton.of('1h')
            params.c = foo.bar.Baz
            params.d = 1 as foo.bar.Baz
            params.e = new groovy.json.JsonGenerator.Options()
            process.ext.args = { meta.id.Foo }
            """);
        analysis.analyze();
        assertErrors(analysis.analysisDiagnostics(config),
            tuple(4, 12, "`foo.bar.Baz` is not defined"),
            tuple(2, 12, "`nextflow` is not defined"),
            tuple(3, 12, "`foo` is not defined"));
    }

    @Test
    void addConfigTextsWithoutFile() {
        var analysis = new ConfigAnalysis(Stdlib.standard(), new FileSourceLoader());
        var a = analysis.add(null, "params.a = 1");
        var b = analysis.add(null, "params.b = x");
        analysis.analyze();
        assertThat(analysis.configs()).containsExactly(a, b);
        assertThat(analysis.analysisDiagnostics(a)).isEmpty();
        assertErrors(analysis.analysisDiagnostics(b), tuple(1, 12, "`x` is not defined"));
    }

    // -- results

    @Test
    void resolvedNames() {
        var analysis = Configs.analyze("nextflow.config", """
            params.a = env('HOME') + params.x
            process.ext.args = { v -> v + task.cpus + meta.id }
            """);
        var config = analysis.config(Configs.ROOT.resolve("nextflow.config"));
        var resolution = analysis.resolution(config);
        var root = config.root();
        var assign = (ConfigStmt.Assign) root.stmts().get(0);
        var plus = (Expr.Binary) assign.value();
        var env = (Expr.Call) plus.left();
        var params = (Expr.Ident) ((Expr.Property) plus.right()).receiver();
        assertThat(resolution.refs().get(env)).isInstanceOfSatisfying(Symbol.Builtin.class, b -> assertThat(b.isConstant()).isFalse());
        assertThat(resolution.refs().get(params)).isInstanceOfSatisfying(Symbol.Builtin.class, b -> assertThat(b.isConstant()).isTrue());

        var closure = (Expr.Closure) ((ConfigStmt.Assign) root.stmts().get(1)).value();
        var param = closure.params().get(0);
        assertThat(resolution.decls().get(param)).isInstanceOf(Symbol.Local.class);
        var idents = new ArrayList<Expr.Ident>();
        Nodes.forEachChild(closure, n -> collectIdents(n, idents));
        var names = idents.stream().map(i -> i.name() + "=" + (resolution.refs().get(i) == null ? "null" : resolution.refs().get(i).getClass().getSimpleName())).toList();
        // `meta` is a process input, which is not known in the config
        assertThat(names).containsExactly("v=Local", "task=Builtin", "meta=null");
    }

    private static void collectIdents(Node node, List<Expr.Ident> result) {
        if( node instanceof Expr.Ident i )
            result.add(i);
        Nodes.forEachChild(node, n -> collectIdents(n, result));
    }

    @Test
    void syntaxErrorsSkipTheAnalysis() {
        var analysis = Configs.analyze("nextflow.config", """
            process.cpus = = 1
            params.x = foo
            """);
        var config = analysis.config(Configs.ROOT.resolve("nextflow.config"));
        assertThat(analysis.resolution(config)).isNull();
        assertThat(analysis.diagnostics(config)).hasSize(1);
        assertThat(analysis.diagnostics(config).get(0).code()).isNotEqualTo(ErrorCode.E0220);
    }

    @Test
    void missingFile() {
        var analysis = Configs.analyze();
        assertThat(analysis.config(Configs.ROOT.resolve("missing.config"))).isNull();
    }
}
