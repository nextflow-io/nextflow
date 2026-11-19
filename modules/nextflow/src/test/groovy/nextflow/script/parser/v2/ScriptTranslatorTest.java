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

package nextflow.script.parser.v2;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import nextflow.lang.analysis.ScriptAnalysis;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.resolve.FileSourceLoader;
import nextflow.lang.resolve.LibIndex;
import nextflow.lang.types.ClassResolver;
import nextflow.lang.types.Stdlib;
import nextflow.script.dsl.Nullable;
import org.codehaus.groovy.ast.ClassHelper;
import org.codehaus.groovy.ast.ClassNode;
import org.codehaus.groovy.ast.MethodNode;
import org.codehaus.groovy.ast.ModuleNode;
import org.codehaus.groovy.ast.expr.ArgumentListExpression;
import org.codehaus.groovy.ast.expr.ClassExpression;
import org.codehaus.groovy.ast.expr.ClosureExpression;
import org.codehaus.groovy.ast.expr.ConstantExpression;
import org.codehaus.groovy.ast.expr.ConstructorCallExpression;
import org.codehaus.groovy.ast.expr.DeclarationExpression;
import org.codehaus.groovy.ast.expr.Expression;
import org.codehaus.groovy.ast.expr.ListExpression;
import org.codehaus.groovy.ast.expr.MethodCallExpression;
import org.codehaus.groovy.ast.expr.TupleExpression;
import org.codehaus.groovy.ast.expr.VariableExpression;
import org.codehaus.groovy.ast.stmt.BlockStatement;
import org.codehaus.groovy.ast.stmt.ExpressionStatement;
import org.codehaus.groovy.ast.stmt.IfStatement;
import org.codehaus.groovy.ast.stmt.Statement;
import org.codehaus.groovy.control.CompilationFailedException;
import org.codehaus.groovy.control.CompilerConfiguration;
import org.codehaus.groovy.control.ErrorCollector;
import org.codehaus.groovy.control.SourceUnit;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.assertThatThrownBy;

/**
 * Specifies the Groovy AST built by {@link ScriptTranslator}, and the errors
 * and process names that {@link ScriptCompiler} reports.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class ScriptTranslatorTest {

    @TempDir
    Path dir;

    // -- helpers

    private static ClassNode resolveClass(String name) {
        try {
            return ClassHelper.make(Class.forName(name));
        }
        catch( ClassNotFoundException e ) {
            return null;
        }
    }

    private Path write(String name, String text) throws IOException {
        var path = dir.resolve(name);
        Files.createDirectories(path.getParent());
        Files.writeString(path, text.stripIndent());
        return path;
    }

    /**
     * Translate a script and the scripts it includes, which must have no
     * errors, and return the module of each one by file name.
     */
    private Map<String,ModuleNode> translateAll(Path main) {
        var analysis = new ScriptAnalysis(Stdlib.standard(), new FileSourceLoader(), dir, LibIndex.EMPTY, ClassResolver.of(getClass().getClassLoader()), true);
        var mainModule = analysis.add(main);
        analysis.analyze();
        for( var module : analysis.modules() ) {
            var errors = analysis.diagnostics(module).stream().filter(Diagnostic::isError).map(Diagnostic::message).toList();
            assertThat(errors).as(module.path().toString()).isEmpty();
        }
        var config = new CompilerConfiguration();
        config.setScriptBaseClass("nextflow.script.BaseScript");
        var program = new ScriptTranslator.Program(analysis, ScriptTranslatorTest::resolveClass);
        var translators = new LinkedHashMap<String,ScriptTranslator>();
        var i = 0;
        for( var module : analysis.modules() ) {
            var name = module == mainModule ? "Main" : "Module" + (i++);
            var su = new SourceUnit(name, module.source().text(), config, null, new ErrorCollector(config));
            translators.put(module.path().getFileName().toString(), program.add(module, su));
        }
        program.declareTypes();
        var result = new LinkedHashMap<String,ModuleNode>();
        translators.forEach((name, translator) -> {
            translator.translate();
            result.put(name, translator.moduleNode());
        });
        return result;
    }

    private ModuleNode translate(String text) throws IOException {
        return translateAll(write("main.nf", text)).get("main.nf");
    }

    private static List<Statement> statements(ModuleNode module) {
        return module.getStatementBlock().getStatements();
    }

    /** The call of a statement of the script, e.g. {@code process(...)}, by method name. */
    private static MethodCallExpression call(ModuleNode module, String name) {
        return statements(module).stream()
            .filter(st -> st instanceof ExpressionStatement es && es.getExpression() instanceof MethodCallExpression mce && name.equals(mce.getMethodAsString()))
            .map(st -> (MethodCallExpression) ((ExpressionStatement) st).getExpression())
            .findFirst()
            .orElseThrow(() -> new AssertionError("no call to " + name));
    }

    private static List<Expression> args(MethodCallExpression call) {
        return ((TupleExpression) call.getArguments()).getExpressions();
    }

    private static Expression arg(MethodCallExpression call, int i) {
        return args(call).get(i);
    }

    /** The statements of the closure body of a process, workflow or agent definition. */
    private static List<Statement> body(MethodCallExpression definition) {
        var closure = (ClosureExpression) args(definition).get(args(definition).size() - 1);
        return ((BlockStatement) closure.getCode()).getStatements();
    }

    /** The calls of a block of directives. */
    private static List<MethodCallExpression> calls(Statement block) {
        var result = new ArrayList<MethodCallExpression>();
        for( var st : ((BlockStatement) block).getStatements() )
            result.add((MethodCallExpression) ((ExpressionStatement) st).getExpression());
        return result;
    }

    private static Expression closureValue(Expression closure) {
        var code = ((ClosureExpression) closure).getCode();
        var st = code instanceof BlockStatement block ? block.getStatements().get(0) : code;
        return ((ExpressionStatement) st).getExpression();
    }

    private static ClassNode hiddenClass(ModuleNode module, String name) {
        return module.getClasses().stream()
            .filter(cn -> cn.getName().equals(name))
            .findFirst()
            .orElseThrow(() -> new AssertionError("no class " + name));
    }

    /** The method calls, constructor calls and class expressions in a node, as text, including in closures. */
    private static List<String> find(org.codehaus.groovy.ast.ASTNode node) {
        var result = new ArrayList<String>();
        var visitor = new org.codehaus.groovy.ast.CodeVisitorSupport() {
            @Override
            public void visitMethodCallExpression(MethodCallExpression call) {
                result.add(call.getObjectExpression().getText() + "." + call.getMethodAsString());
                super.visitMethodCallExpression(call);
            }

            @Override
            public void visitConstructorCallExpression(ConstructorCallExpression call) {
                result.add("new " + call.getType().getName());
                super.visitConstructorCallExpression(call);
            }

            @Override
            public void visitClassExpression(ClassExpression expression) {
                result.add(expression.getType().redirect().getName());
            }
        };
        if( node instanceof Statement st )
            st.visit(visitor);
        else
            ((Expression) node).visit(visitor);
        return result;
    }

    private ScriptCompiler.CompileResult compile(Path main) throws IOException {
        return new ScriptCompiler(false, null, getClass().getClassLoader(), dir).compile(main.toFile());
    }

    private List<String> compileErrors(String text) throws IOException {
        var compiler = new ScriptCompiler(false, null, getClass().getClassLoader(), dir);
        assertThatThrownBy(() -> compiler.compile(write("main.nf", text).toFile()))
            .isInstanceOf(CompilationFailedException.class);
        return compiler.getErrors().stream()
            .map(e -> e.getCause().getStartLine() + ":" + e.getCause().getStartColumn() + " " + e.getCause().getOriginalMessage())
            .toList();
    }

    // -- expressions

    @Test
    void translateLiteralsAsGroovy() throws IOException {
        var module = translate("""
            def f() {
                def a = 1
                def b = 10000000000
                def c = 1.5
                def d = 'x'
                def e = "x"
                def f = "${a}"
                def g = { -> a }
                def h = { a }
                def i = { x -> x }
            }
            """);
        var code = (BlockStatement) module.getClasses().get(0).getMethods("f").get(0).getCode();
        var decls = code.getStatements().stream().map(st -> ((DeclarationExpression) ((ExpressionStatement) st).getExpression()).getRightExpression()).toList();
        // number literal types follow the source text
        assertThat(((ConstantExpression) decls.get(0)).getValue()).isEqualTo(1);
        assertThat(((ConstantExpression) decls.get(1)).getValue()).isEqualTo(10000000000L);
        assertThat(((ConstantExpression) decls.get(2)).getValue()).isEqualTo(new BigDecimal("1.5"));
        // a string without interpolation is a string, a GString is converted to a string
        assertThat(((ConstantExpression) decls.get(3)).getValue()).isEqualTo("x");
        assertThat(((ConstantExpression) decls.get(4)).getValue()).isEqualTo("x");
        assertThat(decls.get(5)).isInstanceOf(MethodCallExpression.class);
        assertThat(((MethodCallExpression) decls.get(5)).getMethodAsString()).isEqualTo("toString");
        // a closure has an implicit `it` parameter with or without `->`, as before
        assertThat(((ClosureExpression) decls.get(6)).getParameters()).isEmpty();
        assertThat(((ClosureExpression) decls.get(7)).getParameters()).isEmpty();
        assertThat(((ClosureExpression) decls.get(8)).getParameters()).hasSize(1);
    }

    @Test
    void delegateComparisonsToLangHelpers() throws IOException {
        var module = translate("""
            def f(a, b) {
                a == b && a != b && a < b
            }
            """);
        var method = module.getClasses().get(0).getMethods("f").get(0);
        var text = method.getCode().getText();
        assertThat(text).contains("nextflow.util.LangHelpers.compareEqual(a, b)");
        assertThat(text).contains("!(nextflow.util.LangHelpers.compareEqual(a, b))");
        assertThat(text).contains("nextflow.util.LangHelpers.compareLessThan(a, b)");
    }

    @Test
    void keepSourcePositions() throws IOException {
        var module = translate("""
            def f(x) {
                if( x > 1 )
                    return x
                println(
                    x
                )
            }
            """);
        var method = module.getClasses().get(0).getMethods("f").get(0);
        assertThat(method.getLineNumber()).isEqualTo(1);
        assertThat(method.getLastLineNumber()).isEqualTo(7);
        var stmts = ((BlockStatement) method.getCode()).getStatements();
        var ifs = (IfStatement) stmts.get(0);
        assertThat(ifs.getLineNumber()).isEqualTo(2);
        // a rewritten comparison keeps the position of the comparison (of its parentheses)
        var condition = ifs.getBooleanExpression();
        assertThat(condition.getLineNumber()).isEqualTo(2);
        assertThat(condition.getColumnNumber()).isEqualTo(7);
        var println = (MethodCallExpression) ((ExpressionStatement) stmts.get(1)).getExpression();
        assertThat(println.getLineNumber()).isEqualTo(4);
        assertThat(println.getLastLineNumber()).isEqualTo(6);
    }

    @Test
    void keepStatementLabels() throws IOException {
        var module = translate("""
            workflow {
                channel.of(1, 2).branch { v ->
                    small: v < 2
                    large: true
                }
            }
            """);
        // the branch criteria are rewritten from the labels
        assertThat(find(module.getStatementBlock())).contains("new nextflow.script.TokenBranchDef", "new nextflow.script.TokenBranchChoice");
    }

    // -- classes

    @Test
    void resolveClassNames() throws IOException {
        var module = translate("""
            def f() {
                def a = Math.max(1, 2)
                def b = nextflow.util.Duration.of('1h')
                def c = new LinkedHashMap()
                def d = 1 as Long
            }
            """);
        var code = (BlockStatement) module.getClasses().get(0).getMethods("f").get(0).getCode();
        var values = code.getStatements().stream().map(st -> ((DeclarationExpression) ((ExpressionStatement) st).getExpression()).getRightExpression()).toList();
        assertThat(((ClassExpression) ((MethodCallExpression) values.get(0)).getObjectExpression()).getType().redirect().getName()).isEqualTo("java.lang.Math");
        assertThat(((ClassExpression) ((MethodCallExpression) values.get(1)).getObjectExpression()).getType().redirect().getName()).isEqualTo("nextflow.util.Duration");
        assertThat(((ConstructorCallExpression) values.get(2)).getType().redirect().getName()).isEqualTo("java.util.LinkedHashMap");
        // a type keeps the class as written (not the standard type Integer)
        assertThat(values.get(3).getType().redirect().getName()).isEqualTo("java.lang.Long");
    }

    @Test
    void channelIsTheRuntimeChannelInUntypedScripts() throws IOException {
        var module = translate("""
            workflow {
                Channel.of(1)
            }
            """);
        assertThat(find(module.getStatementBlock())).contains("nextflow.Channel.of");
        assertThat(module.getImport("channel").getType().getName()).isEqualTo("nextflow.Channel");
    }

    @Test
    void translateRecordsAndEnums() throws IOException {
        var module = translate("""
            nextflow.enable.types = true

            record Sample {
                id: String
                reads: Path?
            }

            enum Color { RED, GREEN }

            def f(s: Sample) -> Sample {
                def x = s as Sample
                def y = [s] as List<Sample>
                def c = Color.RED
                return s
            }
            """);
        var sample = hiddenClass(module, "Sample");
        assertThat(sample).isInstanceOf(RecordNode.class);
        assertThat(sample.getField("id").getAnnotations()).isEmpty();
        assertThat(sample.getField("reads").getAnnotations()).extracting(an -> an.getClassNode().getName()).containsExactly(Nullable.class.getName());
        assertThat(hiddenClass(module, "Color").isEnum()).isTrue();
        assertThat(statements(module).stream().map(Statement::getText))
            .contains("this.declareType(Sample)", "this.declareType(Color)");

        // record types are erased from functions, casts to records and generic types are kept by TypeHelper
        var f = module.getClasses().get(0).getMethods("f").get(0);
        assertThat(f.getParameters()[0].getType()).isEqualTo(ClassHelper.dynamicType());
        assertThat(ClassHelper.isDynamicTyped(f.getReturnType())).isTrue();
        var text = f.getCode().getText();
        assertThat(text).contains("nextflow.util.TypeHelper.asType(s, Sample)");
        assertThat(text).contains("nextflow.util.TypeHelper.asType([s], Main.__ParameterizedTypes, _0)");
        assertThat(hiddenClass(module, "Main.__ParameterizedTypes").getField("_0").getType().toString(false)).isEqualTo("java.util.List<Sample>");
    }

    @Test
    void shareRecordClassesAcrossIncludes() throws IOException {
        write("types.nf", """
            nextflow.enable.types = true

            record Sample {
                id: String
            }
            """);
        var modules = translateAll(write("main.nf", """
            nextflow.enable.types = true

            include { Sample } from './types.nf'

            def f(x) {
                x as Sample
            }
            """));
        var sample = hiddenClass(modules.get("types.nf"), "Sample");
        var f = modules.get("main.nf").getClasses().get(0).getMethods("f").get(0);
        var call = (MethodCallExpression) ((ExpressionStatement) ((BlockStatement) f.getCode()).getStatements().get(0)).getExpression();
        var type = ((ClassExpression) ((ArgumentListExpression) call.getArguments()).getExpression(1)).getType();
        assertThat(type.redirect()).isSameAs(sample);
        assertThat(statements(modules.get("main.nf")).stream().map(Statement::getText))
            .anyMatch(text -> text.contains("new nextflow.script.IncludeDef.Module(Sample)"));
    }

    // -- params and includes

    @Test
    void declareParamsWithTheirTypes() throws IOException {
        var module = translate("""
            nextflow.enable.types = true

            params {
                input: Path
                n: Integer = 1
                name: String?
            }

            workflow {
                println(params.n)
            }
            """);
        var paramsType = hiddenClass(module, "Main.__Params");
        assertThat(paramsType.getField("input").getType().redirect().getName()).isEqualTo("java.nio.file.Path");
        assertThat(paramsType.getField("n").getInitialExpression().getText()).isEqualTo("1");
        var params = call(module, "params");
        var declares = ((BlockStatement) ((ClosureExpression) arg(params, 1)).getCode()).getStatements().stream().map(Statement::getText).toList();
        assertThat(declares).containsExactly(
            "this.declare(input, false)",
            "this.declare(n, false, 1)",
            "this.declare(name, true)");
        // the entry workflow takes the params
        var workflow = call(module, "workflow");
        assertThat(hiddenClass(module, "Main.__Takes").getField("params")).isNotNull();
        assertThat(body(workflow).get(0).getText()).contains("this._take_(params, Main.__Takes, false)");
    }

    @Test
    void includeParamsOfAPipelineAsAType() throws IOException {
        write("pipe.nf", """
            nextflow.enable.types = true

            params {
                input: String
                n: Integer?
            }

            workflow {
                main:
                println(params.input)
            }
            """);
        var modules = translateAll(write("main.nf", """
            nextflow.enable.types = true

            include { workflow as PIPE; params as PipeParams } from './pipe.nf'

            workflow {
                main:
                def p: PipeParams = record(input: 'x')
                PIPE(p)
            }
            """));
        var main = modules.get("main.nf");
        var type = hiddenClass(main, "Main.PipeParams");
        // the params of an included pipeline are partial
        assertThat(type.getFields()).allSatisfy(fn -> assertThat(fn.getAnnotations()).hasSize(1));
        var include = statements(main).stream().map(Statement::getText).filter(text -> text.contains("IncludeDef")).toList();
        assertThat(include).singleElement().asString()
            .contains("new nextflow.script.IncludeDef.Module(workflow, PIPE)")
            .doesNotContain("PipeParams");
    }

    // -- processes

    @Test
    void makeDirectivesWithVariablesLazy() throws IOException {
        var module = translate("""
            def foo() { 2 }

            process FOO {
                cpus foo()
                memory params.mem
                time task.attempt
                tag "${x}"
                executor "${x}"

                input:
                val x

                script:
                "echo $x"
            }
            """);
        var directives = calls(body(call(module, "process")).get(0));
        assertThat(directives).extracting(d -> arg(d, 0) instanceof ClosureExpression)
            .containsExactly(false, false, true, true, false);
    }

    @Test
    void translateLegacyInputsAndOutputs() throws IOException {
        var module = translate("""
            process FOO {
                input:
                tuple val(id), path(reads)
                each x
                val y

                output:
                tuple val(id), path('*.bam'), emit: bam
                stdout emit: out

                script:
                "echo $id"
            }
            """);
        var body = body(call(module, "process"));
        var inputs = calls(body.get(1));
        assertThat(inputs).extracting(MethodCallExpression::getMethodAsString).containsExactly("_in_tuple", "_in_each", "_in_val");
        assertThat(inputs.get(0).getArguments().getText()).isEqualTo("(new nextflow.script.TokenValCall(new nextflow.script.TokenVar(id)), new nextflow.script.TokenPathCall(new nextflow.script.TokenVar(reads)))");
        var outputs = calls(body.get(2));
        assertThat(outputs).extracting(MethodCallExpression::getMethodAsString).containsExactly("_out_tuple", "_out_stdout");
        assertThat(outputs.get(0).getArguments().getText()).contains("emit:bam");
    }

    @Test
    void escapePathsInTaskScriptAndCollectReferences() throws IOException {
        var module = translate("""
            process hello {
                input:
                val x

                script:
                \"""
                echo ${params.x} ${task.ext.args} ${x}
                \"""
            }
            """);
        var bodyDef = (ConstructorCallExpression) ((ExpressionStatement) body(call(module, "process")).get(5)).getExpression();
        var arguments = ((ArgumentListExpression) bodyDef.getArguments()).getExpressions();
        assertThat(find(arguments.get(0))).contains("nextflow.util.LangHelpers.applyPathEscapeAware");
        assertThat(((ConstantExpression) arguments.get(1)).getValue()).isEqualTo("    \"\"\"\n    echo ${params.x} ${task.ext.args} ${x}\n    \"\"\"\n");
        assertThat(arguments.get(2).getText()).isEqualTo("script");
        var refs = ((ListExpression) arguments.get(3)).getExpressions().stream()
            .map(ref -> ((ConstantExpression) ((TupleExpression) ((ConstructorCallExpression) ref).getArguments()).getExpression(0)).getValue())
            .toList();
        assertThat(refs).containsExactlyInAnyOrder("params.x", "task.ext.args");
    }

    @Test
    void generateImplicitStagersForTypedInputs() throws IOException {
        var cases = new LinkedHashMap<String,List<String>>();
        cases.put("x: Integer", List.of());
        cases.put("vcf: Path", List.of("vcf"));
        cases.put("vcf: Path?", List.of("vcf"));
        cases.put("vcfs: List<Path>", List.of("vcfs"));
        cases.put("vcfs: Set<Path>", List.of("vcfs"));
        cases.put("record(id: String, vcf: Path)", List.of("vcf"));
        cases.put("vcf: Vcf", List.of("vcf?.vcf", "vcf?.tbi", "vcf?.extra"));
        cases.put("vcfs: List<Vcf>", List.of(
            "vcfs*.vcf?.findAll({ java.lang.Object p -> ... })",
            "vcfs*.tbi?.findAll({ java.lang.Object p -> ... })",
            "vcfs*.extra?.collectMany({ java.lang.Object e -> ... })"));
        cases.put("cohorts: List<Cohort>", List.of(
            "cohorts*.vcfs?.collectMany({ java.lang.Object e -> ... })*.vcf?.findAll({ java.lang.Object p -> ... })",
            "cohorts*.vcfs?.collectMany({ java.lang.Object e -> ... })*.tbi?.findAll({ java.lang.Object p -> ... })",
            "cohorts*.vcfs?.collectMany({ java.lang.Object e -> ... })*.extra?.collectMany({ java.lang.Object e -> ... })"));
        var n = 0;
        for( var entry : cases.entrySet() ) {
            var module = translateAll(write("s" + (n++) + "/main.nf", """
                nextflow.enable.types = true

                record Vcf {
                    id: String
                    vcf: Path
                    tbi: Path?
                    extra: List<Path>
                }

                record Cohort {
                    id: String
                    vcfs: List<Vcf>
                }

                process CHECK {
                    input:
                    %s

                    script:
                    'true'
                }
                """.formatted(entry.getKey()))).get("main.nf");
            var stagers = calls(body(call(module, "processV2")).get(1));
            assertThat(stagers).as(entry.getKey()).allSatisfy(c -> assertThat(c.getMethodAsString()).isEqualTo("stageAs"));
            assertThat(stagers).as(entry.getKey()).extracting(c -> closureValue(arg(c, 0)).getText()).containsExactlyElementsOf(entry.getValue());
        }
    }

    @Test
    void lowerTypedOutputs() throws IOException {
        var module = translate("""
            nextflow.enable.types = true

            process FOO {
                input:
                x: Path

                output:
                bam: Path = file("${x}.bam")
                n: String = env('N')
                v: String = eval('echo hi')
                x

                topic:
                file('versions.yml') >> 'versions'

                script:
                "echo ${x}"
            }
            """);
        var body = body(call(module, "processV2"));
        var unstagers = calls(body.get(2));
        assertThat(unstagers).extracting(MethodCallExpression::getMethodAsString)
            .containsExactly("_unstage_files", "_unstage_env", "_unstage_eval", "_unstage_files");
        var outputs = calls(body.get(4));
        assertThat(outputs).extracting(o -> ((ConstantExpression) arg(o, 0)).getValue()).containsExactly("bam", "n", "v", "x");
        // a bare output has the type of the variable that it names
        assertThat(outputs).extracting(o -> arg(o, 1).getType().redirect().getName())
            .containsExactly("java.nio.file.Path", "java.lang.String", "java.lang.String", "java.nio.file.Path");
        assertThat(closureValue(arg(outputs.get(0), 2)).getText()).isEqualTo("this._file([:], $path0)");
        var topics = calls(body.get(5));
        assertThat(topics).extracting(MethodCallExpression::getMethodAsString).containsExactly("_topic_");
    }

    @Test
    void inferTheTypeOfAnUnnamedOutput() throws IOException {
        var module = translate("""
            nextflow.enable.types = true

            process FOO {
                output:
                stdout()

                script:
                "echo hi"
            }
            """);
        var output = calls(body(call(module, "processV2")).get(4)).get(0);
        assertThat(arg(output, 0).getText()).isEqualTo("$out");
        assertThat(arg(output, 1).getType().getName()).isEqualTo("java.lang.String");
    }

    // -- workflows

    @Test
    void translateWorkflowTakesAndEmits() throws IOException {
        var module = translate("""
            nextflow.enable.types = true

            workflow SUB {
                take:
                ch: Channel<Integer>
                opt: Value<Integer>?

                main:
                def out = ch.map { v -> v * 2 }

                emit:
                result: Channel<Integer> = out
                opt
            }

            workflow {
                main:
                SUB(channel.of(1), null)
            }
            """);
        var takes = hiddenClass(module, "Main.__Takes_SUB");
        assertThat(takes.getFields()).extracting(fn -> fn.getName()).containsExactly("ch", "opt");
        var workflow = call(module, "workflow");
        var body = body(workflow);
        assertThat(calls(body.get(0))).extracting(Expression::getText)
            .containsExactly("this._take_(ch, Main.__Takes_SUB, false)", "this._take_(opt, Main.__Takes_SUB, true)");
        assertThat(calls(body.get(1))).extracting(Expression::getText)
            .containsExactly("this._emit_(result, false)", "this._emit_(opt, true)");
        // an emit with a value is assigned in the main block, then emitted
        var bodyDef = (ConstructorCallExpression) ((ExpressionStatement) body.get(2)).getExpression();
        var main = (BlockStatement) ((ClosureExpression) ((ArgumentListExpression) bodyDef.getArguments()).getExpression(0)).getCode();
        assertThat(main.getStatements()).extracting(Statement::getText).last().isEqualTo("this._emit_(result, false)");
    }

    @Test
    void collectProcessNamesFromTheEntryWorkflow() throws IOException {
        write("sub.nf", """
            process A {
                script:
                'true'
            }

            process UNUSED {
                script:
                'true'
            }

            workflow SUB {
                A()
            }
            """);
        var main = write("main.nf", """
            include { SUB; A as B } from './sub.nf'

            workflow {
                SUB()
                B()
            }
            """);
        var result = compile(main);
        assertThat(result.processNames()).containsExactlyInAnyOrder("SUB:A", "B");
        assertThat(result.modules()).hasSize(1);
    }

    // -- agents

    @Test
    void lowerAgentsLikeProcesses() throws IOException {
        var module = translate("""
            nextflow.enable.types = true

            agent REVIEW {
                input:
                text: String
                a: Path
                b: Path?

                output:
                items: List<String>

                prompt:
                "Review ${text} ${params.style} ${task.ext.mode}"
            }

            agent RAW {
                input:
                record(id: String, seq: Path)

                output:
                summary: String = file('report.txt').text + files('*.log').isEmpty().toString()

                prompt:
                "Summarize ${id}"
            }

            workflow {
                main:
                REVIEW('x', file('a'), null)
            }
            """);
        var review = statements(module).stream()
            .filter(st -> st instanceof ExpressionStatement)
            .map(st -> ((ExpressionStatement) st).getExpression())
            .filter(e -> e instanceof MethodCallExpression mce && "agent".equals(mce.getMethodAsString()))
            .map(e -> (MethodCallExpression) e)
            .toList();
        var body = body(review.get(0));
        // the stagers and unstagers precede the prompt, which stays last
        assertThat(calls(body.get(1))).extracting(c -> closureValue(arg(c, 0)).getText()).containsExactly("a", "b");
        assertThat(calls(body.get(3))).extracting(Expression::getText)
            .containsExactly("this._input_(text, java.lang.String, false)", "this._input_(a, java.nio.file.Path, false)", "this._input_(b, java.nio.file.Path, true)");
        // a parameterized output type is kept in a hidden class
        var output = calls(body.get(4)).get(0);
        assertThat(args(output)).extracting(Expression::getText).containsExactly("items", "Main.__Output_REVIEW", "items");
        assertThat(hiddenClass(module, "Main.__Output_REVIEW").getField("items").getType().toString(false)).isEqualTo("java.util.List<java.lang.String>");
        var prompt = (ConstructorCallExpression) ((ExpressionStatement) body.get(5)).getExpression();
        var refs = ((ListExpression) ((ArgumentListExpression) prompt.getArguments()).getExpression(2)).getExpressions().stream()
            .map(ref -> ((ConstantExpression) ((TupleExpression) ((ConstructorCallExpression) ref).getArguments()).getExpression(0)).getValue())
            .toList();
        assertThat(refs).containsExactlyInAnyOrder("params.style", "task.ext.mode");

        var raw = body(review.get(1));
        assertThat(calls(raw.get(3)).get(0).getText()).contains("nextflow.script.types.Record");
        assertThat(calls(raw.get(2))).extracting(c -> ((ConstantExpression) arg(c, 0)).getValue()).containsExactly("$path0", "$path1");
    }

    @Test
    void doNotLowerEnvOrEvalInAgentOutputs() throws IOException {
        var module = translate("""
            nextflow.enable.types = true

            agent A {
                input:
                q: String

                output:
                stdout()

                prompt:
                "Answer ${q}"
            }

            workflow {
                main:
                A('q')
            }
            """);
        var body = body(call(module, "agent"));
        assertThat(((BlockStatement) body.get(2)).getStatements()).isEmpty();
        var output = calls(body.get(4)).get(0);
        // the inferred type of `stdout()`, before it is rewritten to the answer of the agent
        assertThat(arg(output, 1).getType().getName()).isEqualTo("java.lang.String");
        assertThat(closureValue(arg(output, 2)).getText()).isEqualTo("nextflow.agent.AgentOutputPlan.answer(this.stdout())");
    }

    // -- output block

    @Test
    void rewritePublishStatements() throws IOException {
        var module = translate("""
            nextflow.enable.types = true

            workflow {
                main:
                def ch = channel.of(file('a'))

                publish:
                out = ch
            }

            output {
                out: Channel<Path> {
                    path { v -> v >> 'x/' }
                }
            }
            """);
        assertThat(find(call(module, "output"))).contains("this.publish");
    }

    // -- compiler

    @Test
    void reportReservedNamesAndMixedPublishStatements() throws IOException {
        var errors = compileErrors("""
            process main {
                script:
                'true'
            }

            def run() { 1 }

            workflow {
            }

            output {
                out {
                    path { v -> v >> 'x/'; println(v) }
                }
            }
            """);
        // in the order of the declarations
        assertThat(errors).containsExactly(
            "1:1 `main` is not allowed as a process name because it is reserved for internal use",
            "6:1 `run` is not allowed as a function name because it is reserved for internal use",
            "13:9 Publish statements cannot be mixed with other statements in a dynamic publish path");
    }

    @Test
    void reportClassesThatTheRuntimeDoesNotHave() throws IOException {
        var errors = compileErrors("""
            workflow {
                def y = org.yaml.snakeyaml.Yamlx
                def ok = org.yaml.snakeyaml.Yaml
            }
            """);
        assertThat(errors).containsExactly("2:13 `org` is not defined");
    }

    @Test
    void resolveLibClassesOutsideTheProjectLib(@TempDir Path lib) throws Exception {
        // e.g. a default-package class in a lib/ jar, or in a directory given with `-lib`
        Files.writeString(lib.resolve("Ext.groovy"), "class Ext { static String hi() { 'ext' } }\n");
        // Groovy finds a source by its file name, whatever class it declares
        Files.writeString(lib.resolve("Wrong.groovy"), "package my.pkg\nclass WRONG { static String hi() { 'wrong' } }\n");
        var loader = new groovy.lang.GroovyClassLoader(getClass().getClassLoader());
        loader.addClasspath(lib.toString());
        var main = write("main.nf", """
            workflow {
                println Ext.hi()
                println Wrong.hi()
            }
            """);
        var result = new ScriptCompiler(false, null, loader, dir).compile(main.toFile());
        assertThat(result.main()).isNotNull();
    }

    @Test
    void reportAnalysisErrorsInOrderAndNotTypeErrors() throws IOException {
        var errors = compileErrors("""
            workflow {
                println(y)
                println(x)
            }
            """);
        assertThat(errors).containsExactly("2:13 `y` is not defined", "3:13 `x` is not defined");

        // a type error does not fail the compilation
        var result = compile(write("typed.nf", """
            nextflow.enable.types = true

            workflow {
                main:
                def x: Integer = 'hello'
            }
            """));
        assertThat(result.main()).isNotNull();
    }

    @Test
    void reportCallArityErrorsOfTypedScripts() throws IOException {
        var errors = compileErrors("""
            nextflow.enable.types = true

            workflow W {
                take:
                a: Integer

                main:
                println(a)
            }

            workflow {
                main:
                W()
            }
            """);
        assertThat(errors).containsExactly("13:5 Incorrect number of call arguments, expected 1 but received 0");
    }

    @Test
    void reportSyntaxErrors() throws IOException {
        var errors = compileErrors("""
            workflow {
                println(
            }
            """);
        assertThat(errors).isNotEmpty();
    }

    @Test
    void compileATextScript() throws IOException {
        var result = new ScriptCompiler(false, null, getClass().getClassLoader(), dir).compile("println 'hello'");
        assertThat(result.main().getSimpleName()).isEqualTo("Main");
    }

}
