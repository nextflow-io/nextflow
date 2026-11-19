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

package nextflow.config.parser.v2;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import nextflow.config.ConfigClosurePlaceholder;
import nextflow.lang.analysis.ConfigAnalysis;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.resolve.FileSourceLoader;
import nextflow.lang.types.Stdlib;
import org.codehaus.groovy.ast.ClassHelper;
import org.codehaus.groovy.ast.ClassNode;
import org.codehaus.groovy.ast.ModuleNode;
import org.codehaus.groovy.ast.expr.ArgumentListExpression;
import org.codehaus.groovy.ast.expr.BinaryExpression;
import org.codehaus.groovy.ast.expr.BooleanExpression;
import org.codehaus.groovy.ast.expr.CastExpression;
import org.codehaus.groovy.ast.expr.ClassExpression;
import org.codehaus.groovy.ast.expr.ClosureExpression;
import org.codehaus.groovy.ast.expr.ConstantExpression;
import org.codehaus.groovy.ast.expr.ConstructorCallExpression;
import org.codehaus.groovy.ast.expr.Expression;
import org.codehaus.groovy.ast.expr.GStringExpression;
import org.codehaus.groovy.ast.expr.ListExpression;
import org.codehaus.groovy.ast.expr.MapExpression;
import org.codehaus.groovy.ast.expr.MethodCallExpression;
import org.codehaus.groovy.ast.expr.NotExpression;
import org.codehaus.groovy.ast.expr.PropertyExpression;
import org.codehaus.groovy.ast.expr.VariableExpression;
import org.codehaus.groovy.ast.stmt.BlockStatement;
import org.codehaus.groovy.ast.stmt.ExpressionStatement;
import org.codehaus.groovy.ast.stmt.Statement;
import org.codehaus.groovy.ast.stmt.TryCatchStatement;
import org.codehaus.groovy.control.CompilationFailedException;
import org.codehaus.groovy.control.SourceUnit;
import org.codehaus.groovy.syntax.Types;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.assertj.core.api.Assertions.assertThat;
import static org.assertj.core.api.Assertions.tuple;

/**
 * Specifies the Groovy AST built by {@link ConfigTranslator}, and the errors
 * that {@link ConfigCompiler} reports.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class ConfigTranslatorTest {

    private static ClassNode resolveClass(String name) {
        try {
            return ClassHelper.make(Class.forName(name));
        }
        catch( ClassNotFoundException e ) {
            return null;
        }
    }

    private static List<Statement> translate(String text) {
        return translate(text, false, false);
    }

    /**
     * Translate a config file without errors, and return the statements
     * of the script (without the leading empty statement).
     */
    private static List<Statement> translate(String text, boolean stripSecrets, boolean renderClosureAsString) {
        var analysis = new ConfigAnalysis(Stdlib.standard(), new FileSourceLoader());
        var config = analysis.add(null, text);
        assertThat(config.parse().diagnostics()).filteredOn(Diagnostic::isError).isEmpty();
        analysis.analyze();
        assertThat(analysis.analysisDiagnostics(config)).filteredOn(Diagnostic::isError).isEmpty();
        var module = new ModuleNode((SourceUnit) null);
        new ConfigTranslator(config, analysis.resolution(config), ConfigTranslatorTest::resolveClass, stripSecrets, renderClosureAsString).translate(module);
        var statements = module.getStatementBlock().getStatements();
        return statements.subList(1, statements.size());
    }

    private static MethodCallExpression call(Statement stmt) {
        return (MethodCallExpression) ((ExpressionStatement) stmt).getExpression();
    }

    private static List<Expression> args(MethodCallExpression call) {
        return ((ArgumentListExpression) call.getArguments()).getExpressions();
    }

    /** The value of the assignment of each setting, in order. */
    private static List<Expression> values(List<Statement> stmts) {
        return stmts.stream().map(stmt -> args(call(stmt)).get(1)).toList();
    }

    private static Expression value(String text) {
        return values(translate(text)).get(0);
    }

    private static List<Statement> body(Expression closure) {
        return ((BlockStatement) ((ClosureExpression) closure).getCode()).getStatements();
    }

    private static Expression expression(Statement stmt) {
        return ((ExpressionStatement) stmt).getExpression();
    }

    @Test
    void translateConfigStatements() {
        var stmts = translate("""
            includeConfig 'base.config'
            process.cpus = 2
            process {
                withLabel: big { memory = 64.GB }
            }
            'my-scope'.x = 1
            plugins {
                id 'nf-schema@2.5.1'
            }
            """);
        assertThat(stmts).hasSize(5);

        var include = call(stmts.get(0));
        assertThat(include.getMethodAsString()).isEqualTo("includeConfig");
        assertThat(include.isImplicitThis()).isTrue();
        assertThat(((ConstantExpression) args(include).get(0)).getValue()).isEqualTo("base.config");

        var assign = call(stmts.get(1));
        assertThat(assign.getMethodAsString()).isEqualTo("assign");
        assertThat(((ListExpression) args(assign).get(0)).getExpressions())
            .extracting(e -> ((ConstantExpression) e).getValue())
            .containsExactly("process", "cpus");
        assertThat(((ConstantExpression) args(assign).get(1)).getValue()).isEqualTo(2);

        var block = call(stmts.get(2));
        assertThat(block.getMethodAsString()).isEqualTo("block");
        assertThat(((ConstantExpression) args(block).get(0)).getValue()).isEqualTo("process");
        var selector = call(body(args(block).get(1)).get(0));
        assertThat(selector.getMethodAsString()).isEqualTo("withLabel");
        assertThat(((ConstantExpression) args(selector).get(0)).getValue()).isEqualTo("big");
        // a block closure has no parameters
        assertThat(((ClosureExpression) args(selector).get(1)).getParameters()).isNull();

        var quoted = call(stmts.get(3));
        assertThat(((ListExpression) args(quoted).get(0)).getExpressions())
            .extracting(e -> ((ConstantExpression) e).getValue())
            .containsExactly("my-scope", "x");

        var plugins = call(stmts.get(4));
        assertThat(((ConstantExpression) args(plugins).get(0)).getValue()).isEqualTo("plugins");
        var id = call(body(args(plugins).get(1)).get(0));
        assertThat(id.getMethodAsString()).isEqualTo("id");
        assertThat(id.getLineNumber()).isEqualTo(8);
        assertThat(id.getColumnNumber()).isEqualTo(5);
    }

    @Test
    void dropPluginsBlockInScope() {
        var stmts = translate("""
            profiles {
                test {
                    plugins { id 'nf-test' }
                    params.x = 1
                }
            }
            """);
        var profiles = call(stmts.get(0));
        var test = call(body(args(profiles).get(1)).get(0));
        assertThat(body(args(test).get(1)))
            .extracting(stmt -> call(stmt).getMethodAsString())
            .containsExactly("assign");
    }

    @Test
    void translateClosures() {
        var values = values(translate("""
            process.ext.args = { "--prefix ${task.cpus}" }
            process.cpus = { x ->
                x * 2
            }
            process.memory = { -> 1.GB }
            """));
        // an implicit `it` parameter, with or without `->`
        assertThat(((ClosureExpression) values.get(0)).getParameters()).isEmpty();
        assertThat(((ClosureExpression) values.get(2)).getParameters()).isEmpty();

        var cpus = (ClosureExpression) values.get(1);
        assertThat(cpus.getParameters()).extracting(p -> p.getName()).containsExactly("x");
        assertThat(cpus.getLineNumber()).isEqualTo(2);
        assertThat(cpus.getColumnNumber()).isEqualTo(16);
        assertThat(cpus.getLastLineNumber()).isEqualTo(4);
        assertThat(cpus.getLastColumnNumber()).isEqualTo(2);
        // the block spans the statements and the newline before the closing brace
        var block = cpus.getCode();
        assertThat(block.getLineNumber()).isEqualTo(3);
        assertThat(block.getLastLineNumber()).isEqualTo(4);
        assertThat(block.getLastColumnNumber()).isEqualTo(1);
    }

    @Test
    void translateLiterals() {
        var values = values(translate("""
            a = 0x1F
            b = 017
            c = 0b101
            d = 1_000
            e = 10L
            f = 1.5
            g = .5
            h = 1e3
            i = 'a\\tb'
            j = null
            """));
        assertThat(values)
            .extracting(e -> ((ConstantExpression) e).getValue())
            .containsExactly(31, 15, 5, 1000, 10L, new java.math.BigDecimal("1.5"), new java.math.BigDecimal(".5"), new java.math.BigDecimal("1e3"), "a\tb", null);
        // a number keeps its primitive type
        assertThat(values.get(0).getType()).isEqualTo(ClassHelper.int_TYPE);
    }

    @Test
    void translateOperators() {
        var values = values(translate("""
            a = 8 >>> 1
            b = { x -> x >>>= 1 }
            c = ({ 'extra.config' }())
            """));
        assertThat(((BinaryExpression) values.get(0)).getOperation().getType()).isEqualTo(Types.RIGHT_SHIFT_UNSIGNED);
        var b = (BinaryExpression) expression(body(values.get(1)).get(0));
        assertThat(b.getOperation().getType()).isEqualTo(Types.RIGHT_SHIFT_UNSIGNED_EQUAL);
        var c = (MethodCallExpression) values.get(2);
        assertThat(c.getMethodAsString()).isEqualTo("call");
        assertThat(c.getObjectExpression()).isInstanceOf(ClosureExpression.class);
        assertThat(c.isImplicitThis()).isFalse();
    }

    @Test
    void compareWithLangHelpers() {
        var values = values(translate("""
            a = 1 == 2
            b = (1 != 2)
            c = 1 < 2
            d = 1 <= 2
            e = 1 > 2
            f = 1 >= 2
            g = 1 <=> 2
            """));
        assertThat(values.subList(0, 6)).allSatisfy(e -> {
            var call = comparison(e);
            assertThat(((ClassExpression) call.getObjectExpression()).getType().getName()).isEqualTo("nextflow.util.LangHelpers");
            // as with the former AST transformation, the call has no position
            assertThat(call.getLineNumber()).isEqualTo(-1);
        });
        assertThat(values.subList(0, 6))
            .extracting(e -> comparison(e).getMethodAsString())
            .containsExactly("compareEqual", "compareEqual", "compareLessThan", "compareLessThanEqual", "compareGreaterThan", "compareGreaterThanEqual");
        assertThat(values.get(1)).isInstanceOf(NotExpression.class);
        assertThat(values.get(6)).isInstanceOf(BinaryExpression.class);
    }

    private static MethodCallExpression comparison(Expression e) {
        if( e instanceof NotExpression ne )
            return (MethodCallExpression) ((BooleanExpression) ne.getExpression()).getExpression();
        return (MethodCallExpression) e;
    }

    @Test
    void convertGStringsToString() {
        var values = values(translate("""
            a = "x${1}y"
            b = "${ "${1}" }"
            c = "${ [1].collect { "v$it" } }"
            """));
        var a = (MethodCallExpression) values.get(0);
        assertThat(a.getMethodAsString()).isEqualTo("toString");
        var gstring = (GStringExpression) a.getObjectExpression();
        assertThat(gstring.getLineNumber()).isEqualTo(1);
        assertThat(gstring.getColumnNumber()).isEqualTo(5);
        assertThat(gstring.getStrings()).extracting(ConstantExpression::getValue).containsExactly("x", "y");

        // a GString inside another one is converted with the outer one
        var b = (GStringExpression) ((MethodCallExpression) values.get(1)).getObjectExpression();
        assertThat(b.getValues().get(0)).isInstanceOf(GStringExpression.class);
        var c = (GStringExpression) ((MethodCallExpression) values.get(2)).getObjectExpression();
        var collect = (MethodCallExpression) c.getValues().get(0);
        var closure = (ClosureExpression) args(collect).get(0);
        assertThat(expression(body(closure).get(0))).isInstanceOf(GStringExpression.class);
    }

    @Test
    void positionRewrittenExpressionsLikeBefore() {
        var values = values(translate("""
            a = ("${1}")
            b = (1 == 2).toString()
            """));
        // the parentheses position the GString, not the conversion
        var a = (MethodCallExpression) values.get(0);
        assertThat(a.getLineNumber()).isEqualTo(-1);
        assertThat(a.getObjectExpression().getColumnNumber()).isEqualTo(5);
        assertThat(a.getObjectExpression().getLastColumnNumber()).isEqualTo(13);
        var b = (MethodCallExpression) values.get(1);
        assertThat(b.getObjectExpression().getLineNumber()).isEqualTo(-1);
        assertThat(b.getColumnNumber()).isEqualTo(5);
    }

    @Test
    void stripSecrets() {
        var text = """
            params.a = secrets.FOO
            params.b = "${secrets.BAR}"
            params.c = secrets.FOO.trim()
            params.d = secrets.trim()
            includeConfig secrets.INCLUDE
            """;
        var stmts = translate(text, true, false);
        var values = values(stmts.subList(0, 4));
        assertThat(((ConstantExpression) values.get(0)).getValue()).isEqualTo("secrets.FOO");
        var b = (GStringExpression) ((MethodCallExpression) values.get(1)).getObjectExpression();
        assertThat(((ConstantExpression) b.getValues().get(0)).getValue()).isEqualTo("secrets.BAR");
        var c = (MethodCallExpression) values.get(2);
        assertThat(((ConstantExpression) c.getObjectExpression()).getValue()).isEqualTo("secrets.FOO");
        var d = (MethodCallExpression) values.get(3);
        assertThat(d.getObjectExpression()).isInstanceOf(VariableExpression.class);
        // a config include needs the value
        assertThat(args(call(stmts.get(4))).get(0)).isInstanceOf(PropertyExpression.class);

        assertThat(values(translate(text, false, false).subList(0, 1)).get(0)).isInstanceOf(PropertyExpression.class);
    }

    @Test
    void renderClosuresAsString() {
        var stmts = translate("""
            process.ext.args = { "--a ${task.cpus}" }
            process.ext.when = ({ it > 1 })
            process.publishDir = [path: { "out/${task.process}" }, mode: 'copy']
            process.foo = [1, [{ x ->
                x
            }]]
            """.replace("\n", "\r\n"), false, true);
        var values = values(stmts);
        assertThat(placeholder(values.get(0))).isEqualTo(new ConfigClosurePlaceholder("{ \"--a ${task.cpus}\" }"));
        assertThat(placeholder(values.get(1))).isEqualTo(new ConfigClosurePlaceholder("({ it > 1 })"));
        var map = (MapExpression) values.get(2);
        assertThat(placeholder(map.getMapEntryExpressions().get(0).getValueExpression())).isEqualTo(new ConfigClosurePlaceholder("{ \"out/${task.process}\" }"));
        var list = (ListExpression) ((ListExpression) values.get(3)).getExpression(1);
        assertThat(placeholder(list.getExpression(0))).isEqualTo(new ConfigClosurePlaceholder("{ x ->\n    x\n}"));
    }

    private static ConfigClosurePlaceholder placeholder(Expression e) {
        var ctor = (ConstructorCallExpression) e;
        assertThat(ctor.getType().getName()).isEqualTo(ConfigClosurePlaceholder.class.getName());
        var text = (String) ((ConstantExpression) ((ArgumentListExpression) ctor.getArguments()).getExpression(0)).getValue();
        return new ConfigClosurePlaceholder(text);
    }

    @Test
    void resolveClassNames() {
        var values = values(translate("""
            a = System.getenv('HOME')
            b = '1' as Long
            c = Duration.of('1h')
            d = new java.util.Date()
            e = 1 as nextflow.util.MemoryUnit
            f = groovy.json.JsonOutput.toJson(1)
            g = Bag
            """));
        var a = (ClassExpression) ((MethodCallExpression) values.get(0)).getObjectExpression();
        assertThat(a.getType().getName()).isEqualTo("java.lang.System");
        assertThat(a.getColumnNumber()).isEqualTo(5);
        // as written, not the standard type (Integer)
        var b = (CastExpression) values.get(1);
        assertThat(b.getType().getName()).isEqualTo("java.lang.Long");
        assertThat(b.getType().getColumnNumber()).isEqualTo(12);
        // the runtime class of a stdlib declaration
        var c = (ClassExpression) ((MethodCallExpression) values.get(2)).getObjectExpression();
        assertThat(c.getType().getName()).isEqualTo("nextflow.util.Duration");
        assertThat(((ConstructorCallExpression) values.get(3)).getType().getName()).isEqualTo("java.util.Date");
        assertThat(((CastExpression) values.get(4)).getType().getName()).isEqualTo("nextflow.util.MemoryUnit");
        var f = (ClassExpression) ((MethodCallExpression) values.get(5)).getObjectExpression();
        assertThat(f.getType().getName()).isEqualTo("groovy.json.JsonOutput");
        assertThat(((ClassExpression) values.get(6)).getType().getName()).isEqualTo("nextflow.script.types.Bag");
    }

    @Test
    void translateUnknownQualifiedNameAsProperties() {
        // a process input in a dynamic setting, not a class
        var value = value("""
            process.ext.args = { meta.id.Foo }
            """);
        var property = (PropertyExpression) expression(body(value).get(0));
        assertThat(property.getPropertyAsString()).isEqualTo("Foo");
        assertThat(((PropertyExpression) property.getObjectExpression()).getObjectExpression()).isInstanceOf(VariableExpression.class);
    }

    @Test
    void catchExceptionWithoutType() {
        var value = value("""
            params.x = {
                try { 1 }
                catch( e ) { 2 }
            }
            """);
        var stmt = (TryCatchStatement) body(value).get(0);
        assertThat(stmt.getCatchStatement(0).getVariable().getType().getName()).isEqualTo("java.lang.Exception");
    }

    /// ERRORS

    private static List<org.assertj.core.groups.Tuple> errors(String text) throws IOException {
        return errors(text, null);
    }

    /**
     * The errors of compiling a config file, as (line, column, message).
     */
    private static List<org.assertj.core.groups.Tuple> errors(String text, Path path) throws IOException {
        var compiler = new ConfigCompiler(false, false);
        try {
            compiler.compile(text, path);
            return List.of();
        }
        catch( CompilationFailedException e ) {
            return compiler.getErrors().stream()
                .map(m -> tuple(m.getCause().getLine(), m.getCause().getStartColumn(), m.getCause().getOriginalMessage()))
                .toList();
        }
    }

    @Test
    void compileConfig() throws IOException {
        var compiler = new ConfigCompiler(false, false);
        var script = compiler.compile("process.cpus = 2", null);
        assertThat(script).isInstanceOf(ConfigDsl.class);
    }

    @Test
    void reportSyntaxErrors() throws IOException {
        assertThat(errors("""
            process {
                cpus = 4
                memory 8.GB
            }
            """)).containsExactly(
            tuple(3, 5, "expected a config setting, found identifier 'memory' -- a setting is written 'name = value'"));

        assertThat(errors("""
            def x = 1
            process.cpus = 2
            if( true ) { process.cpus = 4 }
            """)).containsExactly(
            tuple(1, 1, "expected a config setting, found 'def' -- config files have no variables or statements; use a closure for a dynamic setting"),
            tuple(3, 1, "expected a config setting, found 'if' -- config files have no variables or statements; use a closure for a dynamic setting"));

        assertThat(errors("""
            process {
                withName: 'FOO' {
                    ext.args = '--foo'
            }
            """)).containsExactly(
            tuple(1, 9, "unclosed '{' -- add the missing '}'"));

        assertThat(errors("""
            process.ext.args = { class }
            """)).containsExactly(
            tuple(1, 22, "'class' cannot be used as a name -- Nextflow reserves the keywords of Groovy: use another name"));

        assertThat(errors("a = " + "[".repeat(10_000) + "]".repeat(10_000))).containsExactly(
            tuple(1, 505, "the code is nested too deeply -- the maximum depth of nested expressions and blocks is 500"));
    }

    @Test
    void reportAnalysisErrors() throws IOException {
        assertThat(errors("""
            params.x = foo
            params.y = { FOO_BAR }
            process.cpus = { bar }
            params.z = { -> baz() }
            """)).containsExactly(
            tuple(4, 17, "`baz` is not defined"),
            tuple(1, 12, "`foo` is not defined"),
            tuple(2, 14, "`FOO_BAR` is not defined (hint: use `env('...')` to access environment variable)"));
    }

    @Test
    void checkIncludes(@TempDir Path dir) throws IOException {
        Files.writeString(dir.resolve("base.config"), "params.x = 1");
        var path = dir.resolve("nextflow.config");
        var text = """
            includeConfig 'base.config'
            includeConfig 'missing.config'
            includeConfig 'http://example.com/remote.config'
            """;
        assertThat(errors(text, path)).containsExactly(
            tuple(2, 1, "Invalid include source: '" + dir.resolve("missing.config") + "'"));
        // a config text without a file cannot resolve its includes
        assertThat(errors(text)).isEmpty();
    }

    @Test
    void fileNameIsNotAClass(@TempDir Path dir) throws IOException {
        // the runtime gives the script class a generated name
        assertThat(errors("params.v = nextflow.version", dir.resolve("nextflow.config"))).containsExactly(
            tuple(1, 12, "`nextflow` is not defined"));
    }

    @Test
    void reportClassesThatTheRuntimeDoesNotHave() throws IOException {
        // a qualified name is a class only if the runtime has it, as in lint
        assertThat(errors("""
            params.a = nextflow.util.Duration.of('1h')
            params.b = nextflow.util.Duraton.of('1h')
            params.c = 1 as foo.bar.Baz
            process.ext.args = { meta.id.Foo }
            """)).containsExactly(
            tuple(3, 12, "`foo.bar.Baz` is not defined"),
            tuple(2, 12, "`nextflow` is not defined"));
    }
}
