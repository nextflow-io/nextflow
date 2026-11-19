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
package nextflow.lang.types.check;

import java.io.IOException;
import java.nio.file.Path;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import nextflow.lang.analysis.ScriptAnalysis;
import nextflow.lang.ast.Block;
import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.Stmt;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.parse.Parser;
import nextflow.lang.resolve.LibIndex;
import nextflow.lang.resolve.Module;
import nextflow.lang.resolve.SourceLoader;
import nextflow.lang.resolve.Symbol;
import nextflow.lang.source.SourceFile;
import nextflow.lang.types.Assignability;
import nextflow.lang.types.Stdlib;
import nextflow.lang.types.Type;
import org.assertj.core.groups.Tuple;

import static org.assertj.core.api.Assertions.assertThat;

/**
 * Helpers to analyze and type-check in-memory scripts with static typing
 * enabled.
 *
 * <p>A script without the feature flag gets it, as the first line. A script
 * of statements only (a code snippet) is also wrapped in an entry workflow,
 * since a snippet cannot have a feature flag. Reported lines are those of the
 * script as given.
 */
final class TypeCheckingTestUtils {

    private TypeCheckingTestUtils() {}

    static final Path ROOT = Path.of("/nf-test").toAbsolutePath();

    static final Stdlib STDLIB = Stdlib.standard();

    /**
     * An error as lint reports it, with the line of the script as given. A
     * soft error is reported as a warning.
     */
    record Error(int line, int column, String message, boolean soft) {}

    /** A checked script. */
    record Checked(ScriptAnalysis analysis, Module module, int offset) {

        List<Error> errors() {
            return errors(module);
        }

        /**
         * The errors of a module, including the soft type errors, sorted by
         * position.
         */
        List<Error> errors(Module m) {
            var offset = m == module ? this.offset : 0;
            return analysis.diagnostics(m).stream()
                .filter(d -> d.isError() || isSoftError(d))
                .sorted(Comparator.comparingInt((Diagnostic d) -> d.source().line(d.span().start())).thenComparingInt(d -> d.source().column(d.span().start())))
                .map(d -> new Error(d.source().line(d.span().start()) - offset, d.source().column(d.span().start()), message(d), !d.isError()))
                .toList();
        }

        Type typeOf(Expr expr) {
            return analysis.typeOf(module, expr);
        }

        /** The type of a declared or assigned variable. */
        Type typeOf(Param param) {
            var typing = analysis.typing(module);
            var result = typing != null ? typing.types().get(param) : null;
            if( result != null )
                return result;
            var symbol = analysis.resolution(module).decls().get(param);
            if( param.type() != null )
                return analysis.resolution(module).typeRefs().get(param.type());
            return symbol != null ? Type.UNKNOWN : null;
        }

        /** The last statement of the entry workflow. */
        Stmt lastStatement() {
            Block body = null;
            for( var decl : module.root().decls() ) {
                if( decl instanceof Decl.UnnamedWorkflow w )
                    body = w.main().body();
                else if( decl instanceof Decl.Snippet s && body == null )
                    body = s.body();
            }
            assertThat(body).isNotNull();
            var stmts = body.stmts();
            return stmts.get(stmts.size() - 1);
        }

        /** The expression of the last statement of the entry workflow. */
        Expr lastExpression() {
            var stmt = lastStatement();
            assertThat(stmt).isInstanceOf(Stmt.ExprStmt.class);
            return ((Stmt.ExprStmt) stmt).expr();
        }

        Symbol refOf(nextflow.lang.ast.Node node) {
            return analysis.resolution(module).refs().get(node);
        }
    }

    static boolean isSoftError(Diagnostic d) {
        return d.code() == ErrorCode.W0301 || d.code() == ErrorCode.W0302;
    }

    static String message(Diagnostic d) {
        return d.hint() != null ? d.message() + " -- " + d.hint() : d.message();
    }

    /**
     * Analyze and type-check an in-memory script named main.nf, with static
     * typing enabled.
     */
    static Checked parse(String contents) {
        return parse(contents, Map.of());
    }

    /**
     * Analyze and type-check an in-memory script named main.nf, with other
     * in-memory scripts that it can include (given as is).
     */
    static Checked parse(String contents, Map<String,String> others) {
        return parse(contents, others, true);
    }

    /**
     * Analyze an in-memory script named main.nf as is, without enabling
     * static typing, so that it is not type-checked (the types of its
     * expressions are computed on demand).
     */
    static Checked parseUntyped(String contents) {
        return parse(contents, Map.of(), false);
    }

    private static Checked parse(String contents, Map<String,String> others, boolean typed) {
        var offset = 0;
        var text = contents;
        if( typed && !text.contains("nextflow.enable.types") ) {
            if( isSnippet(text) ) {
                text = "nextflow.enable.types = true\nworkflow {\n" + text + "\n}\n";
                offset = 2;
            }
            else {
                text = "nextflow.enable.types = true\n" + text;
                offset = 1;
            }
        }
        var files = new HashMap<Path,String>();
        files.put(ROOT.resolve("main.nf"), text);
        others.forEach((name, source) -> files.put(ROOT.resolve(name), source));
        var analysis = new ScriptAnalysis(STDLIB, new MemoryLoader(files), ROOT, LibIndex.EMPTY);
        var module = analysis.add(ROOT.resolve("main.nf"));
        analysis.analyze();
        return new Checked(analysis, module, offset);
    }

    private static boolean isSnippet(String text) {
        var result = Parser.parseScript(new SourceFile("main.nf", text));
        var decls = result.root().decls();
        return !decls.isEmpty() && decls.stream().allMatch(d -> d instanceof Decl.Snippet);
    }

    static List<Error> getErrors(String contents) {
        return parse(contents).errors();
    }

    static List<String> check(String contents) {
        return getErrors(contents).stream().map(Error::message).toList();
    }

    /**
     * The type of the last statement of the entry workflow of a script that
     * type-checks without errors: the type of its expression, or of the
     * variable that it declares or assigns.
     */
    static Type type(String contents) {
        var checked = parse(contents);
        assertThat(checked.errors()).isEmpty();
        return typeOfLast(checked);
    }

    static Type typeOfLast(Checked checked) {
        var stmt = checked.lastStatement();
        // TODO(java21): pattern switch
        if( stmt instanceof Stmt.ExprStmt es )
            return checked.typeOf(es.expr());
        if( stmt instanceof Stmt.VarDecl vd )
            return checked.typeOf(vd.names().get(0));
        if( stmt instanceof Stmt.Assign a )
            return checked.typeOf(a.target());
        throw new AssertionError("unexpected statement: " + stmt);
    }

    /** The display name of the type of the last statement, see {@link #type}. */
    static String typeOf(String contents) {
        return Assignability.getName(type(contents));
    }

    /**
     * The type of a class, as the type checker uses it (normalized), with its
     * own type parameters as type arguments (e.g. {@code List<E>}).
     */
    static Type typeOf(Class<?> c) {
        var result = STDLIB.typeOf(c);
        if( result instanceof Type.ClassType ct && ct.isRaw() )
            return ct.decl().asType();
        return result;
    }

    static void assertType(Type actual, Class<?> expected) {
        var type = typeOf(expected);
        assertThat(Assignability.isEqual(actual, type))
            .withFailMessage("Expected type %s but was %s", Assignability.getName(type), Assignability.getName(actual))
            .isTrue();
    }

    static void assertErrors(List<Error> errors, Tuple... expected) {
        assertThat(errors)
            .extracting(Error::line, Error::column, Error::message)
            .containsExactly(expected);
    }

    static Map<String,Type> fields(Type type) {
        return Assignability.fields(type);
    }

    private record MemoryLoader(Map<Path,String> files) implements SourceLoader {
        @Override
        public String read(Path path) throws IOException {
            return files.get(path);
        }
    }
}
