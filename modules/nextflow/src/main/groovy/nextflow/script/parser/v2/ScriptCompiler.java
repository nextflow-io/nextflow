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

import java.io.File;
import java.io.IOException;
import java.io.Reader;
import java.net.URI;
import java.nio.charset.Charset;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.CodeSource;
import java.util.ArrayList;
import java.util.Collection;
import java.util.Collections;
import java.util.Comparator;
import java.util.HashMap;
import java.util.IdentityHashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import groovy.lang.GroovyClassLoader;
import com.google.common.hash.Hashing;
import nextflow.lang.analysis.ScriptAnalysis;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.Severity;
import nextflow.lang.resolve.FileSourceLoader;
import nextflow.lang.resolve.LibIndex;
import nextflow.lang.resolve.Module;
import nextflow.lang.types.Stdlib;
import org.codehaus.groovy.GroovyBugError;
import org.codehaus.groovy.ast.ClassNode;
import org.codehaus.groovy.ast.CompileUnit;
import org.codehaus.groovy.ast.ModuleNode;
import org.codehaus.groovy.control.ClassNodeResolver;
import org.codehaus.groovy.control.CompilationUnit;
import org.codehaus.groovy.control.CompilerConfiguration;
import org.codehaus.groovy.control.ErrorCollector;
import org.codehaus.groovy.control.MultipleCompilationErrorsException;
import org.codehaus.groovy.control.ParserPlugin;
import org.codehaus.groovy.control.ParserPluginFactory;
import org.codehaus.groovy.control.Phases;
import org.codehaus.groovy.control.SourceUnit;
import org.codehaus.groovy.control.io.FileReaderSource;
import org.codehaus.groovy.control.io.ReaderSource;
import org.codehaus.groovy.control.io.StringReaderSource;
import org.codehaus.groovy.control.messages.SyntaxErrorMessage;
import org.codehaus.groovy.syntax.Reduction;
import org.codehaus.groovy.syntax.SyntaxException;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

/**
 * Compile a Nextflow script into a Groovy class.
 *
 * <p>The script and the scripts that it includes are parsed and analyzed
 * with nf-lang ({@link ScriptAnalysis}), as lint does, and translated into
 * Groovy ASTs ({@link ScriptTranslator}), which Groovy compiles from the
 * conversion phase onwards. Errors fail the compilation; type errors are
 * only logged.
 *
 * @see groovy.lang.GroovyShell::parse()
 * @see groovy.lang.GroovyClassLoader::doParseClass()
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class ScriptCompiler {

    private static final Logger log = LoggerFactory.getLogger(ScriptCompiler.class);

    private static final String DEFAULT_CODE_BASE = "/groovy/shell";
    private static final String MAIN_CLASS_NAME = "Main";
    private static final String BASE_CLASS_NAME = "nextflow.script.BaseScript";

    // the path of a script without a file, which only resolves absolute includes
    private static final Path TEXT_PATH = Path.of(DEFAULT_CODE_BASE, MAIN_CLASS_NAME + ".nf");

    private final CompilerConfiguration config;
    private final GroovyClassLoader loader;
    private final Path projectDir;

    private ScriptCompilationUnit unit;

    private List<SourceUnit> sources;

    public ScriptCompiler(boolean debug, Path targetDirectory, ClassLoader parent, Path projectDir) {
        this(getConfig(debug, targetDirectory), parent, projectDir);
    }

    public ScriptCompiler(CompilerConfiguration config, ClassLoader parent, Path projectDir) {
        this.config = config;
        this.loader = new GroovyClassLoader(parent, config);
        this.projectDir = projectDir;
    }

    public static CompilerConfiguration getConfig(boolean debug, Path targetDirectory) {
        var config = new CompilerConfiguration();
        config.setScriptBaseClass(BASE_CLASS_NAME);
        config.setPluginFactory(new ParserPluginFactory() {
            @Override
            public ParserPlugin createParserPlugin() {
                return new ScriptParserPlugin();
            }
        });
        config.setDebug(debug);
        if( targetDirectory != null )
            config.setTargetDirectory(targetDirectory.toFile());
        return config;
    }

    public CompileResult compile(String scriptText) throws IOException {
        return compile0(scriptText, null);
    }

    public CompileResult compile(File file) throws IOException {
        return compile0(Files.readString(file.toPath(), Charset.forName(config.getSourceEncoding())), file);
    }

    public Collection<SourceUnit> getSources() {
        return sources;
    }

    public List<SyntaxErrorMessage> getErrors() {
        if( unit == null )
            return null;
        var errors = unit.getErrorCollector().getErrors();
        if( errors == null )
            return List.of();
        return errors
            .stream()
            .map(e -> e instanceof SyntaxErrorMessage sem ? sem : null)
            .filter(sem -> sem != null)
            .toList();
    }

    private CompileResult compile0(String text, File file) throws IOException {
        unit = new ScriptCompilationUnit(config, loader);
        sources = new ArrayList<>();

        // parse and analyze the main script and the included modules
        // (a qualified name is a class only if the runtime has it, incl. lib/)
        var analysis = new ScriptAnalysis(Stdlib.standard(), new FileSourceLoader(), projectDir, LibIndex.of(projectDir), unit::loadClass, true);
        var mainModule = analysis.add(file != null ? file.toPath() : TEXT_PATH, text);
        var main = file != null
            ? unit.createSourceUnit(MAIN_CLASS_NAME, file)
            : unit.createSourceUnit(MAIN_CLASS_NAME, text);
        var moduleSources = new LinkedHashMap<Module,ScriptSourceUnit>();
        moduleSources.put(mainModule, main);
        sources.add(main);
        for( var module : analysis.modules() ) {
            if( module == mainModule )
                continue;
            var su = unit.createSourceUnit(module.uri());
            moduleSources.put(module, su);
            sources.add(su);
        }

        reportParseErrors(mainModule, main);
        failIfErrors();
        moduleSources.forEach((module, su) -> {
            if( module != mainModule )
                reportParseErrors(module, su);
        });
        failIfErrors();

        analysis.analyze();
        moduleSources.forEach((module, su) -> reportAnalysisErrors(analysis, module, su));
        failIfErrors();
        reportTypeErrors(analysis, moduleSources);

        // translate each script to Groovy
        var program = new ScriptTranslator.Program(analysis, unit::resolveClass);
        var translators = new ArrayList<ScriptTranslator>();
        moduleSources.forEach((module, su) -> translators.add(program.add(module, su)));
        program.declareTypes();
        for( var translator : translators ) {
            translator.translate();
            ((ScriptSourceUnit) translator.sourceUnit()).module = translator.moduleNode();
        }
        failIfErrors();

        // compile the Groovy ASTs
        var collector = new ScriptClassLoader(loader).createCollector(unit, main);
        for( var su : sources )
            unit.addSource(su);
        unit.setClassgenCallback(collector);
        unit.compile(Phases.CLASS_GENERATION);

        // collect script classes
        var classes = (List<Class>) collector.getLoadedClasses().stream()
            .map((o) ->
                o instanceof Class c && BASE_CLASS_NAME.equals(c.getSuperclass().getName())
                    ? c
                    : null
            )
            .filter(c -> c != null)
            .toList();

        // extract main script class
        var mainClass = classes.stream()
            .filter((c) -> MAIN_CLASS_NAME.equals(c.getSimpleName()))
            .findFirst()
            .get();

        var modules = collectModules(sources.subList(1, sources.size()), classes);
        var names = new ProcessNameResolver(analysis).resolve(mainModule);
        return new CompileResult(mainClass, modules, names.processes(), names.agents());
    }

    private void failIfErrors() {
        if( unit.getErrorCollector().hasErrors() )
            throw new MultipleCompilationErrorsException(unit.getErrorCollector());
    }

    /**
     * Report the errors of the parser: only the syntax errors if the script
     * is not well-formed.
     */
    private static void reportParseErrors(Module module, SourceUnit su) {
        var parse = module.parse();
        for( var d : parse.diagnostics() ) {
            if( d.isError() && (parse.wellFormed() || parse.isSyntaxError(d)) )
                addError(su, d);
        }
    }

    /**
     * Report the errors of the analysis, except the type errors, in the
     * order of their position. The call arity of a typed module is checked
     * as well.
     */
    private static void reportAnalysisErrors(ScriptAnalysis analysis, Module module, SourceUnit su) {
        var typeErrors = typeDiagnostics(analysis, module);
        var errors = new ArrayList<Diagnostic>();
        for( var d : analysis.analysisDiagnostics(module) ) {
            if( d.isError() && !typeErrors.contains(d) )
                errors.add(d);
        }
        if( errors.isEmpty() && module.root().typed() )
            errors.addAll(analysis.callArity(module));
        errors.sort(Comparator.comparingInt(d -> d.span().start()));
        for( var d : errors )
            addError(su, d);
    }

    private static Set<Diagnostic> typeDiagnostics(ScriptAnalysis analysis, Module module) {
        var typing = analysis.typing(module);
        var result = Collections.newSetFromMap(new IdentityHashMap<Diagnostic,Boolean>());
        if( typing != null )
            result.addAll(typing.diagnostics());
        return result;
    }

    private static void addError(SourceUnit su, Diagnostic d) {
        var file = d.source();
        var span = d.span();
        var message = d.hint() != null ? d.message() + " -- " + d.hint() : d.message();
        var cause = new SyntaxException(message, file.line(span.start()), file.column(span.start()), file.line(span.end()), file.column(span.end()));
        su.getErrorCollector().addErrorAndContinue(new SyntaxErrorMessage(cause, su));
    }

    /**
     * Report the type errors of the typed scripts. Type errors do not fail
     * the run yet. Each one is logged at debug level and only their number
     * is reported to the user.
     */
    private static void reportTypeErrors(ScriptAnalysis analysis, Map<Module,ScriptSourceUnit> moduleSources) {
        var numErrors = 0;
        for( var module : analysis.orderByDependencies(moduleSources.keySet()) ) {
            var typing = analysis.typing(module);
            if( typing == null )
                continue;
            var source = module.source();
            for( var d : typing.diagnostics() ) {
                log.debug("Type error in {}:{}:{}: {}", moduleSources.get(module).getName(), source.line(d.span().start()), source.column(d.span().start()), d.message());
                if( d.severity() == Severity.ERROR )
                    numErrors++;
            }
        }
        if( numErrors > 0 )
            log.warn("Type checking found {} error(s) -- run `nextflow lint` to inspect them", numErrors);
    }

    private static Map<Path,Class> collectModules(List<SourceUnit> modules, List<Class> classes) {
        // match each module script class to the source path
        // using the class name
        var result = new HashMap<Path,Class>();
        for( var c : classes ) {
            for( var source : modules ) {
                if( source.getName().equals(c.getSimpleName()) ) {
                    var path = Path.of(source.getSource().getURI());
                    result.put(path, c);
                    break;
                }
            }
        }
        return result;
    }

    public static record CompileResult(
        Class main,
        Map<Path,Class> modules,
        Set<String> processNames,
        Set<String> agentNames
    ) {}

    private static class ScriptClassLoader extends GroovyClassLoader {
        ScriptClassLoader(GroovyClassLoader parent) {
            super(parent);
        }

        @Override
        protected ClassCollector createCollector(CompilationUnit unit, SourceUnit su) {
            return super.createCollector(unit, su);
        }
    }

    private static class ScriptCompilationUnit extends CompilationUnit {

        private final ClassNodeResolver classNodeResolver = new ClassNodeResolver();

        ScriptCompilationUnit(CompilerConfiguration configuration, GroovyClassLoader loader) {
            super(configuration, null, loader);
            // Replace the compile unit with one that renames types before
            // the duplicate class check, avoiding collisions between modules that
            // declare types with the same name.
            this.ast = new ScriptCompileUnit(getClassLoader(), null, getConfiguration());
        }

        ScriptSourceUnit createSourceUnit(URI uri) {
            return createSourceUnit(uniqueClassName(uri), new File(uri));
        }

        ScriptSourceUnit createSourceUnit(String name, File file) {
            return createSourceUnit(name, new FileReaderSource(file, getConfiguration()));
        }

        ScriptSourceUnit createSourceUnit(String name, String source) {
            return createSourceUnit(name, new StringReaderSource(source, getConfiguration()));
        }

        ScriptSourceUnit createSourceUnit(String name, ReaderSource source) {
            return new ScriptSourceUnit(
                    name,
                    source,
                    getConfiguration(),
                    getClassLoader(),
                    getErrorCollector());
        }

        /**
         * Create a unique name for a script class in order to avoid collisions
         * between scripts with the same base name.
         *
         * @param uri
         */
        private String uniqueClassName(URI uri) {
            var hash = Hashing
                    .sipHash24()
                    .newHasher()
                    .putUnencodedChars(uri.toString())
                    .hash();
            return "_nf_script_" + hash;
        }

        /**
         * Find a class by its qualified name, including a nested class
         * written with dots (e.g. {@code groovy.json.JsonGenerator.Options}).
         *
         * @param name
         */
        ClassNode resolveClass(String name) {
            var result = lookupClass(name);
            var lastDot = name.lastIndexOf('.');
            while( result == null && lastDot > 0 ) {
                result = lookupClass(name.substring(0, lastDot) + '$' + name.substring(lastDot + 1));
                lastDot = name.lastIndexOf('.', lastDot - 1);
            }
            return result;
        }

        /**
         * Find a class of the runtime, including lib/, as Groovy does
         * when it resolves a class name: a Groovy source in lib/ is found
         * by its file name, even if it declares a class with another name
         * or in a package.
         *
         * @param name
         */
        Class<?> loadClass(String name) {
            try {
                return getClassLoader().loadClass(name);
            }
            catch( ClassNotFoundException | LinkageError e ) {
                return null;
            }
        }

        private ClassNode lookupClass(String name) {
            var result = classNodeResolver.resolveName(name, this);
            return result != null && result.isClassNode() ? result.getClassNode() : null;
        }
    }

    /**
     * The source unit of a script, whose AST is translated from the
     * analysis instead of parsed by Groovy.
     */
    private static class ScriptSourceUnit extends SourceUnit {

        ModuleNode module;

        ScriptSourceUnit(String name, ReaderSource source, CompilerConfiguration configuration, GroovyClassLoader loader, ErrorCollector errors) {
            super(name, source, configuration, loader, errors);
        }
    }

    private static class ScriptParserPlugin implements ParserPlugin {

        @Override
        public Reduction parseCST(SourceUnit sourceUnit, Reader reader) {
            return null;
        }

        @Override
        public ModuleNode buildAST(SourceUnit sourceUnit, ClassLoader classLoader, Reduction cst) {
            if( !(sourceUnit instanceof ScriptSourceUnit ssu) || ssu.module == null )
                throw new GroovyBugError("Script parser plugin requires a translated script: " + sourceUnit.getName());
            return ssu.module;
        }
    }

    /**
     * Custom CompileUnit that renames types with a unique package prefix
     * before adding them to the class map, preventing duplicate class name errors
     * when multiple modules declare types with the same name.
     */
    private static class ScriptCompileUnit extends CompileUnit {

        ScriptCompileUnit(GroovyClassLoader loader, CodeSource codeSource, CompilerConfiguration config) {
            super(loader, codeSource, config);
        }

        @Override
        public void addModule(ModuleNode module) {
            // Use the script class name as the package name for declared types
            var classes = module.getClasses();
            var scriptClass = classes.get(0);
            var packageName = scriptClass.getNameWithoutPackage();
            for( int i = 1; i < classes.size(); i++ ) {
                var cn = classes.get(i);
                cn.setName(packageName + "." + cn.getNameWithoutPackage());
            }
            super.addModule(module);
        }
    }

}
