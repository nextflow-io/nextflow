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
import java.io.Reader;
import java.net.URI;
import java.nio.file.Path;
import java.util.List;

import com.google.common.hash.Hashing;
import groovy.lang.Binding;
import groovy.lang.GroovyClassLoader;
import groovy.lang.Script;
import nextflow.lang.analysis.ConfigAnalysis;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.resolve.FileSourceLoader;
import nextflow.lang.types.ClassResolver;
import nextflow.lang.types.Stdlib;
import org.codehaus.groovy.GroovyBugError;
import org.codehaus.groovy.ast.ClassNode;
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
import org.codehaus.groovy.control.customizers.ImportCustomizer;
import org.codehaus.groovy.control.io.ReaderSource;
import org.codehaus.groovy.control.io.StringReaderSource;
import org.codehaus.groovy.control.messages.SyntaxErrorMessage;
import org.codehaus.groovy.runtime.InvokerHelper;
import org.codehaus.groovy.syntax.Reduction;
import org.codehaus.groovy.syntax.SyntaxException;

/**
 * Compile a Nextflow config file into a Groovy class.
 *
 * <p>The config file is parsed and analyzed with nf-lang ({@link ConfigAnalysis}),
 * as lint does, and translated into a Groovy AST ({@link ConfigTranslator}),
 * which Groovy compiles from the conversion phase onwards.
 *
 * @see groovy.lang.GroovyShell::parse()
 * @see groovy.lang.GroovyClassLoader::doParseClass()
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class ConfigCompiler {

    private static final List<String> DEFAULT_IMPORT_NAMES = List.of(
        "nextflow.util.Duration",
        "nextflow.util.MemoryUnit"
    );
    private static final String BASE_CLASS_NAME = "nextflow.config.parser.v2.ConfigDsl";

    private final CompilerConfiguration config;

    private final GroovyClassLoader loader;

    private boolean renderClosureAsString;

    private boolean stripSecrets;

    private SourceUnit sourceUnit;

    public ConfigCompiler(boolean renderClosureAsString, boolean stripSecrets) {
        this(getConfig(), renderClosureAsString, stripSecrets);
    }

    public ConfigCompiler(CompilerConfiguration config, boolean renderClosureAsString, boolean stripSecrets) {
        this.config = config;
        this.loader = new GroovyClassLoader(new GroovyClassLoader(), config);
        this.renderClosureAsString = renderClosureAsString;
        this.stripSecrets = stripSecrets;
    }

    public static CompilerConfiguration getConfig() {
        var importCustomizer = new ImportCustomizer();
        for ( var name : DEFAULT_IMPORT_NAMES )
            importCustomizer.addImports(name);

        var config = new CompilerConfiguration();
        config.addCompilationCustomizers(importCustomizer);
        config.setScriptBaseClass(BASE_CLASS_NAME);
        config.setPluginFactory(new ParserPluginFactory() {
            @Override
            public ParserPlugin createParserPlugin() {
                return new ConfigParserPlugin();
            }
        });

        return config;
    }

    public Script compile(String text, Path path) throws IOException {
        // prepare compiler and source unit
        var unit = new ConfigCompilationUnit(config, loader);
        sourceUnit = unit.createSourceUnit(text, path);
        var collector = new ConfigClassLoader(loader).createCollector(unit, sourceUnit);

        // compile config file
        unit.addSource(sourceUnit);
        unit.setClassgenCallback(collector);
        unit.compile(Phases.CLASS_GENERATION);

        // return compiled script class
        var clazz = (Class) collector.getLoadedClasses().stream().findFirst().orElse(null);
        return InvokerHelper.createScript(clazz, new Binding());
    }

    public SourceUnit getSource() {
        return sourceUnit;
    }

    public List<SyntaxErrorMessage> getErrors() {
        if( sourceUnit == null )
            return null;
        return sourceUnit
            .getErrorCollector()
            .getErrors()
            .stream()
            .map(e -> e instanceof SyntaxErrorMessage sem ? sem : null)
            .filter(sem -> sem != null)
            .toList();
    }

    private static class ConfigClassLoader extends GroovyClassLoader {
        ConfigClassLoader(GroovyClassLoader parent) {
            super(parent);
        }

        @Override
        protected ClassCollector createCollector(CompilationUnit unit, SourceUnit su) {
            return super.createCollector(unit, su);
        }
    }

    private class ConfigCompilationUnit extends CompilationUnit {

        private final ClassNodeResolver classNodeResolver = new ClassNodeResolver();

        ConfigCompilationUnit(CompilerConfiguration configuration, GroovyClassLoader loader) {
            super(configuration, null, loader);
        }

        ConfigSourceUnit createSourceUnit(String text, Path path) {
            var readerSource = path != null
                ? new StringReaderSourceWithURI(text, path.toUri(), getConfiguration())
                : new StringReaderSource(text, getConfiguration());
            return new ConfigSourceUnit(
                    uniqueClassName(text),
                    readerSource,
                    getConfiguration(),
                    getClassLoader(),
                    getErrorCollector(),
                    this,
                    text,
                    path);
        }

        /**
         * Creates a unique name for the config class in order to avoid collision
         * with config DSL
         *
         * @param text
         */
        private String uniqueClassName(String text) {
            var hash = Hashing
                    .sipHash24()
                    .newHasher()
                    .putUnencodedChars(text)
                    .hash();
            return "_nf_config_" + hash;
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

        private ClassNode lookupClass(String name) {
            var result = classNodeResolver.resolveName(name, this);
            return result != null && result.isClassNode() ? result.getClassNode() : null;
        }
    }

    /**
     * The source unit of a config file, which builds its AST with
     * nf-lang instead of the Groovy parser.
     */
    private class ConfigSourceUnit extends SourceUnit {

        private final ConfigCompilationUnit unit;

        private final String text;

        private final Path path;

        ConfigSourceUnit(String name, ReaderSource source, CompilerConfiguration configuration, GroovyClassLoader loader, ErrorCollector errors, ConfigCompilationUnit unit, String text, Path path) {
            super(name, source, configuration, loader, errors);
            this.unit = unit;
            this.text = text;
            this.path = path;
        }

        /**
         * Parse, analyze and translate the config file. Errors fail the
         * compilation.
         */
        ModuleNode translate() {
            // a qualified name is a class only if the runtime has it, as in lint
            var analysis = new ConfigAnalysis(Stdlib.standard(), new FileSourceLoader(), ClassResolver.of(unit.getClassLoader()));
            var config = analysis.add(path, text);
            var parse = config.parse();
            for( var d : parse.diagnostics() ) {
                if( d.isError() && (parse.wellFormed() || parse.isSyntaxError(d)) )
                    addError(d);
            }
            if( !parse.wellFormed() )
                throw new MultipleCompilationErrorsException(getErrorCollector());
            analysis.analyze();
            for( var d : analysis.analysisDiagnostics(config) ) {
                if( d.isError() )
                    addError(d);
            }
            if( getErrorCollector().hasErrors() )
                throw new MultipleCompilationErrorsException(getErrorCollector());

            var module = new ModuleNode(this);
            new ConfigTranslator(config, analysis.resolution(config), unit::resolveClass, stripSecrets, renderClosureAsString).translate(module);
            return module;
        }

        private void addError(Diagnostic d) {
            var file = d.source();
            var span = d.span();
            var message = d.hint() != null ? d.message() + " -- " + d.hint() : d.message();
            var cause = new SyntaxException(message, file.line(span.start()), file.column(span.start()), file.line(span.end()), file.column(span.end()));
            getErrorCollector().addErrorAndContinue(new SyntaxErrorMessage(cause, this));
        }
    }

    private static class ConfigParserPlugin implements ParserPlugin {

        @Override
        public Reduction parseCST(SourceUnit sourceUnit, Reader reader) {
            return null;
        }

        @Override
        public ModuleNode buildAST(SourceUnit sourceUnit, ClassLoader classLoader, Reduction cst) {
            if( !(sourceUnit instanceof ConfigSourceUnit csu) )
                throw new GroovyBugError("Config parser plugin requires a config source unit: " + sourceUnit.getName());
            return csu.translate();
        }
    }

    /**
     * A string source with the URI of the config file, which is used to
     * show the file in error messages.
     */
    static class StringReaderSourceWithURI extends StringReaderSource {

        private final URI uri;

        StringReaderSourceWithURI(String string, URI uri, CompilerConfiguration configuration) {
            super(string, configuration);
            this.uri = uri;
        }

        @Override
        public URI getURI() {
            return uri;
        }
    }

}
