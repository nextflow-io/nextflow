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

package nextflow.oracle;

import java.io.IOException;
import java.net.URI;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

import ch.qos.logback.classic.Level;
import groovy.lang.GroovyClassLoader;
import groovy.transform.CompilationUnitAware;
import nextflow.config.control.ConfigLinter;
import nextflow.config.parser.v2.ConfigCompiler;
import nextflow.lang.analysis.ConfigAnalysis;
import nextflow.lang.analysis.ScriptAnalysis;
import nextflow.lang.format.Formatter;
import nextflow.lang.format.FormattingOptions;
import nextflow.lang.resolve.FileSourceLoader;
import nextflow.lang.resolve.SourceLoader;
import nextflow.lang.types.ClassResolver;
import nextflow.lang.types.Stdlib;
import nextflow.script.control.ParanoidWarning;
import nextflow.script.control.ScriptLinter;
import nextflow.script.control.ScriptParser;
import nextflow.script.control.SeverityAware;
import nextflow.script.parser.v2.ScriptCompiler;
import nextflow.util.ClassLoaderFactory;
import nextflow.util.PathUtils;
import org.codehaus.groovy.ast.ClassNode;
import org.codehaus.groovy.classgen.GeneratorContext;
import org.codehaus.groovy.control.CompilationFailedException;
import org.codehaus.groovy.control.CompilationUnit;
import org.codehaus.groovy.control.CompilePhase;
import org.codehaus.groovy.control.CompilerConfiguration;
import org.codehaus.groovy.control.Phases;
import org.codehaus.groovy.control.SourceUnit;
import org.codehaus.groovy.control.customizers.CompilationCustomizer;
import org.codehaus.groovy.control.messages.ExceptionMessage;
import org.codehaus.groovy.control.messages.Message;
import org.codehaus.groovy.control.messages.SimpleMessage;
import org.codehaus.groovy.control.messages.SyntaxErrorMessage;
import org.codehaus.groovy.control.messages.WarningMessage;
import org.codehaus.groovy.syntax.SyntaxException;
import org.slf4j.LoggerFactory;

/**
 * Differential test oracle for nf-lang.
 *
 * Walk a set of Nextflow projects and dump, for each script
 * and config file, one text file per category:
 *
 *   syntax/  errors reported by the parser and AST builder
 *   ast/     the Groovy-based AST of scripts produced by the AST builder
 *            (config files are translated to Groovy directly, see groovy/)
 *   lint/    errors and warnings reported by `nextflow lint`
 *   format/  the output of `nextflow lint -format` (`*.unstable` when
 *            formatting the output again changes it, `*.missing-comments`
 *            and `*.syntax-errors` when lint would not use the output)
 *   groovy/  the Groovy AST produced by the runtime compiler,
 *            right before Groovy's own semantic analysis
 *
 * plus summary.txt (counts), files.txt, corpus.txt (the commit of
 * each project) and timing.txt.
 *
 * Output paths are {@code <out>/<category>/<project>/<relative path>}.
 * A file is written only when its category applies (e.g. no syntax
 * dump for a file without errors).
 *
 * Usage: CorpusDump <out-dir> [<project-dir> ...]
 *
 * Projects default to $NXF_ORACLE_CORPUS (colon-separated), or else
 * the nf-core pipelines under ~/projects/nf-core.
 */
public class CorpusDump {

    private static final List<String> DEFAULT_PROJECTS = List.of("rnaseq", "sarek", "fetchngs", "methylseq", "mag", "modules", "configs", "flexlmm");

    // same as `nextflow lint`
    private static final List<String> EXCLUDE_PATTERNS = List.of(".git", ".lineage", ".nextflow", ".nf-test", "nf-test.config", "work");

    // same as `nextflow lint` defaults
    private static final FormattingOptions FORMATTING_OPTIONS = new FormattingOptions(4, true, false, false, false);

    private final Path outDir;

    private final Map<String,Integer> stats = new TreeMap<>();

    private final List<String> timings = new ArrayList<>();

    private final List<String> fileList = new ArrayList<>();

    private final List<String> corpus = new ArrayList<>();

    private Path project;

    private String projectName;

    private CorpusDump(Path outDir) {
        this.outDir = outDir;
    }

    public static void main(String[] args) throws Exception {
        if( args.length < 1 ) {
            System.err.println("usage: CorpusDump <out-dir> [<project-dir> ...]");
            System.exit(1);
        }
        ((ch.qos.logback.classic.Logger) LoggerFactory.getLogger(org.slf4j.Logger.ROOT_LOGGER_NAME)).setLevel(Level.ERROR);

        var outDir = Path.of(args[0]).toAbsolutePath().normalize();
        if( Files.isDirectory(outDir) && Files.list(outDir).findAny().isPresent() ) {
            System.err.println("Output directory is not empty: " + outDir);
            System.exit(1);
        }

        var projects = new ArrayList<Path>();
        for( int i = 1; i < args.length; i++ )
            projects.add(Path.of(args[i]));
        if( projects.isEmpty() )
            projects.addAll(defaultProjects());

        var dump = new CorpusDump(outDir);
        var start = System.nanoTime();
        for( var project : projects )
            dump.dumpProject(project.toAbsolutePath().normalize());
        dump.timings.add(String.format("total %.1fs", (System.nanoTime() - start) / 1e9));
        dump.writeSummary();
    }

    private static List<Path> defaultProjects() {
        var env = System.getenv("NXF_ORACLE_CORPUS");
        if( env != null && !env.isBlank() )
            return List.of(env.split(":")).stream().map(Path::of).toList();
        var root = Path.of(System.getProperty("user.home"), "projects", "nf-core");
        return DEFAULT_PROJECTS.stream()
            .map(root::resolve)
            .filter(Files::isDirectory)
            .toList();
    }

    private void dumpProject(Path project) throws IOException {
        this.project = project;
        this.projectName = project.getFileName().toString();
        System.err.println("Dumping " + project);
        corpus.add(projectName + " " + gitRevision(project));

        var files = new ArrayList<Path>();
        PathUtils.visitFiles(
            project,
            (path) -> !PathUtils.isExcluded(project.relativize(path), EXCLUDE_PATTERNS),
            (path) -> {
                var name = path.getFileName().toString();
                if( name.endsWith(".nf") || name.endsWith(".config") )
                    files.add(path);
            });
        files.sort(Comparator.comparing(Path::toString));
        for( var file : files ) {
            fileList.add(projectName + "/" + project.relativize(file));
            count(isScript(file) ? "files.nf" : "files.config");
        }

        var start = System.nanoTime();
        dumpLint(files);
        var lintTime = System.nanoTime();
        dumpGroovy(files);
        var end = System.nanoTime();
        timings.add(String.format("%s files=%d lint=%.1fs groovy=%.1fs", projectName, files.size(), (lintTime - start) / 1e9, (end - lintTime) / 1e9));
    }

    /**
     * Get the commit of a project, so that dumps of
     * different corpus versions can be told apart.
     */
    private static String gitRevision(Path project) {
        var head = git(project, "rev-parse", "HEAD");
        if( head.isEmpty() )
            return "unknown";
        return git(project, "status", "--porcelain").isEmpty() ? head : head + " dirty";
    }

    private static String git(Path dir, String... args) {
        var command = new ArrayList<String>(List.of("git", "-C", dir.toString()));
        command.addAll(List.of(args));
        try {
            var process = new ProcessBuilder(command).redirectErrorStream(true).start();
            var output = new String(process.getInputStream().readAllBytes()).trim();
            return process.waitFor() == 0 ? output : "";
        }
        catch( IOException | InterruptedException e ) {
            return "";
        }
    }

    // -- syntax errors, AST, lint diagnostics, formatting

    /**
     * Parse, analyze and format the given files as `nextflow lint`
     * does when it is launched from the project directory.
     */
    private void dumpLint(List<Path> files) throws IOException {
        var classLoader = ClassLoaderFactory.create(List.of(project.resolve("lib")));
        // the Groovy AST of scripts is only dumped, lint uses the new analysis
        var scriptParser = new ScriptParser(project, classLoader);
        var scriptLinter = new ScriptLinter(project, ClassResolver.of(CorpusDump.class.getClassLoader()));
        // config files have no intermediate Groovy AST, so only their syntax errors are dumped
        var configLinter = new ConfigLinter(ClassResolver.of(CorpusDump.class.getClassLoader()));

        for( var file : files ) {
            SourceUnit source;
            if( isScript(file) ) {
                source = scriptParser.parse(file.toFile());
                scriptLinter.add(file.toFile());
            }
            else {
                configLinter.add(file.toFile());
                var config = configLinter.analysis().config(file);
                source = new SourceUnit(file.toFile(), new CompilerConfiguration(), null, null);
                ScriptLinter.reportParse(source, config.parse(), config.source());
            }

            // the analysis mutates the AST, so dump it first
            var errors = source.getErrorCollector().getErrors();
            if( errors != null && !errors.isEmpty() ) {
                write("syntax", file, syntaxErrors(errors));
                count("syntax.files");
            }
            if( source.getAST() != null ) {
                write("ast", file, AstDumper.dumpNextflow(source.getAST()));
                count("ast.files");
            }
        }

        scriptLinter.analyze();
        configLinter.analyze();

        var formatted = new LinkedHashMap<Path,String>();
        for( var file : files ) {
            var source = isScript(file) ? scriptLinter.source(file.toUri()) : configLinter.source(file.toUri());
            var errors = errorsOf(source);
            var warnings = warningsOf(source);
            if( !errors.isEmpty() || !warnings.isEmpty() )
                write("lint", file, diagnostics(errors, warnings));
            count("lint.errors", errors.size());
            count("lint.warnings", warnings.size());
            if( !errors.isEmpty() )
                count("lint.files-with-errors");
            if( !warnings.isEmpty() )
                count("lint.files-with-warnings");
            if( errors.isEmpty() ) {
                var result = isScript(file) ? scriptLinter.format(file.toUri(), FORMATTING_OPTIONS) : configLinter.format(file.toUri(), FORMATTING_OPTIONS);
                format(file, result);
                if( result.isValid() )
                    formatted.put(file, result.text());
            }
        }
        checkIdempotence(formatted);
    }

    /**
     * Format the formatted files again, with the other files of the project
     * unchanged, and report each file whose output changes.
     */
    private void checkIdempotence(Map<Path,String> formatted) throws IOException {
        SourceLoader loader = path -> formatted.containsKey(path) ? formatted.get(path) : new FileSourceLoader().read(path);
        var scripts = new ScriptAnalysis(Stdlib.standard(), loader, project);
        var configs = new ConfigAnalysis(Stdlib.standard(), loader, ClassResolver.of(CorpusDump.class.getClassLoader()));
        for( var file : formatted.keySet() ) {
            if( isScript(file) )
                scripts.add(file);
            else
                configs.add(file);
        }
        scripts.analyze();
        configs.analyze();
        for( var entry : formatted.entrySet() ) {
            var file = entry.getKey();
            String again;
            if( isScript(file) ) {
                var module = scripts.module(file);
                again = module.isWellFormed() ? Formatter.format(module.root(), scripts.resolution(module), FORMATTING_OPTIONS).text() : null;
            }
            else {
                var config = configs.config(file);
                again = config.isWellFormed() ? Formatter.format(config.root(), configs.resolution(config), FORMATTING_OPTIONS).text() : null;
            }
            if( again == null ) {
                write("format", sidecar(file, "unstable"), "formatted output has syntax errors\n");
                count("format.files-unstable");
            }
            else if( !again.equals(entry.getValue()) ) {
                write("format", sidecar(file, "unstable"), firstDifference(entry.getValue(), again));
                count("format.files-unstable");
            }
        }
    }

    private static String firstDifference(String first, String second) {
        var a = first.split("\n", -1);
        var b = second.split("\n", -1);
        int i = 0;
        while( i < a.length && i < b.length && a[i].equals(b[i]) )
            i++;
        return "line " + (i + 1) + "\n"
            + "- " + (i < a.length ? a[i] : "<end>") + "\n"
            + "+ " + (i < b.length ? b[i] : "<end>") + "\n";
    }

    private static String syntaxErrors(List<? extends Message> errors) {
        var result = new StringBuilder();
        for( var message : errors ) {
            if( message instanceof SyntaxErrorMessage sem )
                result.append(range(sem.getCause())).append('\t').append(oneLine(sem.getCause().getOriginalMessage())).append('\n');
            else if( message instanceof ExceptionMessage em )
                result.append("exception\t").append(em.getCause().getClass().getName()).append('\t').append(oneLine(em.getCause().getMessage())).append('\n');
            else if( message instanceof SimpleMessage sm )
                result.append("message\t").append(oneLine(sm.getMessage())).append('\n');
            else
                result.append("message\t").append(message.getClass().getSimpleName()).append('\n');
        }
        return result.toString();
    }

    private static String diagnostics(List<SyntaxException> errors, List<WarningMessage> warnings) {
        var result = new StringBuilder();
        for( var error : errors )
            result.append("error\t").append(range(error)).append('\t').append(oneLine(error.getOriginalMessage())).append('\n');
        for( var warning : warnings ) {
            var token = warning.getContext().getRoot();
            result.append("warning\t").append(token.getStartLine()).append(':').append(token.getStartColumn())
                .append('+').append(token.getText().length())
                .append('\t').append(oneLine(warning.getMessage())).append('\n');
        }
        return result.toString();
    }

    private static String range(SyntaxException e) {
        return e.getStartLine() + ":" + e.getStartColumn() + "-" + e.getEndLine() + ":" + e.getEndColumn();
    }

    private static String oneLine(String s) {
        return s == null ? "null" : AstDumper.escape(s);
    }

    // see CmdLint::errorsOf
    private static List<SyntaxException> errorsOf(SourceUnit source) {
        return causesOf(source).stream()
            .filter(cause -> !SeverityAware.isSoftError(cause))
            .sorted(Comparator.comparingInt(SyntaxException::getStartLine).thenComparingInt(SyntaxException::getStartColumn))
            .toList();
    }

    // see CmdLint::warningsOf
    private static List<WarningMessage> warningsOf(SourceUnit source) {
        var result = new ArrayList<WarningMessage>();
        var warnings = source.getErrorCollector().getWarnings();
        if( warnings != null ) {
            for( var warning : warnings ) {
                if( !(warning instanceof ParanoidWarning) )
                    result.add(warning);
            }
        }
        for( var cause : causesOf(source) ) {
            if( SeverityAware.isSoftError(cause) )
                result.add(asWarning(cause, source));
        }
        result.sort(Comparator.comparingInt((WarningMessage w) -> w.getContext().getStartLine()).thenComparingInt(w -> w.getContext().getStartColumn()));
        return result;
    }

    private static List<SyntaxException> causesOf(SourceUnit source) {
        var errors = source.getErrorCollector().getErrors();
        if( errors == null )
            return List.of();
        return errors.stream()
            .filter(message -> message instanceof SyntaxErrorMessage)
            .map(message -> ((SyntaxErrorMessage) message).getCause())
            .toList();
    }

    // see CmdLint::asWarning
    private static WarningMessage asWarning(SyntaxException cause, SourceUnit source) {
        var width = cause.getEndLine() == cause.getStartLine()
            ? Math.max(cause.getEndColumn() - cause.getStartColumn(), 1)
            : 1;
        var token = new org.codehaus.groovy.syntax.Token(0, " ".repeat(width), cause.getStartLine(), cause.getStartColumn());
        return new WarningMessage(WarningMessage.POSSIBLE_ERRORS, cause.getOriginalMessage(), token, source);
    }

    private void format(Path file, Formatter.Result formatted) throws IOException {
        var result = formatted.text();
        var missing = formatted.missingComments();
        write("format", file, result);
        count("format.files");
        if( !result.equals(Files.readString(file)) )
            count("format.files-changed");
        if( !missing.isEmpty() ) {
            // `nextflow lint -format` leaves these files unchanged
            var text = new StringBuilder();
            for( var comment : missing )
                text.append(comment).append('\n');
            write("format", sidecar(file, "missing-comments"), text.toString());
            count("format.files-missing-comments");
        }
        if( !formatted.syntaxErrors().isEmpty() ) {
            // `nextflow lint -format` leaves these files unchanged
            var text = new StringBuilder();
            for( var error : formatted.syntaxErrors() )
                text.append(error.source().line(error.span().start())).append(':').append(error.source().column(error.span().start())).append('\t').append(error.message()).append('\n');
            write("format", sidecar(file, "syntax-errors"), text.toString());
            count("format.files-syntax-errors");
        }
    }

    // -- Groovy codegen

    /**
     * Compile each file with the runtime compiler and dump the
     * Groovy AST at the end of the conversion phase, when the
     * Nextflow-to-Groovy visitors have run.
     *
     * A script is compiled together with the modules that it
     * includes. Each module is dumped the first time it is compiled,
     * whether as an entry or as an include, since the normalized
     * output is the same either way.
     *
     * Sidecar files record the process and agent names resolved
     * from the entry workflow ({@code .names}) and the errors of a
     * failed compilation ({@code .failed}).
     */
    private void dumpGroovy(List<Path> files) throws IOException {
        var fileSet = new HashSet<URI>();
        for( var file : files )
            fileSet.add(file.toUri());
        var done = new HashSet<URI>();
        var classLoader = ClassLoaderFactory.create(List.of(project.resolve("lib")));

        for( var file : files ) {
            if( done.contains(file.toUri()) )
                continue;
            var hook = new ConversionHook(file);
            try {
                if( isScript(file) ) {
                    var config = ScriptCompiler.getConfig(false, null);
                    config.addCompilationCustomizers(hook);
                    var result = new ScriptCompiler(config, classLoader, project).compile(file.toFile());
                    var names = names(result);
                    if( !names.isEmpty() )
                        write("groovy", sidecar(file, "names"), names);
                }
                else {
                    var config = ConfigCompiler.getConfig();
                    config.addCompilationCustomizers(hook);
                    new ConfigCompiler(config, false, false).compile(Files.readString(file), file);
                }
            }
            catch( CompilationFailedException e ) {
                write("groovy", sidecar(file, "failed"), AstDumper.normalizeClassNames(e.getMessage()) + "\n");
                count("groovy.failed");
            }
            catch( Throwable e ) {
                write("groovy", sidecar(file, "crash"), e.getClass().getName() + ": " + oneLine(e.getMessage()) + "\n");
                count("groovy.crashed");
            }

            for( var entry : hook.dumps.entrySet() ) {
                var uri = entry.getKey();
                if( !fileSet.contains(uri) || !done.add(uri) )
                    continue;
                write("groovy", Path.of(uri), entry.getValue());
                count("groovy.files");
            }
        }
    }

    private static String names(ScriptCompiler.CompileResult result) {
        var lines = new ArrayList<String>();
        for( var name : result.processNames() )
            lines.add("process\t" + name);
        for( var name : result.agentNames() )
            lines.add("agent\t" + name);
        lines.sort(null);
        return lines.isEmpty() ? "" : String.join("\n", lines) + "\n";
    }

    /**
     * Dump the source units at the end of the conversion phase,
     * before Groovy's own phases modify them.
     */
    private static class ConversionHook extends CompilationCustomizer implements CompilationUnitAware {

        final Map<URI,String> dumps = new LinkedHashMap<>();

        private final Path file;

        ConversionHook(Path file) {
            super(CompilePhase.CONVERSION);
            this.file = file;
        }

        @Override
        public void call(SourceUnit source, GeneratorContext context, ClassNode classNode) {
        }

        @Override
        public void setCompilationUnit(CompilationUnit unit) {
            unit.setProgressCallback((context, phase) -> {
                if( phase != Phases.CONVERSION || !(context instanceof CompilationUnit) )
                    return;
                // the conversion phase is repeated when a later phase queues
                // new sources, so keep the first dump of each source
                unit.iterator().forEachRemaining(source -> {
                    var uri = source.getSource().getURI();
                    dumps.computeIfAbsent(uri != null ? uri : file.toUri(), (key) -> AstDumper.dumpGroovy(source.getAST()));
                });
            });
        }
    }

    // -- output

    private static Path sidecar(Path file, String suffix) {
        return file.resolveSibling(file.getFileName() + "." + suffix);
    }

    private static boolean isScript(Path file) {
        return file.getFileName().toString().endsWith(".nf");
    }

    private void write(String category, Path file, String text) throws IOException {
        var target = outDir.resolve(category).resolve(projectName).resolve(project.relativize(file).toString());
        Files.createDirectories(target.getParent());
        Files.writeString(target, text.replace(project.toString(), "$PROJECT"));
    }

    private void count(String key) {
        count(key, 1);
    }

    private void count(String key, int n) {
        stats.merge(projectName + "." + key, n, Integer::sum);
        stats.merge("total." + key, n, Integer::sum);
    }

    private void writeSummary() throws IOException {
        Files.createDirectories(outDir);
        var summary = new StringBuilder();
        for( var entry : stats.entrySet() )
            summary.append(entry.getKey()).append(' ').append(entry.getValue()).append('\n');
        Files.writeString(outDir.resolve("summary.txt"), summary.toString());
        Files.writeString(outDir.resolve("files.txt"), String.join("\n", fileList) + "\n");
        Files.writeString(outDir.resolve("corpus.txt"), String.join("\n", corpus) + "\n");
        Files.writeString(outDir.resolve("timing.txt"), String.join("\n", timings) + "\n");
        System.err.print(summary);
        System.err.println(String.join("\n", timings));
    }

}
