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

package nextflow.cli;

import java.io.File;
import java.io.IOException;
import java.lang.annotation.Annotation;
import java.lang.reflect.Field;
import java.math.BigDecimal;
import java.util.ArrayList;
import java.util.Collections;
import java.util.Comparator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.regex.Pattern;

import com.beust.jcommander.DynamicParameter;
import com.beust.jcommander.JCommander;
import com.beust.jcommander.Parameter;
import com.beust.jcommander.ParameterException;
import com.beust.jcommander.Parameters;
import nextflow.BuildInfo;
import nextflow.NF;
import nextflow.exception.AbortOperationException;
import nextflow.exception.AbortRunException;
import nextflow.exception.ConfigParseException;
import nextflow.exception.ExitException;
import nextflow.exception.ScriptCompilationException;
import nextflow.exception.ScriptRuntimeException;
import nextflow.extension.Bolts;
import nextflow.secret.SecretsLoader;
import nextflow.util.Escape;
import nextflow.util.LoggerHelper;
import nextflow.util.LoggerOptions;
import nextflow.util.ProxyConfig;
import nextflow.util.ScriptFrames;
import nextflow.util.StringUtils;
import nextflow.util.SysHelper;
import org.eclipse.jgit.api.errors.GitAPIException;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import static nextflow.Const.APP_NAME;

/**
 * Main application entry point. It parses the command line and
 * launch the pipeline execution.
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
public class Launcher {

    private static final Logger log = LoggerFactory.getLogger(Launcher.class);

    private JCommander jcommander;

    private CliOptions options;

    private boolean fullVersion;

    private CmdBase command;

    private String cliString;

    private List<CmdBase> allCommands;

    private List<String> normalizedArgs;

    private boolean daemonMode;

    private String colsString;

    /**
     * Create a launcher object and parse the command line parameters
     */
    public Launcher() {
        init();
    }

    protected void init() {
        allCommands = new ArrayList<>();
        options = new CliOptions();
        jcommander = new JCommander(options);
        jcommander.setProgramName( APP_NAME );
    }

    /**
     * Command class names by command name. The classes are loaded by name,
     * so that only the classes of the commands in use are loaded.
     */
    static final Map<String,String> COMMANDS = Collections.unmodifiableMap(commands());

    private static Map<String,String> commands() {
        final Map<String,String> result = new LinkedHashMap<>();
        result.put("auth",         "nextflow.cli.CmdAuth");
        result.put("clean",        "nextflow.cli.CmdClean");
        result.put("clone",        "nextflow.cli.CmdClone");
        result.put("console",      "nextflow.cli.CmdConsole");
        result.put("fs",           "nextflow.cli.CmdFs");
        result.put("info",         "nextflow.cli.CmdInfo");
        result.put("launch",       "nextflow.cli.CmdLaunch");
        result.put("list",         "nextflow.cli.CmdList");
        result.put("log",          "nextflow.cli.CmdLog");
        result.put("logfile",      "nextflow.cli.CmdLogFile");
        result.put("pull",         "nextflow.cli.CmdPull");
        result.put("run",          "nextflow.cli.CmdRun");
        result.put("kuberun",      "nextflow.cli.CmdKubeRun");
        result.put("drop",         "nextflow.cli.CmdDrop");
        result.put("config",       "nextflow.cli.CmdConfig");
        result.put("node",         "nextflow.cli.CmdNode");
        result.put("view",         "nextflow.cli.CmdView");
        result.put("help",         "nextflow.cli.CmdHelp");
        result.put("self-update",  "nextflow.cli.CmdSelfUpdate");
        result.put("plugin",       "nextflow.cli.CmdPlugin");
        result.put("inspect",      "nextflow.cli.CmdInspect");
        result.put("lint",         "nextflow.cli.CmdLint");
        result.put("lineage",      "nextflow.cli.CmdLineage");
        result.put("module",       "nextflow.cli.CmdModule");
        result.put("secrets",      "nextflow.cli.CmdSecret");
        return result;
    }

    // command aliases (see the command `@Parameters` annotation)
    static final Map<String,String> ALIASES = Map.of(
        "plugins",  "plugin",
        "li",       "lineage",
        "modules",  "module",
        "secret",   "secrets"
    );

    /**
     * Create a command by name or alias.
     *
     * @return The command instance or {@code null} if the name is not a command
     */
    static CmdBase createCommand(String name) {
        final String key = ALIASES.getOrDefault(name, name);
        if( !COMMANDS.containsKey(key) || !isEnabled(key) )
            return null;
        try {
            return commandClass(key).getDeclaredConstructor().newInstance();
        }
        catch( ReflectiveOperationException e ) {
            throw new IllegalStateException("Unable to create command: " + key, e);
        }
    }

    // the secrets command is available only when secrets are enabled
    private static boolean isEnabled(String name) {
        return !"secrets".equals(name) || SecretsLoader.isEnabled();
    }

    private static Class<? extends CmdBase> commandClass(String name) {
        try {
            return Class.forName(COMMANDS.get(name), false, Launcher.class.getClassLoader()).asSubclass(CmdBase.class);
        }
        catch( ClassNotFoundException e ) {
            throw new IllegalStateException("Unable to load command: " + name, e);
        }
    }

    private void register(CmdBase cmd) {
        cmd.setLauncher(this);
        allCommands.add(cmd);
        jcommander.addCommand(cmd.getName(), cmd, aliases(cmd));
        // allow unknown options for the module command, and for removed commands so they can report their removal
        if( cmd instanceof CmdModule || cmd instanceof CmdRemoved )
            jcommander.getCommands().get(cmd.getName()).setAcceptUnknownOptions(true);
    }

    /**
     * Register all commands that are not registered yet, e.g. to print the usage
     */
    protected void registerAll() {
        final Set<String> registered = jcommander.getCommands().keySet();
        for( String name : COMMANDS.keySet() ) {
            if( registered.contains(name) )
                continue;
            final CmdBase cmd = createCommand(name);
            if( cmd != null )
                register(cmd);
        }
    }

    /**
     * Guess the command name in the (normalized) arguments, i.e. the first
     * argument that is a command name or alias. It may be the value of a
     * global option instead, in which case the lazy parse falls back to all
     * commands (see {@link #parseLazily}).
     */
    static String findCommandName(List<String> args) {
        for( String arg : args ) {
            if( COMMANDS.containsKey(arg) || ALIASES.containsKey(arg) )
                return arg;
        }
        return null;
    }

    private static final String[] EMPTY = new String[0];

    private static String[] aliases(CmdBase cmd) {
        final Parameters annot = cmd.getClass().getAnnotation(Parameters.class);
        final String[] aliases = annot != null ? annot.commandNames() : null;
        return aliases != null && aliases.length > 0 ? aliases : EMPTY;
    }

    /**
     * Create the Jcommander 'interpreter' and parse the command line arguments
     */
    Launcher parseMainArgs(String... args) {
        this.cliString = makeCli(System.getenv("NXF_CLI"), args);
        this.colsString = System.getenv("COLUMNS");

        normalizedArgs = normalizeArgs(args);
        if( !parseLazily() ) {
            // parse again with all commands, so that errors are reported as usual
            init();
            registerAll();
            parse0();
        }
        fullVersion = normalizedArgs.contains("-version");
        command = findCommand0(jcommander.getParsedCommand());
        //Attach unknown options to command in case of needed
        if( command != null ) {
            final JCommander sub = jcommander.getCommands().get(jcommander.getParsedCommand());
            final List<String> unknownOptions = sub != null ? sub.getUnknownOptions() : null;
            command.setUnknownOptions(unknownOptions != null && !unknownOptions.isEmpty() ? unknownOptions : new ArrayList<>());
        }
        // whether is running a daemon
        daemonMode = command instanceof CmdNode;
        // set the log file name
        checkLogFileName();

        return this;
    }

    private CmdBase findCommand0(String name) {
        for( CmdBase it : allCommands ) {
            if( it.getName().equals(name) )
                return it;
        }
        return null;
    }

    /**
     * Parse the arguments with only the requested command registered.
     *
     * @return {@code false} if the arguments must be parsed with all commands
     */
    private boolean parseLazily() {
        final String name = findCommandName(normalizedArgs);
        CmdBase cmd = null;
        if( name != null ) {
            cmd = createCommand(name);
            if( cmd == null )
                return false;
            register(cmd);
        }
        try {
            parse0();
        }
        catch( ParameterException e ) {
            return false;
        }
        final String parsed = jcommander.getParsedCommand();
        final String expected = cmd != null ? cmd.getName() : null;
        return parsed == null ? expected == null : parsed.equals(expected);
    }

    private void parse0() {
        final short cols = getColumns();
        if( cols != 0 )
            jcommander.setColumnSize(cols);
        jcommander.parse( normalizedArgs.toArray(new String[0]) );
    }

    protected String makeCli(String cli, String... args) {
        if( isEmpty(cli) )
            cli = "nextflow";
        if( args == null || args.length == 0 )
            return cli;
        final String cmd = " " + args[0];
        int p = cli.indexOf(cmd);
        if( p!=-1 )
            cli = cli.substring(0,p);
        if( cli.endsWith("nextflow") )
            cli = "nextflow";
        cli += " " + Escape.cli(args);
        return cli;
    }

    private void checkLogFileName() {
        if( isEmpty(options.getLogFile()) ) {
            if( isDaemon() )
                options.setLogFile(orElse(System.getenv("NXF_LOG_FILE"), ".node-nextflow.log"));
            else if( command instanceof CmdModule && ((CmdModule) command).getArgs() != null && "run".equals(((CmdModule) command).getArgs().get(0)) )
                options.setLogFile(orElse(System.getenv("NXF_LOG_FILE"), ".module.log"));
            else if( command instanceof CmdRun || command instanceof CmdLaunch || command instanceof CmdAuth || !isEmpty(options.getDebug()) || !isEmpty(options.getTrace()) )
                options.setLogFile(orElse(System.getenv("NXF_LOG_FILE"), ".nextflow.log"));
        }
    }

    private short getColumns() {
        if( isEmpty(colsString) ) {
            return 0;
        }

        try {
            return Short.parseShort(colsString.trim());
        }
        catch( Exception e ) {
            log.debug("Unexpected terminal $COLUMNS value: " + colsString);
            return 0;
        }
    }

    public CliOptions getOptions() { return options; }

    public List<String> getNormalizedArgs() { return normalizedArgs; }

    public String getCliString() { return cliString; }

    public boolean isDaemon() { return daemonMode; }

    private static final Pattern RESUME_ID = Pattern.compile("[0-9a-f]{8}\\-[0-9a-f]{4}\\-[0-9a-f]{4}\\-[0-9a-f]{4}\\-[0-9a-f]{8}");

    private static final Pattern DOUBLE_DASH = Pattern.compile("^\\-\\-[a-zA-Z\\d].*");

    private static final Pattern PROCESS_OPT = Pattern.compile("^\\-process\\..+");

    private static final Pattern CLUSTER_OPT = Pattern.compile("^\\-cluster\\..+");

    private static final Pattern EXECUTOR_OPT = Pattern.compile("^\\-executor\\..+");

    // options whose value is optional, and the value used when it's missing
    private static final Map<String,String> OPTIONAL_VALUES = optionalValues();

    private static Map<String,String> optionalValues() {
        final Map<String,String> result = new LinkedHashMap<>();
        result.put("-test", "%all");
        for( String it : List.of("-dump-hashes", "-with-cloudcache", "-with-trace", "-with-report", "-with-timeline", "-with-dag",
                "-with-docker", "-with-podman", "-with-singularity", "-with-apptainer", "-with-charliecloud", "-with-conda",
                "-with-spack", "-with-weblog", "-with-tower", "-with-wave") )
            result.put(it, "-");
        for( String it : List.of("-ansi-log", "-N", "-with-notification", "-with-fusion") )
            result.put(it, "true");
        result.put("-dump-channels", "*");
        return result;
    }

    /**
     * normalize the command line arguments to handle some corner cases
     */
    List<String> normalizeArgs( String ... args ) {

        final List<String> normalized = new ArrayList<>();
        int i=0;
        while( true ) {
            if( i==args.length ) { break; }

            String current = args[i++];
            normalized.add(current);

            // when the first argument is a file, it's supposed to be a script to be executed
            if( i==1 && !COMMANDS.containsKey(current) && new File(current).isFile()  ) {
                normalized.add(0,CmdRun.NAME);
            }

            else if( current.equals("-resume") ) {
                if( i<args.length && !args[i].startsWith("-") && (args[i].equals("last") || RESUME_ID.matcher(args[i]).find()) ) {
                    normalized.add(args[i++]);
                }
                else {
                    normalized.add("last");
                }
            }

            else if( OPTIONAL_VALUES.containsKey(current) && (i==args.length || args[i].startsWith("-")) ) {
                normalized.add(OPTIONAL_VALUES.get(current));
            }

            else if( current.equals("-syslog") && (i==args.length || args[i].startsWith("-") || COMMANDS.containsKey(args[i]) )) {
                normalized.add("localhost");
            }

            else if( (DOUBLE_DASH.matcher(current).matches() || PROCESS_OPT.matcher(current).matches() || CLUSTER_OPT.matcher(current).matches() || EXECUTOR_OPT.matcher(current).matches()) && !current.contains("=") ) {
                current += "=";
                current += ( i<args.length && isValue(args[i]) ? args[i++] : "true" );
                normalized.set(normalized.size()-1, current);
            }

            else if( current.equals("run") && i<args.length && args[i].equals("-") ) {
                i++;
                normalized.add("-stdin");
            }
        }

        return normalized;
    }

    private static boolean isValue( String x ) {
        if( isEmpty(x) ) return false;          // an empty string -> not a value
        if( x.length() == 1 ) return true;      // a single char is not an option -> value true
        return !x.startsWith("-") || isNumber(x) || x.contains(" ");
    }

    // same as Groovy's String.isNumber()
    private static boolean isNumber(String x) {
        try {
            new BigDecimal(x.trim());
            return true;
        }
        catch( NumberFormatException e ) {
            return false;
        }
    }

    /**
     * Find a command by name (not alias), creating and registering it if needed
     */
    public CmdBase findCommand( String cmdName ) {
        final CmdBase result = findCommand0(cmdName);
        if( result != null || !COMMANDS.containsKey(cmdName) )
            return result;
        final CmdBase cmd = createCommand(cmdName);
        if( cmd != null )
            register(cmd);
        return cmd;
    }

    public void usage() {
        usage(null);
    }

    /**
     * Print the usage string for the given command - or -
     * the main program usage string if not command is specified
     *
     * @param command The command for which get help or {@code null}
     */
    public void usage(String command) {

        // only the requested command is needed to print its usage
        if( !isEmpty(command) ) {
            if( findCommand(command) == null ) {
                System.out.println("Asking help for unknown command: " + command);
                return;
            }

            jcommander.usage(command);
            return;
        }

        System.out.println("Usage: nextflow [options] COMMAND [arg...]\n");
        printOptions(CliOptions.class);
        printCommands(commandDescriptions());
    }

    /**
     * The descriptions of all enabled commands, read from the command classes
     * so that the commands don't need to be created
     */
    static Map<String,String> commandDescriptions() {
        final Map<String,String> result = new LinkedHashMap<>();
        for( String name : COMMANDS.keySet() ) {
            if( isEnabled(name) )
                result.put(name, description(commandClass(name)));
        }
        return result;
    }

    private static String description(Class<?> type) {
        final Parameters annot = type.getAnnotation(Parameters.class);
        return annot != null ? annot.commandDescription() : null;
    }

    private record OptionDoc(String[] names, String description) {}

    protected void printOptions(Class<?> clazz) {
        final List<OptionDoc> params = new ArrayList<>();
        for( Field f : clazz.getDeclaredFields() ) {
            final Parameter p = f.getAnnotation(Parameter.class);
            if( p != null ) {
                if( !p.hidden() && !isEmpty(p.description()) && p.names().length > 0 )
                    params.add(new OptionDoc(p.names(), p.description()));
                continue;
            }
            final DynamicParameter d = f.getAnnotation(DynamicParameter.class);
            if( d != null && !d.hidden() && !isEmpty(d.description()) && d.names().length > 0 )
                params.add(new OptionDoc(d.names(), d.description()));
        }

        params.sort(Comparator.comparing((OptionDoc it) -> it.names()[0]));

        System.out.println("Options:");
        for( OptionDoc p : params ) {
            System.out.println("  " + String.join(", ", p.names()));
            System.out.println("     " + p.description());
        }
    }

    protected void printCommands(Map<String,String> descriptions) {
        System.out.println("\nCommands:");

        int len = 0;
        final Map<String,String> all = new TreeMap<>();
        for( Map.Entry<String,String> it : descriptions.entrySet() ) {
            final String name = it.getKey();
            final String description = it.getValue();
            if( !isEmpty(description) ) {
                all.put(name, description);
                if( name.length()>len ) len = name.length();
            }
        }

        for( Map.Entry<String,String> entry : all.entrySet() ) {
            System.out.print("  ");
            System.out.print(padRight(entry.getKey(), len));
            System.out.print("   ");
            System.out.println(entry.getValue());
        }
        System.out.println("");
    }

    public Launcher command( String... args ) {
        /*
         * CLI argument parsing
         */
        try {
            parseMainArgs(args);
            CliLogger.configure(loggerOptions(), daemonMode);
        }
        catch( ParameterException e ) {
            // print command line parsing errors
            // note: use system.err.println since if an exception is raised
            //       parsing the cli params the logging is not configured
            System.err.println(e.getMessage() + " -- Check the available commands and options and syntax with 'help'");
            System.exit(1);

        }
        catch ( AbortOperationException e ) {
            final String msg = isEmpty(e.getMessage()) ? "Unknown abort reason" : e.getMessage();
            System.err.println(formatErrMessage(msg, e));
            System.exit(1);
        }
        catch( Throwable e ) {
            e.printStackTrace(System.err);
            System.exit(1);
        }
        return this;
    }

    protected LoggerOptions loggerOptions() {
        final LoggerOptions result = new LoggerOptions();
        result.setAnsiLog(options.getAnsiLog());
        result.setBackground(options.getBackground());
        result.setDebug(options.getDebug());
        result.setLogFile(options.getLogFile());
        result.setQuiet(options.getQuiet());
        result.setSyslog(options.getSyslog());
        result.setTrace(options.getTrace());
        return result;
    }

    protected void checkForHelp() {
        if( options.getHelp() || command == null || command.getHelp() ) {
            if( command instanceof UsageAware ) {
                ((UsageAware) command).usage();
                // reset command to null to skip default execution
                command = null;
                return;
            }

            // print the usage of the current command, as the `help` command would do
            if( command != null ) {
                usage(command.getName());
                command = null;
                return;
            }

            // replace the current command with the `help` command
            command = findCommand(CmdHelp.NAME);
        }

    }

    /**
     * Launch the pipeline execution
     */
    public int run() {

        /*
         * setup environment
         */
        setupEnvironment();

        /*
         * Real execution starts here
         */
        try {
            log.debug("$> " + StringUtils.redactUserInfo(StringUtils.stripSecrets(cliString)));

            // -- print out the version number, then exit
            if ( options.getVersion() ) {
                System.out.println(getVersion(fullVersion));
                return 0;
            }

            // -- print out the program help, then exit
            checkForHelp();

            // launch the command
            if( command != null )
                command.run();

            if( log.isTraceEnabled())
                log.trace("Exit\n" + SysHelper.dumpThreads());
            return 0;
        }

        catch( Throwable e ) {
            return handleError(e);
        }

    }

    // Groovy code can throw checked exceptions without declaring them, so they are matched here
    private int handleError(Throwable e) {
        if( e instanceof ExitException ee ) {
            // early termination requested by the pipeline script via `exit()`
            // -- the message (if any) was already reported by `exit()`
            return ee.getExitCode();
        }

        if( e instanceof AbortRunException ) {
            return 1;
        }

        if( e instanceof AbortOperationException ) {
            final String message = e.getMessage();
            if( !isEmpty(message) )
                System.err.println(formatErrMessage(message, e));
            log.debug("Operation aborted", e.getCause() != null ? e.getCause() : e);
            return 1;
        }

        if( e instanceof GitAPIException ) {
            System.err.println(isEmpty(e.getMessage()) ? e.toString() : e.getMessage());
            log.debug("Operation aborted", e.getCause() != null ? e.getCause() : e);
            return 1;
        }

        if( e instanceof ConfigParseException )  {
            if( NF.isSyntaxParserV2() ) {
                log.error(e.getMessage(), e);
            }
            else {
                String message = e.getMessage();
                if( e.getCause() != null && !isEmpty(e.getCause().getMessage()) ) {
                    message += "\n\n" + Bolts.indent(e.getCause().getMessage(), "  ");
                }
                log.error(message, e.getCause() != null ? e.getCause() : e);
            }
            return 1;
        }

        if( e instanceof ScriptCompilationException ) {
            log.error(e.getMessage(), e);
            return 1;
        }

        if( e instanceof ScriptRuntimeException || e instanceof IllegalArgumentException ) {
            log.error(e.getMessage(), e);
            return 1;
        }

        if( e instanceof IOException ) {
            log.error(e.getMessage(), e);
            return 1;
        }

        log.error("@unknown", e);
        return 1;
    }

    /**
     * set up environment and system properties. It checks the following
     * environment variables:
     * <li>http_proxy</li>
     * <li>https_proxy</li>
     * <li>ftp_proxy</li>
     * <li>HTTP_PROXY</li>
     * <li>HTTPS_PROXY</li>
     * <li>FTP_PROXY</li>
     * <li>NO_PROXY</li>
     */
    private void setupEnvironment() {

        final Map<String,String> env = System.getenv();
        // resolve the http/https/ftp egress proxy from the environment and install it into the JVM
        // (system properties, default authenticator, Basic-over-CONNECT tunnelling); the resolution
        // lives in the shared io.seqera:lib-util-net library - see ProxyConfig.setupFromEnvironment
        ProxyConfig.setupFromEnvironment(env);

        setHttpClientProperties(env);
    }

    public static void setHttpClientProperties(Map<String,String> env) {
        // Set the httpclient connection pool timeout to 10 seconds.
        // This required because the default is 20 minutes, which cause the error
        // "HTTP/1.1 header parser received no bytes" when in some circumstances
        // https://github.com/nextflow-io/nextflow/issues/3983#issuecomment-1702305137
        System.setProperty("jdk.httpclient.keepalive.timeout", env.getOrDefault("NXF_JDK_HTTPCLIENT_KEEPALIVE_TIMEOUT","10"));
        if( !isEmpty(env.get("NXF_JDK_HTTPCLIENT_CONNECTIONPOOLSIZE")) )
            System.setProperty("jdk.httpclient.connectionPoolSize", env.get("NXF_JDK_HTTPCLIENT_CONNECTIONPOOLSIZE"));
    }

    /**
     * Hey .. Nextflow starts here!
     *
     * @param args The program options as specified by the user on the CLI
     */
    public static void main(String... args)  {
        // preserve Groovy 4 file/path truthiness (non-null is truthy even if the file doesn't exist)
        // must be set before any Groovy file truthiness check -- see GROOVY-11996
        System.setProperty("groovy.truth.file.exists.enabled", "false");
        CliLogger.bootstrap();
        final int status = new Launcher() .command(args) .run();
        if( status != 0 )
            System.exit(status);
    }

    public static String getVersion() {
        return getVersion(false);
    }

    /**
     * Print the application version number
     * @param full When {@code true} prints full version number including build timestamp
     * @return The version number string
     */
    public static String getVersion(boolean full) {
        return full
            ? getSplash()
            : APP_NAME + " version " + BuildInfo.getVersion() + "." + BuildInfo.getBuildNum();
    }

    /**
     * The application 'logo'. Built on demand because formatting the build
     * timestamp has a noticeable startup cost.
     */
    public static String getSplash() {
        return "\n"
            + "      N E X T F L O W\n"
            + "      version " + BuildInfo.getVersion() + " build " + BuildInfo.getBuildNum() + "\n"
            + "      created " + BuildInfo.getTimestampUTC() + " " + BuildInfo.getTimestampDelta() + "\n"
            + "      cite doi:10.1038/nbt.3820\n"
            + "      http://nextflow.io\n";
    }

    /**
     * Append the script location to the error message, when the error was raised by a script.
     */
    private static String formatErrMessage(String message, Throwable e) {
        return ScriptFrames.isScriptError(e) ? LoggerHelper.formatErrMessage(message, e) : message;
    }

    private static boolean isEmpty(String str) {
        return str == null || str.isEmpty();
    }

    private static boolean isEmpty(List<?> list) {
        return list == null || list.isEmpty();
    }

    private static String orElse(String value, String defValue) {
        return isEmpty(value) ? defValue : value;
    }

    private static String padRight(String str, int len) {
        return str.length() >= len ? str : str + " ".repeat(len - str.length());
    }

}
