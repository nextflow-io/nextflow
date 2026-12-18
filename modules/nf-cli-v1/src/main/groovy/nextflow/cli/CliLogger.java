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
import java.util.ArrayList;
import java.util.Iterator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.StringTokenizer;
import java.util.concurrent.atomic.AtomicBoolean;

import ch.qos.logback.classic.Level;
import ch.qos.logback.classic.LoggerContext;
import ch.qos.logback.classic.encoder.PatternLayoutEncoder;
import ch.qos.logback.classic.net.SyslogAppender;
import ch.qos.logback.classic.spi.ILoggingEvent;
import ch.qos.logback.core.Appender;
import ch.qos.logback.core.AppenderBase;
import ch.qos.logback.core.ConsoleAppender;
import ch.qos.logback.core.CoreConstants;
import ch.qos.logback.core.FileAppender;
import ch.qos.logback.core.LayoutBase;
import ch.qos.logback.core.encoder.LayoutWrappingEncoder;
import ch.qos.logback.core.filter.Filter;
import ch.qos.logback.core.joran.spi.NoAutoStart;
import ch.qos.logback.core.rolling.FixedWindowRollingPolicy;
import ch.qos.logback.core.rolling.RollingFileAppender;
import ch.qos.logback.core.rolling.TriggeringPolicyBase;
import ch.qos.logback.core.spi.FilterReply;
import ch.qos.logback.core.util.FileSize;
import nextflow.Global;
import nextflow.Session;
import nextflow.SysEnv;
import nextflow.trace.LogObserver;
import nextflow.util.LoggerHelper;
import nextflow.util.LoggerState;
import nextflow.util.LoggerOptions;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

import static nextflow.Const.MAIN_PACKAGE;

/**
 * Setup the logging subsystem for the CLI.
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
public class CliLogger {

    private static CliLogger INSTANCE;

    private final LoggerOptions opts;

    private boolean rolling = false;

    private String syslog;

    private boolean daemon = false;

    private final Map<String,Level> packages = new LinkedHashMap<>();

    private final LoggerContext loggerContext;

    private Appender<ILoggingEvent> consoleAppender;

    private Appender<ILoggingEvent> syslogAppender;

    private Appender<ILoggingEvent> fileAppender;

    CliLogger(LoggerOptions opts) {
        this.opts = opts;
        this.loggerContext = (LoggerContext) LoggerFactory.getILoggerFactory();
    }

    CliLogger setRolling( boolean value ) {
        this.rolling = value;
        return this;
    }

    CliLogger setSyslog( String value ) {
        if( !isEmpty(value) ) {
            this.syslog = value;
        }
        return this;
    }

    CliLogger setDaemon( boolean value ) {
        this.daemon = value;
        return this;
    }

    private boolean containsClassName(List<String> debug, List<String> trace, String prefix) {
        for( String it : debug ) {
            if( it.startsWith(prefix) ) return true;
        }
        for( String it : trace ) {
            if( it.startsWith(prefix) ) return true;
        }
        return false;
    }

    private void setQuiet0(boolean quiet) {
        packages.put(MAIN_PACKAGE, quiet ? Level.ERROR : Level.INFO);
    }

    CliLogger setup() {
        final String logFileName = !isEmpty(opts.getLogFile()) ? opts.getLogFile() : System.getenv("NXF_LOG_FILE");
        LoggerState.setLogFileName(logFileName);

        final boolean quiet = opts.getQuiet();
        final List<String> debugConf = !isEmpty(opts.getDebug()) ? opts.getDebug() : new ArrayList<>();
        final List<String> traceConf = !isEmpty(opts.getTrace()) ? opts.getTrace() : tokenize(System.getenv("NXF_TRACE"), ", ");

        // Reset all the logger
        final ch.qos.logback.classic.Logger root = loggerContext.getLogger("ROOT");
        root.detachAndStopAllAppenders();

        // -- define the console appender
        setQuiet0(quiet);

        // -- add the S3 uploader by default
        if( !containsClassName(debugConf,traceConf, "nextflow.cloud.aws.nio") )
            debugConf.add("nextflow.cloud.aws.nio");
        if( !containsClassName(debugConf,traceConf, "io.seqera") )
            debugConf.add("io.seqera");

        for( String it : debugConf ) {
            packages.put(it, Level.DEBUG);
        }
        for( String it : traceConf ) {
            packages.put(it, Level.TRACE);
        }

        // -- the console appender
        this.consoleAppender = createConsoleAppender();

        // -- the syslog appender
        this.syslogAppender = createSyslogAppender();

        // -- the file appender
        this.fileAppender = rolling ? createRollingAppender(logFileName) : createFileAppender(logFileName);

        // -- configure the ROOT logger
        root.setLevel(Level.INFO);
        if( fileAppender != null )
            root.addAppender(fileAppender);
        if( consoleAppender != null )
            root.addAppender(consoleAppender);
        if( syslogAppender != null )
            root.addAppender(syslogAppender);

        // -- main package logger
        final Level mainLevel = packages.get(MAIN_PACKAGE) == Level.TRACE ? Level.TRACE : Level.DEBUG;
        final ch.qos.logback.classic.Logger logger = createLogger(MAIN_PACKAGE, mainLevel);

        // -- set AWS lib level to WARN to reduce noise in the log file
        final String AWS = "software.amazon";
        if( !debugConf.contains(AWS) && !traceConf.contains(AWS)) {
            createLogger(AWS, Level.WARN);
        }
        // -- patch jgit warn
        final String JGIT = "org.eclipse.jgit.util.FS";
        if( !debugConf.contains(JGIT) && !traceConf.contains(JGIT)) {
            createLogger(JGIT, Level.ERROR);
        }

        // -- debug packages specified by the user
        for( String clazz : debugConf ) {
            createLogger(clazz, Level.DEBUG);
        }
        // -- trace packages specified by the user
        for( String clazz : traceConf ) {
            createLogger(clazz, Level.TRACE);
        }

        if( consoleAppender == null )
            logger.debug("Console appender: disabled");

        return this;
    }

    private ch.qos.logback.classic.Logger createLogger(String clazz, Level level ) {
        final ch.qos.logback.classic.Logger logger = loggerContext.getLogger( clazz );
        logger.setLevel(level);
        logger.setAdditive(false);
        if( fileAppender != null )
            logger.addAppender(fileAppender);
        if( consoleAppender != null )
            logger.addAppender(consoleAppender);
        if( syslogAppender != null )
            logger.addAppender(syslogAppender);

        return logger;
    }

    private Appender<ILoggingEvent> createConsoleAppender() {

        final Appender<ILoggingEvent> result = daemon && opts.getBackground()
                ? null
                : ((opts.getAnsiLog() || SysEnv.isAgentMode()) ? new CaptureAppender() : new ConsoleAppender<ILoggingEvent>());
        if( result != null )  {
            final ConsoleLoggerFilter filter = new ConsoleLoggerFilter( packages );
            filter.setContext(loggerContext);
            filter.start();

            result.setContext(loggerContext);
            if( result instanceof ConsoleAppender<ILoggingEvent> console ) {
                console.setTarget(opts.getBackground() ? "System.out" : "System.err");
                final LayoutWrappingEncoder<ILoggingEvent> encoder = new LayoutWrappingEncoder<>();
                encoder.setLayout(new PrettyConsoleLayout());
                console.setEncoder(encoder);
            }
            result.addFilter(filter);
            result.start();
        }

        return result;
    }

    private SyslogAppender createSyslogAppender() {
        final SyslogAppender result = !isEmpty(syslog) ? new SyslogAppender() : null;
        if( result != null )  {
            // Multiple settings were sent or its just the hostname
            final List<String> conf = syslog.contains(":") ? tokenize(syslog, ":") : List.of(syslog);
            final String sysLogHost = conf.get(0);
            final int sysLogPort = conf.size() > 1 && !isEmpty(conf.get(1)) ? Integer.parseInt(conf.get(1).trim()) : 514;
            final String sysLogFacility = conf.size() > 2 && !isEmpty(conf.get(2)) ? conf.get(2) : "LOCAL0";
            result.setSyslogHost(sysLogHost);
            result.setPort(sysLogPort);
            result.setFacility(sysLogFacility);
            result.setSuffixPattern("nextflow: %-5level [%thread] %logger{0} - %msg");
            result.setContext(loggerContext);
            result.setThrowableExcluded(false);
            result.setStackTracePattern("\t");
            result.start();
        }

        return result;
    }

    private RollingFileAppender<ILoggingEvent> createRollingAppender(String logFileName) {

        final RollingFileAppender<ILoggingEvent> result = !isEmpty(logFileName) ? new RollingFileAppender<ILoggingEvent>() : null;
        if( result != null ) {
            result.setFile(logFileName);

            final FixedWindowRollingPolicy rollingPolicy = new FixedWindowRollingPolicy( );
            rollingPolicy.setFileNamePattern(logFileName + ".%i");
            rollingPolicy.setContext(loggerContext);
            rollingPolicy.setParent(result);
            rollingPolicy.setMinIndex(1);
            rollingPolicy.setMaxIndex(9);
            rollingPolicy.start();

            result.setRollingPolicy(rollingPolicy);
            result.setEncoder(createEncoder());
            result.setContext(loggerContext);
            result.setTriggeringPolicy(new RollOnStartupPolicy<ILoggingEvent>());
            result.getTriggeringPolicy().start();
            result.start();
        }

        return result;
    }

    private FileAppender<ILoggingEvent> createFileAppender(String logFileName) {

        final FileAppender<ILoggingEvent> result = !isEmpty(logFileName) ? new FileAppender<ILoggingEvent>() : null;
        if( result != null ) {
            result.setFile(logFileName);
            result.setEncoder(createEncoder());
            result.setContext(loggerContext);
            result.setBufferSize(FileSize.valueOf("64KB"));
            result.start();
        }

        return result;
    }

    private PatternLayoutEncoder createEncoder() {
        final PatternLayoutEncoder result = new PatternLayoutEncoder();
        result.setPattern("%d{MMM-dd HH:mm:ss.SSS} [%t] %-5level %logger{36} - %msg%n");
        result.setContext(loggerContext);
        result.start();
        return result;
    }

    /**
     * Configure the underlying logging subsystem. The logging information are saved
     * in a file named '.nextflow.log' in the current path, plus to the terminal console.
     * <p>
     *     By default only the INFORMATION level logging messages are visualized to the console,
     *     instead in the file are saved the DEBUG level messages.
     */
    public static void configure(LoggerOptions opts, boolean daemon) {
        INSTANCE = new CliLogger(opts)
                .setDaemon(daemon)
                .setRolling(true)
                .setSyslog(opts.getSyslog())
                .setup();
    }

    public static void setQuiet(boolean quiet) {
        if( INSTANCE==null )
            throw new IllegalStateException("Method 'CliLogger.setQuiet' must be called after the invocation of 'CliLogger.configure'");
        INSTANCE.setQuiet0(quiet);
    }

    /**
     * Setup a minimal logger that redirect log events to stderr only used during app bootstrap
     */
    public static void bootstrap() {
        final LoggerContext context = (LoggerContext) LoggerFactory.getILoggerFactory();

        // Reset the logger context (this clears any existing loggers)
        context.reset();

        // Create a console appender that writes to stderr
        final ConsoleAppender<ILoggingEvent> consoleAppender = new ConsoleAppender<>();
        consoleAppender.setContext(context);
        consoleAppender.setTarget("System.err");

        // Set a simple pattern for the log output
        final PatternLayoutEncoder encoder = new PatternLayoutEncoder();
        encoder.setContext(context);
        encoder.setPattern("%d{HH:mm:ss.SSS} %-5level - %msg%n");
        encoder.start();

        // Attach the encoder to the appender
        consoleAppender.setEncoder(encoder);
        consoleAppender.start();

        // Get the root logger and set its level to DEBUG
        final ch.qos.logback.classic.Logger rootLogger = context.getLogger(Logger.ROOT_LOGGER_NAME);
        rootLogger.addAppender(consoleAppender);
        rootLogger.setLevel(Level.DEBUG);
    }

    /*
     * Filters the logging event based on the level assigned to a specific 'package'
     */
    static class ConsoleLoggerFilter extends Filter<ILoggingEvent> {

        private final Map<String,Level> allLevels;
        private final Set<String> packages;
        private final int len;

        ConsoleLoggerFilter( Map<String,Level> levels )  {
            this.allLevels = levels;
            this.packages = levels.keySet();
            this.len = packages.size();
        }

        @Override
        public FilterReply decide(ILoggingEvent event) {

            if (!isStarted()) {
                return FilterReply.NEUTRAL;
            }

            // print to console only the very first error log and ignore the others
            if( LoggerState.isAborted() && event.getLevel()==Level.ERROR && LoggerState.getErrCount().getAndIncrement()>0 )
                return FilterReply.DENY;

            final String logger = event.getLoggerName();
            final Level level = event.getLevel();
            final Iterator<String> keys = packages.iterator();
            for( int i=0; i<len && keys.hasNext(); i++ ) {
                final String key = keys.next();
                if ( logger.startsWith(key) && level.isGreaterOrEqual(Level.INFO) && level.isGreaterOrEqual(allLevels.get(key)) ) {
                    return FilterReply.NEUTRAL;
                }
            }

            return FilterReply.DENY;
        }
    }

    /**
     * Format a logging event. Errors are formatted by {@link LoggerHelper#fmtEvent}.
     */
    static String fmtEvent(ILoggingEvent event, boolean newLine) {
        if( event.getLevel() == Level.ERROR )
            return LoggerHelper.fmtEvent(event, (Session) Global.getSession(), newLine);

        final StringBuilder buffer = new StringBuilder(512);
        if( event.getLevel() == Level.INFO ) {
            buffer.append(event.getFormattedMessage());
        }
        else {
            buffer
                    .append( event.getLevel().toString() ) .append(": ")
                    .append(event.getFormattedMessage());
        }

        if( newLine )
            buffer.append(CoreConstants.LINE_SEPARATOR);

        return buffer.toString();
    }

    /*
     * Do not print INFO level prefix, used to print logging information
     * to the application stdout
     */
    private static class PrettyConsoleLayout extends LayoutBase<ILoggingEvent> {

        @Override
        public String doLayout(ILoggingEvent event) {
            return fmtEvent(event, true);
        }
    }

    /**
     * Trigger a new log file on application start-up
     *
     * See here http://stackoverflow.com/a/2647471/395921
     */
    @NoAutoStart
    static class RollOnStartupPolicy<E> extends TriggeringPolicyBase<E> {

        private final AtomicBoolean firstTime = new AtomicBoolean(true);

        @Override
        public boolean isTriggeringEvent(File activeFile, E event) {

            if ( !firstTime.get() ) { // fast path
                return false;
            }

            if (firstTime.getAndSet(false) && activeFile.length() > 0 ) {
                return true;
            }
            return false;
        }

    }

    /**
     * Capture logging events and forward them to. This is only used when
     * ANSI interactive logging or agent logging is enabled
     */
    private static class CaptureAppender extends AppenderBase<ILoggingEvent> {

        @Override
        protected void append(ILoggingEvent event) {
            try {
                final Session session = (Session) Global.getSession();
                final String message = fmtEvent(event, false);

                final LogObserver observer = session != null ? session.getLogObserver() : null;
                if( observer != null ) {
                    if( !observer.getStarted() || observer.getStopped() )
                        System.err.println(message);
                    else if( event.getMarkerList() != null && event.getMarkerList().contains(LoggerState.STICKY) )
                        observer.appendSticky(message);
                    else if( event.getLevel()==Level.ERROR )
                        observer.appendError(message);
                    else if( event.getLevel()==Level.WARN )
                        observer.appendWarning(message);
                    else
                        observer.appendInfo(message);
                }
                else {
                    System.err.println(message);
                }
            }
            catch (Throwable e) {
                e.printStackTrace();
            }

        }
    }

    private static boolean isEmpty(String str) {
        return str == null || str.isEmpty();
    }

    private static boolean isEmpty(List<?> list) {
        return list == null || list.isEmpty();
    }

    // same as Groovy's String.tokenize(delimiters)
    private static List<String> tokenize(String str, String delimiters) {
        final List<String> result = new ArrayList<>();
        if( str == null )
            return result;
        final StringTokenizer tokenizer = new StringTokenizer(str, delimiters);
        while( tokenizer.hasMoreTokens() )
            result.add(tokenizer.nextToken());
        return result;
    }
}
