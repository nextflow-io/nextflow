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

import java.io.PrintStream;
import java.lang.management.ManagementFactory;
import java.net.InetAddress;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collection;
import java.util.List;
import java.util.Map;
import java.util.Properties;

import com.beust.jcommander.Parameter;
import com.beust.jcommander.Parameters;
import com.sun.management.OperatingSystemMXBean;
import nextflow.BuildInfo;
import nextflow.SysEnv;
import nextflow.file.FileHelper;
import nextflow.plugin.DefaultPlugins;
import nextflow.util.MemoryUnit;
import nextflow.util.StringUtils;
import nextflow.util.Threads;
import org.codehaus.groovy.util.ReleaseInfo;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

/**
 * CLI sub-command INFO
 *
 * The project info is printed by {@link CmdInfoProject}.
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Parameters(commandDescription = "Print project and system runtime information")
public class CmdInfo extends CmdBase {

    private static final Logger log = LoggerFactory.getLogger(CmdInfo.class);

    public static final String NAME = "info";

    private PrintStream out = System.out;

    @Parameter(description = "project name")
    private List<String> args;

    @Parameter(names="-d",description = "Show detailed information", arity = 0)
    private boolean detailed;

    @Parameter(names="-dd", hidden = true, arity = 0)
    private boolean moreDetailed;

    @Parameter(names="-o", description = "Output format, either: text (default), json, yaml")
    private String format;

    @Parameter(names={"-u","-check-updates"}, description = "Check for remote updates")
    private boolean checkForUpdates;

    @Parameter(names={"-hub"}, description = "Registry host of a registry pipeline")
    private String hubProvider;

    @Override
    public final String getName() { return NAME; }

    public PrintStream getOut() { return out; }
    public void setOut(PrintStream out) { this.out = out; }
    public List<String> getArgs() { return args; }
    public void setArgs(List<String> args) { this.args = args; }
    public boolean getDetailed() { return detailed; }
    public void setDetailed(boolean detailed) { this.detailed = detailed; }
    public boolean getMoreDetailed() { return moreDetailed; }
    public void setMoreDetailed(boolean moreDetailed) { this.moreDetailed = moreDetailed; }
    public String getFormat() { return format; }
    public void setFormat(String format) { this.format = format; }
    public boolean getCheckForUpdates() { return checkForUpdates; }
    public void setCheckForUpdates(boolean checkForUpdates) { this.checkForUpdates = checkForUpdates; }
    public String getHubProvider() { return hubProvider; }
    public void setHubProvider(String hubProvider) { this.hubProvider = hubProvider; }

    @Override
    public void run() {
        final int level = moreDetailed ? 2 : ( detailed ? 1 : 0 );
        if( args == null || args.isEmpty() ) {
            System.out.println(getInfo(level));
            return;
        }

        new CmdInfoProject(this, out, checkForUpdates, hubProvider).print(args.get(0), format, level);
    }

    private static final String BLANK = "  ";
    private static final String NEWLINE = "\n";

    public static String status() {
        return status(false);
    }

    public static String status(boolean detailed) {
        return getInfo( detailed ? 1 : 0, true );
    }

    private static String totMem(OperatingSystemMXBean os) {
        try {
            return new MemoryUnit(os.getTotalPhysicalMemorySize()).toString();
        }
        catch (Throwable t) {
            log.debug("Unable to fetch totalPhysicalMemorySize - " + messageOf(t));
            return "-";
        }
    }

    private static String freeMem(OperatingSystemMXBean os) {
        try {
            return new MemoryUnit(os.getFreePhysicalMemorySize()).toString();
        }
        catch (Throwable t) {
            log.debug("Unable to fetch freePhysicalMemorySize - " + messageOf(t));
            return "-";
        }
    }

    private static String totSwap(OperatingSystemMXBean os) {
        try {
            return new MemoryUnit(os.getTotalSwapSpaceSize()).toString();
        }
        catch (Throwable t) {
            log.debug("Unable to fetch totalSwapSpaceSize - " + messageOf(t));
            return "-";
        }
    }

    private static String freeSwap(OperatingSystemMXBean os) {
        try {
            return new MemoryUnit(os.getFreeSwapSpaceSize()).toString();
        }
        catch (Throwable t) {
            log.debug("Unable to fetch freeSwapSpaceSize - " + messageOf(t));
            return "-";
        }
    }

    private static String messageOf(Throwable t) {
        return t.getMessage() != null && !t.getMessage().isEmpty() ? t.getMessage() : t.toString();
    }

    public static String getInfo(int level) {
        return getInfo(level, false);
    }

    /**
     * @return A string containing some system runtime information
     */
    public static String getInfo(int level, boolean printProc) {

        final Properties props = System.getProperties();
        final StringBuilder result = new StringBuilder();
        result.append(BLANK).append("Version: " + BuildInfo.getVersion() + " build " + BuildInfo.getBuildNum()).append(NEWLINE);
        result.append(BLANK).append("Created: " + BuildInfo.getTimestampUTC() + " " + BuildInfo.getTimestampDelta()).append(NEWLINE);
        result.append(BLANK).append("System: " + props.get("os.name") + " " + props.get("os.version")).append(NEWLINE);
        // same as GroovySystem.getVersion(), without initializing the Groovy runtime
        result.append(BLANK).append("Runtime: Groovy " + ReleaseInfo.getVersion() + " on " + System.getProperty("java.vm.name") + " " + props.get("java.runtime.version")).append(NEWLINE);
        result.append(BLANK).append("Encoding: " + System.getProperty("file.encoding") + " (" + System.getProperty("sun.jnu.encoding") + ")").append(NEWLINE);

        if( printProc ) {
            final OperatingSystemMXBean os = (OperatingSystemMXBean) ManagementFactory.getOperatingSystemMXBean();
            result.append(BLANK).append("Process: " + ManagementFactory.getRuntimeMXBean().getName() + " ").append(getLocalAddress()).append(NEWLINE);
            result.append(BLANK).append("CPUs: " + os.getAvailableProcessors() + " - Mem: " + totMem(os) + " (" + freeMem(os) + ") - Swap: " + totSwap(os) + " (" + freeSwap(os) + ")");
            if( Threads.useVirtual() )
                result.append(" - Virtual threads ON");
        }

        if( level == 0  )
            return result.toString();

        final List<String> args = ManagementFactory.getRuntimeMXBean().getInputArguments();

        // file system
        result.append(BLANK).append("File systems: ");
        result.append(String.join(", ", FileHelper.getProviderSchemes()));
        result.append(NEWLINE);

        // plugins
        result.append(BLANK).append("Core plugins: ");
        result.append(DefaultPlugins.INSTANCE.toSortedString(", "));
        result.append(NEWLINE);

        // JVM options
        result.append(BLANK).append("JVM opts:").append(NEWLINE);
        for( String entry : args ) {
            int p = entry.indexOf('=');
            if( p!=-1 ) {
                final String key = entry.substring(0,p);
                final String value = entry.substring(p+1);
                dump(key,value,2, result);
            }
            else {
                dump(entry,null,2, result);
            }
        }

        // Env
        result.append(BLANK).append("Environment:").append(NEWLINE);
        final Map<String,String> env = SysEnv.get();
        final List<String> entries = new ArrayList<>(env.keySet());
        entries.sort(null);
        for( String key : entries ) {
            if( key.startsWith("NXF_") || level>1 ) {
                final String value = StringUtils.isSensitiveName(key) ? "[secret]" : env.get(key);
                dump(  key, value, 2, result );
            }
        }

        // java properties
        if( level>1 ) {
            result.append(BLANK).append("Properties:").append(NEWLINE);
            final List<String> names = new ArrayList<>();
            for( Object key : System.getProperties().keySet() )
                names.add((String) key);
            names.sort(null);
            for( String key : names ) {
                if( key.equals("java.class.path") ) continue;
                dump( key, System.getProperties().get(key), 2, result );
            }
        }

        // Class path
        dump("Class-path" , System.getProperty("java.class.path"), 1, result);

        // final string
        return result.toString();
    }

    private static boolean isPathKey(String key) {
        return key.endsWith("PATH") || key.equals("PERL5LIB") || key.contains(".path") || key.contains("-path") || key.contains(".dir");
    }

    private static void dump(String key, Object value, int indent, StringBuilder result) {

        if( value instanceof String str && str.contains(":") && isPathKey(key) ) {
            value = Arrays.asList(str.split(":"));
        }
        else if( value instanceof Object[] array ) {
            value = Arrays.asList(array);
        }

        if ( value instanceof Collection<?> items ) {
            blanks(indent, result);
            result.append(key).append(indent==1 ? ":" : "=");
            for( Object item : items ) {
                result.append(NEWLINE);
                blanks(indent+1, result);
                result.append(item);
            }
        }
        else if( isTruthy(value) ) {
            blanks(indent, result);
            result.append(key).append(indent==1 ? ":" : "=");
            if( "\n".equals(value) ) {
                result.append("\\n");
            }
            else if( "\r".equals(value) ) {
                result.append("\\r");
            }
            else if( "\n\r".equals(value) ) {
                result.append("\\n\\r");
            }
            else if( "\r\n".equals(value) ) {
                result.append("\\r\\n");
            }
            else {
                result.append(value);
            }
        }
        else if( key != null && !key.isEmpty() ) {
            blanks(indent, result);
            result.append(key);
        }
        result.append(NEWLINE);
    }

    // Groovy truth for the values that can be dumped (strings and properties)
    private static boolean isTruthy(Object value) {
        if( value == null )
            return false;
        if( value instanceof CharSequence str )
            return !str.isEmpty();
        if( value instanceof Boolean b )
            return b;
        if( value instanceof Number n )
            return n.doubleValue() != 0;
        return true;
    }

    private static void blanks( int n, StringBuilder result ) {
        for( int i=0; i<n; i++ ) {
            result.append(BLANK);
        }
    }

    /**
     * @return A string holding the local host name and address used for logging
     */
    private static String getLocalAddress() {
        try {
            return "[" + InetAddress.getLocalHost().getHostAddress() + "]";
        }
        catch(Exception e) {
            return null;
        }
    }
}
