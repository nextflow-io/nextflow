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

import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import com.beust.jcommander.DynamicParameter;
import com.beust.jcommander.Parameter;
import nextflow.SysEnv;
import nextflow.exception.AbortOperationException;
import org.fusesource.jansi.Ansi;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

/**
 * Main application command line options
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
public class CliOptions {

    private static final Logger log = LoggerFactory.getLogger(CliOptions.class);

    /**
     * The packages to debug
     */
    @Parameter(hidden = true, names="-debug")
    private List<String> debug;

    @Parameter(names={"-log"}, description = "Set nextflow log file path")
    private String logFile;

    @Parameter(names={"-c","-config"}, description = "Add the specified file to configuration set")
    private List<String> userConfig;

    @Parameter(names={"-config-ignore-includes"}, description = "Disable the parsing of config includes")
    private boolean ignoreConfigIncludes;

    @Parameter(names={"-C"}, description = "Use the specified configuration file(s) overriding any defaults")
    private List<String> config;

    /**
     * the packages to trace
     */
    @Parameter(names="-trace", description = "Enable trace level logging for the specified package name - multiple packages can be provided separating them with a comma e.g. '-trace nextflow,io.seqera'")
    private List<String> trace;

    /**
     * Enable syslog appender
     */
    @Parameter(names = {"-syslog"}, description = "Send logs to syslog server (eg. localhost:514)" )
    private String syslog;

    /**
     * Print out the version number and exit
     */
    @Parameter(names = {"-v","-version"}, description = "Print the program version")
    private boolean version;

    /**
     * Print out the 'help' and exit
     */
    @Parameter(names = {"-h","-help"}, description = "Print this help", help = true)
    private boolean help;

    @Parameter(names = {"-q","-quiet"}, description = "Do not print information messages" )
    private boolean quiet;

    @Parameter(names = {"-bg"}, description = "Execute nextflow in background", arity = 0)
    private boolean background;

    @DynamicParameter(names = {"-D"}, description = "Set JVM properties" )
    private Map<String,String> jvmOpts = new LinkedHashMap<>();

    @Parameter(names = {"-self-update"}, description = "Update nextflow to the latest version", arity = 0, hidden = true)
    private boolean selfUpdate;

    @Parameter(names={"-remote-debug"}, description = "Enable JVM interactive remote debugging (experimental)")
    private boolean remoteDebug;

    private Boolean ansiLog;

    public List<String> getDebug() { return debug; }
    public void setDebug(List<String> value) { this.debug = value; }

    public String getLogFile() { return logFile; }
    public void setLogFile(String value) { this.logFile = value; }

    public List<String> getUserConfig() { return userConfig; }
    public void setUserConfig(List<String> value) { this.userConfig = value; }

    public boolean getIgnoreConfigIncludes() { return ignoreConfigIncludes; }
    public boolean isIgnoreConfigIncludes() { return ignoreConfigIncludes; }
    public void setIgnoreConfigIncludes(boolean value) { this.ignoreConfigIncludes = value; }

    public List<String> getConfig() { return config; }
    public void setConfig(List<String> value) { this.config = value; }

    public List<String> getTrace() { return trace; }
    public void setTrace(List<String> value) { this.trace = value; }

    public String getSyslog() { return syslog; }
    public void setSyslog(String value) { this.syslog = value; }

    public boolean getVersion() { return version; }
    public boolean isVersion() { return version; }
    public void setVersion(boolean value) { this.version = value; }

    public boolean getHelp() { return help; }
    public boolean isHelp() { return help; }
    public void setHelp(boolean value) { this.help = value; }

    public boolean getQuiet() { return quiet; }
    public boolean isQuiet() { return quiet; }
    public void setQuiet(boolean value) { this.quiet = value; }

    public boolean getBackground() { return background; }
    public boolean isBackground() { return background; }
    public void setBackground(boolean value) { this.background = value; }

    public Map<String,String> getJvmOpts() { return jvmOpts; }
    public void setJvmOpts(Map<String,String> value) { this.jvmOpts = value; }

    public boolean getSelfUpdate() { return selfUpdate; }
    public boolean isSelfUpdate() { return selfUpdate; }
    public void setSelfUpdate(boolean value) { this.selfUpdate = value; }

    public boolean getRemoteDebug() { return remoteDebug; }
    public boolean isRemoteDebug() { return remoteDebug; }
    public void setRemoteDebug(boolean value) { this.remoteDebug = value; }

    public void setAnsiLog(Boolean value) { this.ansiLog = value; }

    public boolean getAnsiLog() {
        if( ansiLog != null && ansiLog && quiet )
            throw new AbortOperationException("Command line options `quiet` and `ansi-log` cannot be used together");

        if( ansiLog != null )
            return ansiLog;

        if( background )
            return ansiLog = false;

        if( quiet )
            return ansiLog = false;

        final String env = SysEnv.get("NXF_ANSI_LOG");
        if( env != null && !env.isEmpty() ) try {
            return Boolean.parseBoolean(env);
        }
        catch (Exception e) {
            log.warn("Invalid boolean value for variable NXF_ANSI_LOG: " + env + " -- it must be 'true' or 'false'");
        }

        // Check NO_COLOR environment variable (https://no-color.org/)
        final String noColor = SysEnv.get("NO_COLOR");
        if( noColor != null && !noColor.isEmpty() ) {
            return ansiLog = false;
        }

        // Disable ANSI log in agent mode for plain, parseable output
        if( SysEnv.isAgentMode() ) {
            return ansiLog = false;
        }

        return Ansi.isEnabled();
    }

    public boolean hasAnsiLogFlag() {
        return Boolean.TRUE.equals(ansiLog) || "true".equals(SysEnv.get("NXF_ANSI_LOG"));
    }

}
