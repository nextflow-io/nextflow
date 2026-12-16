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

package nextflow.util;

import java.util.List;

/**
 * Model the logging-related CLI options used to configure the logger.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class LoggerOptions {
    private boolean ansiLog;
    private boolean background;
    private List<String> debug;
    private String logFile;
    private boolean quiet;
    private String syslog;
    private List<String> trace;

    public LoggerOptions() {}

    public LoggerOptions(boolean ansiLog, boolean background, List<String> debug, String logFile, boolean quiet, String syslog, List<String> trace) {
        this.ansiLog = ansiLog;
        this.background = background;
        this.debug = debug;
        this.logFile = logFile;
        this.quiet = quiet;
        this.syslog = syslog;
        this.trace = trace;
    }

    public boolean getAnsiLog() { return ansiLog; }
    public void setAnsiLog(boolean value) { this.ansiLog = value; }

    public boolean getBackground() { return background; }
    public void setBackground(boolean value) { this.background = value; }

    public List<String> getDebug() { return debug; }
    public void setDebug(List<String> value) { this.debug = value; }

    public String getLogFile() { return logFile; }
    public void setLogFile(String value) { this.logFile = value; }

    public boolean getQuiet() { return quiet; }
    public void setQuiet(boolean value) { this.quiet = value; }

    public String getSyslog() { return syslog; }
    public void setSyslog(String value) { this.syslog = value; }

    public List<String> getTrace() { return trace; }
    public void setTrace(List<String> value) { this.trace = value; }
}
