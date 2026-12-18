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

import java.util.Collections;
import java.util.List;

import com.beust.jcommander.Parameter;

/**
 * Implement command shared methods
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
public abstract class CmdBase implements Runnable {

    private Launcher launcher;

    private List<String> unknownOptions;

    @Parameter(names={"-h","-help"}, description = "Print the command usage", arity = 0, help = true)
    private boolean help;

    public abstract String getName();

    public List<String> getAliases() { return Collections.emptyList(); }

    protected List<String> getUnknownOptions() { return this.unknownOptions; }

    public void setUnknownOptions(List<String> options) { this.unknownOptions = options; }

    public Launcher getLauncher() { return launcher; }

    public void setLauncher( Launcher value ) { this.launcher = value; }

    public boolean getHelp() { return help; }

    public boolean isHelp() { return help; }

    public void setHelp(boolean value) { this.help = value; }

    /** Must not render the environment */
    @Override
    public String toString() { return getClass().getSimpleName() + "[name=" + getName() + "]"; }
}
