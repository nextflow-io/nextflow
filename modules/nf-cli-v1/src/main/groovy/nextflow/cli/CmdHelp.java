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
import com.beust.jcommander.Parameters;

/**
 * CLI sub-command HELP
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Parameters(commandDescription = "Print the usage help for a command")
public class CmdHelp extends CmdBase {

    public static final String NAME = "help";

    @Override
    public final String getName() { return NAME; }

    @Parameter(description = "command name", arity = 1)
    private List<String> args;

    public List<String> getArgs() { return args; }

    public void setArgs(List<String> args) { this.args = args; }

    @Override
    public void run() {
        final String name = args != null && !args.isEmpty() ? args.get(0) : null;
        // only the requested command is created, see Launcher#findCommand
        final CmdBase cmd = name != null ? getLauncher().findCommand(name) : null;
        if( cmd instanceof UsageAware usage ) {
            usage.usage(args.size()>1 ? args.subList(1, args.size()) : Collections.<String>emptyList());
        }
        else {
            getLauncher().usage(name);
        }
    }
}
