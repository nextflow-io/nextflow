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

package nextflow.cli

import java.nio.file.Path

import com.beust.jcommander.DynamicParameter
import com.beust.jcommander.Parameter
import com.beust.jcommander.Parameters
import groovy.transform.CompileStatic
import nextflow.cli.PluginExecAware
import nextflow.config.ConfigCmdAdapter
import nextflow.exception.AbortOperationException
import nextflow.plugin.PluginRef
import nextflow.plugin.Plugins
import nextflow.plugin.util.PluginRefactor
import org.eclipse.jgit.api.Git

import static nextflow.cli.PluginExecAware.CMD_SEP
/**
 * Plugin manager command
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@CompileStatic
@Parameters(commandDescription = "Execute plugin-specific commands", commandNames = ['plugins'])
class CmdPlugin extends CmdBase implements UsageAware {

    @Override
    String getName() {
        return 'plugin'
    }

    @DynamicParameter(names = "--", description = "Custom plugin parameters go here", hidden = true)
    private Map<String, String> params = new HashMap<>();

    @Parameter(hidden = true)
    List<String> args

    @Parameter(names = ['-template'], description = 'Plugin template version to use', hidden = true)
    String templateVersion = 'v0.5.0'

    /**
     * Print the command usage help
     */
    @Override
    void usage() {
        usage(args)
    }

    /**
     * Print the command usage help
     *
     * @param args The arguments as entered by the user
     */
    @Override
    void usage(List<String> args) {
        List<String> result = []
        if( !args ) {
            generalUsage(result)
        }
        else {
            switch( args[0] ) {
                case 'install':
                    result << 'Install a plugin'
                    result << 'Usage: nextflow plugin install <pluginId,...>'
                    result << ''
                    break
                case 'create':
                    result << 'Create a new plugin project from the official template'
                    result << 'Usage: nextflow plugin create [[<namespace>/]<plugin name> <provider name> [project path]]'
                    result << ''
                    result << 'When no arguments are provided, the command prompts interactively for the required values.'
                    result << ''
                    break
                default:
                    if( args[0].contains(CMD_SEP) ) {
                        result << 'Execute a plugin-specific command'
                        result << 'Usage: nextflow plugin <plugin-name>[:<command>] [args]'
                        result << ''
                        result << 'See the documentation of the individual plugin for its available commands.'
                        result << 'If the command is omitted, the plugin default command is used, if any.'
                        result << ''
                    }
                    else {
                        // print the reason of the failure, then fall back to the general usage
                        result << "Unknown plugin sub-command: ${args[0]}".toString()
                        result << ''
                        generalUsage(result)
                    }
            }
        }
        println result.join('\n').toString()
    }

    private void generalUsage(List<String> result) {
        result << this.getClass().getAnnotation(Parameters).commandDescription()
        result << 'Usage: nextflow plugin <sub-command> [options]'
        result << ''
        result << 'Commands:'
        result << '  install <pluginId,...>            Install a plugin'
        result << '  create [<name> <provider> [dir]]  Create a new plugin project from the template'
        result << '  <plugin-name>[:<command>] [args]  Execute a plugin-specific command'
        result << ''
        result << 'See the documentation of an individual plugin for its plugin-specific commands.'
        result << ''
    }

    @Override
    void run() {
        if( !args ) {
            usage()
            return
        }
        // setup plugins system
        Plugins.init()
        Runtime.addShutdownHook((it)-> Plugins.stop())

        // check for the plugins install
        if( args[0] == 'install' ) {
            if( args.size()!=2 )
                throw new AbortOperationException("Missing plugin install target - usage: nextflow plugin install <pluginId,..>")
            Plugins.pull(args[1].tokenize(','), buildConfig())
        }
        else if( args[0] == 'create' ) {
            createPlugin(args, templateVersion)
        }
        // plugin run command
        else if( args[0].contains(CMD_SEP) ) {
            final head = args.pop()
            final items = head.tokenize(CMD_SEP)
            final target = items[0]
            final cmd = items[1] ? items[1..-1].join(CMD_SEP) : null

            executePluginCommand(target, cmd)
        }
        // plugin default command
        else {
            executePluginCommand(args.pop(), null, true)
        }
    }

    static createPlugin(List<String> args, String templateVersion) {
        if( args != ['create'] && (args[0] != 'create' || !(args.size() in [3, 4])) )
            throw new AbortOperationException("Invalid create parameters - usage: nextflow plugin create [<namespace>/]<plugin name> <provider name> [project path]")

        final refactor = new PluginRefactor()
        if( args.size()>1 ) {
            refactor.withPluginName(args[1])
            refactor.withProviderName(args[2])
            refactor.withPluginDir(Path.of(args[3] ?: refactor.pluginName).toFile())
        }
        else {
            // the same reader must be used for all the prompts
            final input = new ConsoleInput()

            // Prompt for plugin name
            print "Enter plugin name, or <namespace>/<name> (for example myorg/nf-foo): "
            refactor.withPluginName(input.readLine())

            // Prompt for provider name; the namespace is the default
            final namespace = refactor.namespace
            print namespace ? "Enter provider name [$namespace]: " : "Enter provider name: "
            refactor.withProviderName(input.readLine() ?: namespace)

            // Prompt for project path (default to the normalised plugin name)
            print "Enter project path [${refactor.pluginName}]: "
            refactor.withPluginDir(Path.of(input.readLine() ?: refactor.pluginName).toFile())

            // confirm and proceed
            print "All good, are you OK to continue [y/N]? "
            final confirm = input.readLine()
            if( confirm?.toLowerCase()!='y' ) {
                println "Plugin creation aborted."
                return
            }
        }

        // the final directory where the plugin is created
        final File targetDir = refactor.getPluginDir()

        // clone the template repo
        clonePluginTemplate(targetDir, templateVersion)
        // now refactor the template code
        refactor.apply()
        // remove git plat
        cleanup(targetDir)
        // done
        println "Plugin created successfully at path: $targetDir"
    }

    /**
     * Execute a plugin CLI command.
     *
     * @param target    The target plugin and optional version, e.g. `nf-somePlugin@1.0.0`
     * @param cmd       The command that is passed to the plugin.
     */
    private void executePluginCommand(String target, String cmd, boolean useDefault=false) {
        // start the plugin
        Plugins.start(target)

        // fetch started plugin
        final pluginRef = PluginRef.parse(target)
        final wrapper = Plugins.getPlugin(pluginRef.id)
        if( !wrapper )
            throw new AbortOperationException("Cannot find target plugin: $target")
        final plugin = wrapper.getPlugin()
        if( plugin instanceof PluginExecAware && useDefault ) {
            cmd = plugin.getDefaultCommand()
            if( !cmd )
                throw new AbortOperationException("Plugin ${pluginRef.id} has no default command -- usage: nextflow plugin ${target}${CMD_SEP}<command>")
        }
        if( plugin instanceof PluginExecAware ) {
            // normalize `--key=value` arguments as `--key value`
            final List<String> mapped = []
            for( final entry : params.entrySet() ) {
                mapped << "--${entry.key}".toString()
                mapped << "${entry.value}".toString()
            }
            args.addAll(mapped)
            // execute plugin command
            final ret = plugin.exec(target, cmd, args, buildConfig())
            // use explicit exit to invoke the system shutdown hooks
            System.exit(ret)
        }
        else {
            throw new AbortOperationException("Invalid target plugin: $target")
        }
    }

    /**
     * Create the plugin command config honouring the CLI options,
     * e.g. `-c` and `-config-ignore-includes`
     */
    protected Map buildConfig() {
        return new ConfigCmdAdapter()
                .setOptions(launcher.options)
                .setBaseDir(Path.of('.'))
                .build()
    }

    static private void clonePluginTemplate(File targetDir, String templateVersion) {
        final templateUri = "https://github.com/nextflow-io/nf-plugin-template.git"
        final isTag = templateVersion.startsWith('v')
        final refSpec = isTag ? "refs/tags/$templateVersion".toString() : templateVersion

        try {
            final gitCmd = Git.cloneRepository()
                .setURI(templateUri)
                .setDirectory(targetDir)

            if (isTag) {
                gitCmd.setBranchesToClone([refSpec])
                gitCmd.setBranch(refSpec)
            } else {
                // For branches, let Git handle the default behavior
                gitCmd.setBranch(templateVersion)
            }

            gitCmd.call()
        }
        catch (Exception e) {
            throw new AbortOperationException("Unable to clone plugin template repository - cause: ${e.message}")
        }
    }

    static private void cleanup(File targetDir) {
        new File(targetDir, '.git').deleteDir()
        new File(targetDir, '.github').deleteDir()
        new File(targetDir, 'validation').deleteDir()
    }
}
