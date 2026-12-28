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
package nextflow.script.dsl;

import java.nio.file.Path;
import java.util.Collection;
import java.util.List;
import java.util.Map;
import java.util.function.Function;
import java.util.function.Predicate;

import groovy.lang.Closure;
import groovy.transform.NamedParam;
import groovy.transform.NamedParams;
import nextflow.script.namespaces.ChannelNamespace;
import nextflow.script.namespaces.LogNamespace;
import nextflow.script.namespaces.NextflowNamespace;
import nextflow.script.namespaces.WorkflowNamespace;
import nextflow.script.types.Record;
import nextflow.script.types.Tuple;

/**
 * The built-in namespaces, constants, and functions in a script.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public interface ScriptDsl extends DslScope {

    // namespaces

    @Constant("channel")
    @Description("""
        The `channel` namespace contains the built-in channel factories.

        [Read more](https://docs.seqera.io/nextflow/reference/stdlib-namespaces/channel)
    """)
    ChannelNamespace getChannel();

    @Constant("log")
    @Description("""
        The `log` namespace contains functions for logging messages to the console.

        [Read more](https://docs.seqera.io/nextflow/reference/stdlib-namespaces/log)
    """)
    LogNamespace getLog();

    @Constant("nextflow")
    @Description("""
        The `nextflow` namespace contains information about the current Nextflow runtime.
    """)
    NextflowNamespace getNextflow();

    @Constant("workflow")
    @Description("""
        The `workflow` namespace contains information about the current workflow run.
    """)
    WorkflowNamespace getWorkflow();

    // constants

    @Deprecated
    @Constant("baseDir")
    @Description("""
        Alias of `workflow.projectDir`.
    """)
    Path getBaseDir();

    @Constant("launchDir")
    @Description("""
        Alias of `workflow.launchDir`.
    """)
    Path getLaunchDir();

    @Constant("moduleDir")
    @Description("""
        The directory where a module script is located (equivalent to `projectDir` if used in the main script).
    """)
    Path getModuleDir();

    @Constant("projectDir")
    @Description("""
        Alias of `workflow.projectDir`.
    """)
    Path getProjectDir();

    @Constant("secrets")
    @Description("""
        Map of pipeline secrets.
    """)
    Map<String,String> getSecrets();

    @Constant("workDir")
    @Description("""
        Alias of `workflow.workDir`.
    """)
    Path getWorkDir();

    // functions

    @Description("""
        Create a branch criteria to use with the `branch` operator.
    """)
    Object branchCriteria(Closure closure);

    @Description("""
        Get the value of an environment variable from the launch environment.
    """)
    String env(String name);

    @Description("""
        Throw a script runtime error with an optional error message.
    """)
    void error(String message);

    @Description("""
        Stop the pipeline execution and return an exit code and optional error message.
    """)
    void exit(int exitCode, String message);

    @Description("""
        Get a file from a file name or glob pattern.

        *NOTE: This function will return a collection if the glob pattern yields zero or multiple files. Use `files()` to get a collection of files.*
    """)
    Path file(
        @NamedParams({
            @NamedParam(value = "checkIfExists", type = Boolean.class),
            @NamedParam(value = "followLinks", type = Boolean.class),
            @NamedParam(value = "glob", type = Boolean.class),
            @NamedParam(value = "hidden", type = Boolean.class),
            @NamedParam(value = "maxDepth", type = Integer.class),
            @NamedParam(value = "type", type = String.class),
        })
        Map<String,?> opts,
        String filePattern
    );
    Path file(String filePattern);

    @Description("""
        Get a collection of files from a file name or glob pattern.
    """)
    Collection<Path> files(
        @NamedParams({
            @NamedParam(value = "checkIfExists", type = Boolean.class),
            @NamedParam(value = "followLinks", type = Boolean.class),
            @NamedParam(value = "glob", type = Boolean.class),
            @NamedParam(value = "hidden", type = Boolean.class),
            @NamedParam(value = "maxDepth", type = Integer.class),
            @NamedParam(value = "type", type = String.class),
        })
        Map<String,?> opts,
        String filePattern
    );
    Collection<Path> files(String filePattern);

    @Description("""
        Create a grouping key to use with the [groupTuple](https://docs.seqera.io/nextflow/reference/operator#grouptuple) operator.
    """)
    Object groupKey(Object key, int size);

    @Description("""
        Repeatedly apply a function to a value until a condition is satisfied, and return the final result.

        [Read more](https://docs.seqera.io/nextflow/reference/stdlib-namespaces/global#iterate)
    """)
    <T> T iterate(
        @NamedParams({
            @NamedParam(value = "maxIterations", type = Integer.class),
            @NamedParam(value = "until", type = Predicate.class)
        })
        Map<String,?> opts,
        T initial,
        Function<T,T> step
    );
    <T> T iterate(T initial, Function<T,T> step);

    @Description("""
        Create a multi-map criteria to use with the `multiMap` operator.
    """)
    Object multiMapCriteria(Closure closure);

    @Description("""
        Print a value to standard output.
    """)
    void print(Object value);

    @Description("""
        Print a formatted string with the given values to standard output.
    """)
    void printf(String format, Object... values);

    @Description("""
        Print a newline to standard output.
    """)
    void println();

    @Description("""
        Print a value to standard output with a newline.
    """)
    void println(Object value);

    @Description("""
        Create a record from the given named arguments.
    """)
    Record record(Map<String,?> opts);

    @Description("""
        Send an email.
    """)
    void sendMail(Map<String,?> params);
    void sendMail(Closure params);

    @Description("""
        Sleep for the given number of milliseconds.
    """)
    void sleep(long milliseconds);

    @Description("""
        Create a tuple from the given arguments.
    """)
    Tuple tuple(Object... args);

}
