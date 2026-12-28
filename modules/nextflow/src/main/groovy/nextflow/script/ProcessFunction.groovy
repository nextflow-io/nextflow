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

package nextflow.script

import java.util.concurrent.ExecutionException
import java.util.concurrent.Future
import java.util.concurrent.TimeUnit
import java.util.concurrent.TimeoutException
import java.util.concurrent.atomic.AtomicInteger

import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import groovyx.gpars.dataflow.DataflowReadChannel
import groovyx.gpars.dataflow.DataflowWriteChannel
import nextflow.Global
import nextflow.Session
import nextflow.dag.NodeMarker
import nextflow.dataflow.ChannelImpl
import nextflow.dataflow.ValueImpl
import nextflow.exception.ProcessCallError
import nextflow.exception.ScriptRuntimeException
import nextflow.extension.CH
import nextflow.processor.TaskId
import nextflow.processor.TaskProcessor
import nextflow.processor.TaskRun
import nextflow.processor.TaskStartParams
import nextflow.util.RecordMap

/**
 * Executes a typed process as a function: each call takes plain values,
 * executes a task, waits for it to complete, and returns the task outputs as
 * plain values.
 *
 * The process is created before the dataflow network is ignited, like a process
 * that is called with channels, but it has no dataflow operator. Each call is
 * submitted directly to the {@link nextflow.processor.TaskRunner} of the process.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
@Slf4j
@CompileStatic
class ProcessFunction {

    private final Session session = Global.session as Session

    private final String name

    private final ProcessConfigV2 config

    private final TaskProcessor processor

    private final AtomicInteger taskIndex = new AtomicInteger()

    /**
     * Create the process in the current workflow.
     *
     * @param component The process definition
     * @param source The source channel of the operator that calls the process
     */
    ProcessFunction(ProcessDef component, DataflowReadChannel source) {
        final process = (ProcessDef) component.cloneInScope()
        if( process.getProcessConfig() !instanceof ProcessConfigV2 )
            throw new ScriptRuntimeException("Legacy process `${component.name}` cannot be called from within a closure -- only typed processes are supported")

        this.name = process.name
        this.config = (ProcessConfigV2) process.getProcessConfig()

        for( final topic : config.getOutputs().getTopics() )
            topic.setChannel(CH.createTopicSource(topic.getTarget()))

        // the inputs and outputs do not use channels, they are only
        // needed to connect the process in the workflow DAG
        for( final param : config.getInputs().getParams() )
            param.setChannel(source)
        for( final param : config.getOutputs().getParams() )
            param.setChannel(CH.create())

        this.processor = process.createTaskProcessor()
        if( config.getArray() )
            log.warn "Process `$name` is called from within a closure -- the array directive will be ignored"

        // the run does not complete until the process is closed
        session.processRegister(processor)
        NodeMarker.addProcessNode(processor, config.getInputs(), config.getOutputs())
        session.notifyProcessCreate(processor)
    }

    /**
     * The channels that represent the process outputs in the workflow DAG
     */
    List<DataflowWriteChannel> getOutputChannels() {
        return config.getOutputs().getParams().collect { param -> param.getChannel() }
    }

    /**
     * Execute a task for the given arguments and wait for it to complete.
     *
     * @param args
     * @return
     *      The output value if the process declares a single output, or a record
     *      if it declares multiple outputs
     * @throws ProcessCallError if the task has no result
     */
    Object call(List args) {
        checkArguments(args)
        checkActive()

        // the process inputs include a control value
        final values = new ArrayList(args)
        values.add(Boolean.TRUE)

        final params = new TaskStartParams(TaskId.next(), taskIndex.incrementAndGet())
        final result = processor.getRunner()
            .execute(params, values)
            .thenApply((TaskRun task) -> taskCompleted(task))

        final task = await(result)
        if( !task.canBind )
            throw new ProcessCallError("Process `$name` has no result")
        return outputValue(task)
    }

    private void checkArguments(List args) {
        final expected = config.getInputs().size()
        if( args.size() != expected )
            throw new ScriptRuntimeException("Process `$name` declares ${expected} ${expected == 1 ? 'input' : 'inputs'} but was called with ${args.size()} ${args.size() == 1 ? 'argument' : 'arguments'}")
        for( final arg : args ) {
            if( arg instanceof ChannelImpl || arg instanceof ValueImpl || CH.isChannel(arg) )
                throw new ScriptRuntimeException("Process `$name` cannot be called with a channel or dataflow value from within a closure -- use the `combine` operator to provide the value to the closure")
        }
    }

    private void checkActive() {
        if( !session.canSubmitTasks() )
            throw new ProcessCallError("Process `$name` was called after the run was stopped")
    }

    /**
     * Publish the task outputs as soon as the task completes, even
     * if the caller has stopped waiting because the run was cancelled.
     */
    private TaskRun taskCompleted(TaskRun task) {
        if( !task.canBind )
            return task
        try {
            if( task.config.debug )
                task.echoStdout(session)
            processor.publishOutputs(task)
        }
        catch( Throwable e ) {
            log.error("Unable to publish the outputs of process `$name`", e)
            session.abort(e)
            throw e
        }
        return task
    }

    /**
     * Wait for a task to complete or for the run to be stopped. A task that is
     * still pending when the run is stopped never completes.
     */
    private TaskRun await(Future<TaskRun> result) {
        while( true ) {
            try {
                return result.get(1, TimeUnit.SECONDS)
            }
            catch( TimeoutException e ) {
                checkActive()
            }
            catch( ExecutionException e ) {
                // the error was already handled by the task error strategy
                throw new ProcessCallError("Process `$name` failed", e.cause)
            }
            catch( InterruptedException e ) {
                Thread.currentThread().interrupt()
                throw new ProcessCallError("Process `$name` was interrupted", e)
            }
        }
    }

    private Object outputValue(TaskRun task) {
        final params = config.getOutputs().getParams()
        final values = processor.outputValues(task)
        if( params.isEmpty() )
            return null
        if( params.size() == 1 )
            return values[0]
        final result = new HashMap<String,Object>()
        for( int i = 0; i < params.size(); i++ )
            result.put(params[i].getName(), values[i])
        return new RecordMap(result)
    }

    /**
     * Close the process when there are no more calls.
     */
    void close() {
        for( final topic : config.getOutputs().getTopics() )
            topic.getChannel().bind(CH.stop())
        session.notifyProcessTerminate(processor)
        session.processDeregister(processor)
    }

}
