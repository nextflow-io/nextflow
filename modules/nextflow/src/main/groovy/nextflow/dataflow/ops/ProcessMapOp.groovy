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

package nextflow.dataflow.ops

import java.util.concurrent.ExecutorService
import java.util.concurrent.RejectedExecutionException
import java.util.concurrent.atomic.AtomicInteger

import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import groovyx.gpars.dataflow.DataflowReadChannel
import groovyx.gpars.dataflow.DataflowVariable
import groovyx.gpars.dataflow.DataflowWriteChannel
import nextflow.Global
import nextflow.Session
import nextflow.dag.NodeMarker
import nextflow.exception.ProcessCallError
import nextflow.exception.ScriptRuntimeException
import nextflow.extension.CH
import nextflow.extension.DataflowHelper
import nextflow.script.ExecutionStack
import nextflow.script.ProcessDef
import nextflow.script.ProcessFunction

/**
 * Implements the `map` operator for closures that call processes.
 *
 * The closure is executed concurrently for each source value, on a separate
 * thread pool because it blocks while it waits for a task. The results are
 * emitted in the order in which they complete.
 *
 * If a process call has no result, e.g. because the task failed and its error
 * was ignored, nothing is emitted for the given source value.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
@Slf4j
@CompileStatic
class ProcessMapOp {

    private final Session session = Global.session as Session

    private final DataflowReadChannel source

    private final DataflowWriteChannel target

    private final Closure transform

    private final Map<String,ProcessFunction> processes = new LinkedHashMap<>()

    /**
     * The number of closures in progress, plus one while the source is open
     */
    private final AtomicInteger pending = new AtomicInteger(1)

    ProcessMapOp(DataflowReadChannel source, DataflowWriteChannel target, Closure transform, List<String> names) {
        this.source = source
        this.target = target
        this.transform = transform
        for( final name : names )
            processes.put(name, new ProcessFunction(findProcess(name), source))
    }

    private static ProcessDef findProcess(String name) {
        final component = ExecutionStack.binding().getScriptMeta().getComponent(name)
        if( component instanceof ProcessDef )
            return component
        throw new ScriptRuntimeException("Process `$name` is not defined")
    }

    void apply() {
        final onNext = { value -> submit(value) }
        final onComplete = { complete() }
        DataflowHelper.subscribeImpl(source, [onNext: onNext, onComplete: onComplete])

        // the processes are shown between the source channel and the operator
        final inputs = new ArrayList<Object>()
        inputs.add(source)
        for( final process : processes.values() )
            inputs.addAll(process.getOutputChannels())
        NodeMarker.addOperatorNode('map', inputs, [target])
    }

    private void submit(Object value) {
        pending.incrementAndGet()
        try {
            final ExecutorService executor = session.getClosureExecService()
            executor.execute(() -> run(value))
        }
        catch( RejectedExecutionException e ) {
            log.debug "Operator closure was rejected because the run was stopped"
            complete()
        }
    }

    private void run(Object value) {
        final calls = new ProcessCalls(session, processes)
        try {
            final closure = (Closure) transform.clone()
            closure.setDelegate(calls)
            final result = closure.call(value)
            if( !calls.failed )
                target.bind(result)
        }
        catch( Throwable e ) {
            if( calls.failed || session.isAborted() ) {
                log.debug "Operator closure was stopped -- Cause: ${e.message ?: e}"
            }
            else {
                log.error("@unknown", e)
                session.abort(e)
            }
        }
        finally {
            complete()
        }
    }

    private void complete() {
        if( pending.decrementAndGet() > 0 )
            return
        if( target !instanceof DataflowVariable || !((DataflowVariable) target).isBound() )
            target.bind(CH.stop())
        for( final process : processes.values() )
            process.close()
    }

    /**
     * The delegate of an operator closure. The compiler translates each
     * process call in the closure to {@link #invokeProcess}.
     */
    @CompileStatic
    static class ProcessCalls {

        private final Session session

        private final Map<String,ProcessFunction> processes

        /**
         * Whether a process call had no result. The source value is
         * dropped in this case, even if the closure catches the error.
         */
        private boolean failed

        /**
         * Stop the closure if a process call had no result or the run was stopped.
         */
        void checkActive() {
            if( failed )
                throw new ProcessCallError("Operator closure was stopped because a process call had no result")
            if( !session.canSubmitTasks() ) {
                failed = true
                throw new ProcessCallError("Operator closure was stopped because the run was stopped")
            }
        }

        ProcessCalls(Session session, Map<String,ProcessFunction> processes) {
            this.session = session
            this.processes = processes
        }

        Object invokeProcess(String name, List args) {
            try {
                return processes.get(name).call(args)
            }
            catch( ProcessCallError e ) {
                failed = true
                throw e
            }
        }
    }

}
