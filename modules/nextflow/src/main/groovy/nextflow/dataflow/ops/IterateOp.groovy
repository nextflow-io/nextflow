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

import groovy.transform.CompileStatic
import groovyx.gpars.dataflow.DataflowReadChannel
import groovyx.gpars.dataflow.DataflowWriteChannel
import nextflow.exception.ScriptRuntimeException

/**
 * Implements the `iterate` operator, which repeats a step on each source value
 * until a condition is met and emits the final result.
 *
 * Each source value has its own loop. Loops are executed concurrently, in the
 * same way as `map` closures that call processes.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
@CompileStatic
class IterateOp extends ProcessMapOp {

    private final Closure until

    private final Integer maxIterations

    IterateOp(DataflowReadChannel source, DataflowWriteChannel target, Map opts, Closure step, List<String> names) {
        super(source, target, step, names)
        for( final key : opts.keySet() ) {
            if( key != 'until' && key != 'maxIterations' )
                throw new ScriptRuntimeException("Operator `iterate` does not support the option `${key}`")
        }
        if( opts.until != null && opts.until !instanceof Closure )
            throw new ScriptRuntimeException("Operator `iterate` expected a closure for the `until` option but received: ${opts.until}")
        if( opts.maxIterations != null && opts.maxIterations !instanceof Integer )
            throw new ScriptRuntimeException("Operator `iterate` expected an integer for the `maxIterations` option but received: ${opts.maxIterations}")
        this.until = (Closure) opts.until
        this.maxIterations = (Integer) opts.maxIterations
    }

    @Override
    protected String getName() {
        return 'iterate'
    }

    @Override
    protected Object evaluate(Object value, ProcessCalls calls) {
        final step = withCalls(transform, calls)
        final condition = until != null ? withCalls(until, calls) : null

        Object state = value
        for( int i = 0; ; i++ ) {
            // a loop that does not call any processes must also stop with the run
            calls.checkActive(session)
            if( condition != null && condition.call(state) )
                return state
            // the closure might have caught the error of a process call
            if( calls.failed )
                return null
            if( maxIterations != null && i >= maxIterations )
                return state
            state = step.call(state)
            if( calls.failed )
                return null
        }
    }

}
