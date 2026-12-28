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

import groovy.transform.CompileStatic
import nextflow.Global
import nextflow.Session
import nextflow.dataflow.ops.ProcessMapOp.ProcessCalls
import nextflow.exception.AbortRunException
import nextflow.exception.ScriptRuntimeException

/**
 * Implements the `iterate` function, which repeats a step on a value until a
 * condition is met and returns the final result.
 *
 * When it is called in an operator closure that calls processes, the step and
 * the condition can also call processes.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
@CompileStatic
class IterateFunction {

    private final Closure until

    private final Integer maxIterations

    private final Closure step

    private final ProcessCalls calls

    IterateFunction(Map opts, Closure step) {
        for( final key : opts.keySet() ) {
            if( key != 'until' && key != 'maxIterations' )
                throw new ScriptRuntimeException("Function `iterate` does not support the option `${key}`")
        }
        if( opts.until != null && opts.until !instanceof Closure )
            throw new ScriptRuntimeException("Function `iterate` expected a closure for the `until` option but received: ${opts.until}")
        if( opts.maxIterations != null && opts.maxIterations !instanceof Integer )
            throw new ScriptRuntimeException("Function `iterate` expected an integer for the `maxIterations` option but received: ${opts.maxIterations}")
        this.calls = findProcessCalls(step)
        this.until = withCalls((Closure) opts.until)
        this.maxIterations = (Integer) opts.maxIterations
        this.step = withCalls(step)
    }

    Object apply(Object initial) {
        Object state = initial
        for( int i = 0; ; i++ ) {
            checkActive()
            if( until != null && until.call(state) )
                break
            if( maxIterations != null && i >= maxIterations )
                break
            state = step.call(state)
        }
        // the condition might have caught the error of a process call
        checkActive()
        return state
    }

    /**
     * A loop that does not call any processes must also stop with the run.
     */
    private void checkActive() {
        if( calls != null )
            calls.checkActive()
        else if( (Global.session as Session)?.isAborted() )
            throw new AbortRunException()
    }

    private Closure withCalls(Closure closure) {
        if( closure == null || calls == null )
            return closure
        final result = (Closure) closure.clone()
        result.setDelegate(calls)
        return result
    }

    /**
     * Find the process calls of the operator closure that encloses the given
     * closure, if any.
     */
    private static ProcessCalls findProcessCalls(Closure closure) {
        Object owner = closure.getOwner()
        while( owner instanceof Closure ) {
            final delegate = ((Closure) owner).getDelegate()
            if( delegate instanceof ProcessCalls )
                return (ProcessCalls) delegate
            owner = ((Closure) owner).getOwner()
        }
        return null
    }

}
