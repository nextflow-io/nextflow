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

package nextflow.processor

import java.util.concurrent.Callable
import java.util.concurrent.Semaphore
import java.util.concurrent.atomic.AtomicBoolean
import java.util.concurrent.atomic.AtomicInteger

import com.google.common.util.concurrent.RateLimiter
import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import nextflow.util.ThrottlingExecutor
/**
 * Polling monitor class submitting job execution in a parallel manner
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */
@Slf4j
@CompileStatic
class ParallelPollingMonitor extends TaskPollingMonitor {

    private ThrottlingExecutor submitter
    private Semaphore semaphore
    private final AtomicInteger inFlight = new AtomicInteger()

    /**
     * Create the task polling monitor with the provided named parameters object.
     * <p>
     * Valid parameters are:
     * <li>name: The name of the executor for which the polling monitor is created
     * <li>session: The current {@code Session}
     * <li>config: The `executor` configuration settings
     * <li>capacity: The maximum number of this monitoring queue
     * <li>pollInterval: Determines how often a poll occurs to check for a process termination
     * <li>dumpInterval: Determines how often the executor status is written in the application log file
     *
     * @param params
     */
    ParallelPollingMonitor(ThrottlingExecutor executor, Map params) {
        super(params)
        this.submitter = executor
        this.semaphore = capacity>0 ? new Semaphore(capacity) : null
    }

    @Override
    protected boolean canSubmit(TaskHandler handler) {
        return super.canSubmit(handler) && (semaphore == null || semaphore.tryAcquire())
    }

    protected RateLimiter createSubmitRateLimit() {
        // disable the rate limiter managed by the super-class
        // it has to be managed by the throttling executor
        return null
    }

    final protected void submit0(TaskHandler handler) {
        super.submit(handler)
    }

    @Override
    protected boolean hasInFlightSubmissions() {
        return inFlight.get() > 0
    }

    @Override
    protected void submit(TaskHandler handler) {
        // Track the submission from enqueue until it is admitted, skipped, or failed
        // so pollLoop does not exit prematurely under errorStrategy 'finish'
        inFlight.incrementAndGet()
        final tracked = new AtomicBoolean(true)
        final releaseInFlight = {
            if( tracked.compareAndSet(true, false) ) {
                if( inFlight.decrementAndGet() == 0 )
                    signal()
            }
        }

        // execute task submission in a parallel
        // using an thread-pool via the executor service
        final wrapper = (Callable)new ThrottlingExecutor.Recoverable() {
            @Override protected Object invoke() {
                // the session may have been aborted or cancelled while this
                // submission was sitting in the submitter queue -- submitting now
                // would create a job that the shutdown kill sweep has already
                // missed and that the polling loop will never observe
                if( !canAcceptSubmissions() ) {
                    log.debug "Skipping task submission -- monitor no longer accepting submissions > $handler"
                    releaseInFlight()
                    return null
                }
                submit0(handler)
                releaseInFlight()
                return null
            }

            // when the submission fails it handles the error
            // condition and notify the task completion (as a failure)
            // note: depending the task error strategy it may try
            // to submit a new task instance
            @Override
            protected void onFailure(Throwable e) {
                try {
                    if( !canAcceptSubmissions() )
                        return // ignore error when the session has been aborted or cancelled
                    handleSubmitException(handler, e, true)
                    notifyTaskComplete(handler)
                }
                finally {
                    releaseInFlight()
                }
            }

        }

        try {
            submitter.submit(wrapper)
        }
        catch( Throwable t ) {
            releaseInFlight()
            throw t
        }
    }

    @Override
    boolean evict(TaskHandler handler) {
        semaphore?.release()
        return super.evict(handler)
    }
}
