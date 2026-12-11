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

import static nextflow.processor.TaskProcessor.*

import java.util.concurrent.ExecutorService
import java.util.concurrent.LinkedBlockingQueue
import java.util.concurrent.TimeUnit
import java.util.concurrent.locks.Condition
import java.util.concurrent.locks.Lock
import java.util.concurrent.locks.ReentrantLock

import com.google.common.util.concurrent.RateLimiter
import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import nextflow.Session
import nextflow.SysEnv
import nextflow.cloud.CloudSpotTerminationException
import nextflow.exception.FailedGuardException
import nextflow.exception.ProcessEvalException
import nextflow.exception.ProcessException
import nextflow.exception.ProcessRetryableException
import nextflow.exception.ProcessSubmitTimeoutException
import nextflow.executor.BatchCleanup
import nextflow.executor.ExecutorConfig
import nextflow.executor.GridTaskHandler
import nextflow.util.Duration
import nextflow.util.SysHelper
import nextflow.util.Threads
import nextflow.util.Throttle
/**
 * Monitors the queued tasks waiting for their termination
 *
 * @author Paolo Di Tommaso <paolo.ditommaso@gmail.com>
 */

@Slf4j
@CompileStatic
class TaskPollingMonitor implements TaskMonitor {

    private static String RATE_FORMAT = ~/^(\d+\.?\d*)\s*([a-zA-Z]*)/

    /**
     * The current session object
     */
    final Session session

    /**
     * The `executor` configuration settings
     */
    final ExecutorConfig config

    /**
     * The time interval (in milliseconds) elapsed which execute a new poll
     */
    final long pollIntervalMillis

    /**
     * Determines how often the executor status is written in the application log file (default: 5min)
     */
    final Duration dumpInterval

    /**
     * The name of the executor associated to this monitor
     */
    final String name


    /**
     * A lock object used to signal the completion of a task execution
     */
    private Lock taskCompleteLock

    /**
     * Locks the queue of pending tasks buffer
     */
    private Lock pendingLock

    /**
     * Condition to signal a new task has been added in the {@link #pendingQueue}
     */
    private Condition taskAvail

    /**
     * Condition to signal a new processing slot may be available in the {@link #runningQueue}
     */
    private Condition slotAvail

    /**
     * A condition that signal when at least a complete task is available
     */
    private Condition taskComplete

    /**
     * Unbounded buffer that holds all tasks scheduled but not yet submitted for execution
     */
    private Queue<TaskHandler> pendingQueue

    /**
     * Bounded buffer that holds all {@code TaskHandler}s that have been submitted for execution
     */
    private Queue<TaskHandler> runningQueue

    /**
     * The capacity of the {@code pollingQueue} ie. the max number of tasks can be executed at
     * the same time.
     */
    private int capacity

    /**
     * Serialises task admission into {@link #runningQueue} (including
     * {@link Session#notifyTaskSubmit}) against {@link #cleanup()} so an
     * in-flight submission either joins the queue before cleanup drains it
     * (with submit notification preceding complete notification), or observes
     * {@link #closed} and kills its own late job immediately. Reentrant so an
     * observer that triggers {@code session.abort()} during submit notification
     * does not self-deadlock.
     */
    private final ReentrantLock admissionLock = new ReentrantLock()

    /**
     * Set to {@code true} when {@link #cleanup()} begins so no late in-flight
     * submission can enter {@link #runningQueue} after the shutdown kill sweep.
     */
    private volatile boolean closed

    /**
     * Tracks the cpus and memory of running tasks when the executor
     * limits them, {@code null} otherwise. Resources must be acquired in
     * the same thread as {@link #canSubmit}, i.e. not asynchronously as in
     * {@link ParallelPollingMonitor}, otherwise tasks can oversubscribe.
     */
    protected ResourceTracker resourceTracker

    /**
     * Define rate limit for task submission
     */
    private RateLimiter submitRateLimit

    @Lazy
    private ExecutorService finalizerPool = { session.taskFinalizerExecutorService() }()

    private boolean enableAsyncFinalizer = SysEnv.getBool('NXF_ENABLE_ASYNC_FINALIZER',true)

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
    protected TaskPollingMonitor( Map params ) {
        assert params
        assert params.session instanceof Session
        assert params.name != null
        assert params.pollInterval != null

        this.name = params.name
        this.session = params.session as Session
        this.config = params.config as ExecutorConfig
        this.pollIntervalMillis = ( params.pollInterval as Duration ).toMillis()
        this.dumpInterval = params.dumpInterval as Duration
        this.capacity = (params.capacity ?: 0) as int
        this.resourceTracker = params.resourceTracker as ResourceTracker

        this.pendingQueue = new LinkedBlockingQueue<TaskHandler>()
        this.runningQueue = new LinkedBlockingQueue<TaskHandler>()
    }

    static TaskPollingMonitor create( Session session, ExecutorConfig config, String name, int defQueueSize, Duration defPollInterval ) {
        create(session, config, name, defQueueSize, defPollInterval, null)
    }

    static TaskPollingMonitor create( Session session, ExecutorConfig config, String name, int defQueueSize, Duration defPollInterval, ResourceTracker resourceTracker ) {
        assert session
        assert config
        assert name
        final capacity = config.getQueueSize(name, defQueueSize)
        final pollInterval = config.getPollInterval(name, defPollInterval)
        final dumpInterval = config.getMonitorDumpInterval(name)

        log.debug "Creating task monitor for executor '$name' > capacity: $capacity; pollInterval: $pollInterval; dumpInterval: $dumpInterval; resources: ${resourceTracker ?: 'unlimited'}"
        new TaskPollingMonitor(name: name, session: session, config: config, capacity: capacity, pollInterval: pollInterval, dumpInterval: dumpInterval, resourceTracker: resourceTracker)
    }

    static TaskPollingMonitor create( Session session, ExecutorConfig config, String name, Duration defPollInterval ) {
        assert session
        assert config
        assert name

        final pollInterval = config.getPollInterval(name, defPollInterval)
        final dumpInterval = config.getMonitorDumpInterval(name)

        log.debug "Creating task monitor for executor '$name' > pollInterval: $pollInterval; dumpInterval: $dumpInterval "
        new TaskPollingMonitor(name: name, session: session, config: config, pollInterval: pollInterval, dumpInterval: dumpInterval)
    }

    /**
     * @return The current {@link #runningQueue} instance
     */
    protected Queue<TaskHandler> getRunningQueue() { runningQueue }

    /**
     * @return the current capacity value by the number of slots specified
     */
    int getCapacity() { capacity }


    /**
     * Get the number of queue slots consumed by a task handler.
     * Regular tasks consume 1 slot, job arrays consume slots equal to their array size.
     *
     * @param handler A {@link TaskHandler} for the task
     * @return The number of queue slots consumed by this task
     */
    private int getTaskSlots(TaskHandler handler) {
        return handler.task instanceof TaskArrayRun ?
            ((TaskArrayRun) handler.task).getArraySize() : 1
    }

    /**
     * Validates that a task handler can be submitted based on queue capacity constraints.
     * Performs validation for job arrays that exceed queue capacity.
     *
     * @param handler A {@link TaskHandler} for the task to validate
     * @return {@code true} if the task meets capacity constraints
     * @throws IllegalArgumentException if job array size exceeds queue capacity
     */
    private boolean checkQueueCapacity(TaskHandler handler) {
        // Calculate slots consumed by this task:
        // - Regular tasks consume 1 slot
        // - Job arrays consume slots equal to their array size
        int slots = getTaskSlots(handler)

        // Prevent job arrays larger than the entire queue capacity
        // This catches configuration errors early with a clear error message
        if (slots > capacity) {
            throw new IllegalArgumentException(
                "Process '${handler.task.name}' declares array size ($slots) " +
                "which exceeds the executor queue size ($capacity)")
        }

        // Check if there's enough remaining capacity for this task:
        // - runningQueue.size() = currently running tasks
        // - slots = slots needed for this new task
        // - capacity = maximum allowed concurrent tasks
        return runningQueue.size() + slots <= capacity
    }

    /**
     * Defines the strategy determining if a task can be submitted for execution.
     *
     * @param handler
     *      A {@link TaskHandler} for a task to be submitted
     * @return
     *      {@code true} if the task satisfies the resource requirements and scheduling strategy implemented
     *      by the polling monitor
     * @throws
     *      ProcessUnrecoverableException When the task requests more cpus or memory than the executor limit
     */
    protected boolean canSubmit(TaskHandler handler) {
        resourceTracker?.validate(handler)
        (capacity > 0 ? checkQueueCapacity(handler) : true) && handler.canForkProcess() && handler.isReady() && (resourceTracker == null || resourceTracker.canAcquire(handler))
    }

    /**
     * Whether this monitor is still accepting new task submissions.
     */
    protected boolean canAcceptSubmissions() {
        return !closed && session.canSubmitTasks()
    }

    /**
     * Whether any asynchronous task submissions are still in flight (not yet
     * admitted to {@link #runningQueue} or discarded).
     */
    protected boolean hasInFlightSubmissions() {
        return false
    }

    /**
     * Submits the specified task for execution adding it to the queue of scheduled tasks
     *
     * @param handler
     *      A {@link TaskHandler} instance representing the task to be submitted for execution
     */
    protected void submit(TaskHandler handler) {
        // submit the job execution -- throws a ProcessException when submit operation fails
        handler.prepareLauncher()
        if( !canAcceptSubmissions() ) {
            // consistent with ParallelPollingMonitor (#7482): once the monitor stops
            // accepting submissions, fork/permit cleanup is not needed for skipped tasks
            log.debug "Skipping task submission after prepare -- monitor no longer accepting submissions > $handler"
            return
        }
        handler.submit()
        final List<TaskHandler> admitted = handler.task instanceof TaskArrayRun
            ? (handler.task as TaskArrayRun).children
            : List.of(handler)
        boolean late = false
        admissionLock.lock()
        try {
            if( closed ) {
                late = true
            }
            else {
                // note: add the handler(s) into the polling queue *after* the submit operation,
                // this guarantees that in the queue are only jobs successfully submitted, and
                // notify submit under the same lock so cleanup() cannot emit complete before submit
                resourceTracker?.acquire(handler)
                runningQueue.addAll(admitted)
                for( TaskHandler it : admitted )
                    session.notifyTaskSubmit(it)
            }
        }
        finally {
            admissionLock.unlock()
        }
        if( late ) {
            killLateTasks(admitted)
        }
    }

    /**
     * Remove a task from task the scheduling queue
     *
     * @param handler
     *      A {@link TaskHandler} instance
     * @return
     *      {@code true} if the task was removed successfully from the tasks polling queue,
     *      {@code false} otherwise
     */
    protected boolean remove(TaskHandler handler) {
        final result = runningQueue.remove(handler)
        if( result )
            resourceTracker?.release(handler)
        return result
    }

    /**
     * Schedule a new task for execution
     *
     * @param handler
     *      A {@link TaskHandler} representing the task to be submitted for execution
     */
    @Override
    void schedule(TaskHandler handler) {
        pendingLock.lock()
        try{
            pendingQueue << handler
            taskAvail.signal()  // signal that a new task is available for execution
            notifyTaskPending(handler)
            log.trace "Scheduled task > $handler"
        }
        finally {
            pendingLock.unlock()
        }
    }

    /**
     * Evicts a task from the processing tasks queue
     *
     * @param handler
     *      A {@link TaskHandler} instance
     * @return
     *      {@code true} when the specified task was successfully removed from polling queue,
     *      {@code false} otherwise
     */
    @Override
    boolean evict(TaskHandler handler) {
        if( !handler ) {
            return false
        }

        if( remove(handler) ) {
            pendingLock.lock()
            try {
                slotAvail.signal()
                return true
            }
            finally {
                pendingLock.unlock()
            }
        }

        return false
    }

    /**
     * Launch the monitoring thread
     *
     * @return
     *      The monitor object itself
     */
    @Override
    TaskMonitor start() {
        log.debug ">>> barrier register (monitor: ${this.name})"
        session.barrier.register(this)

        this.taskCompleteLock = new ReentrantLock()
        this.taskComplete = taskCompleteLock.newCondition()

        this.pendingLock = new ReentrantLock()
        this.taskAvail = pendingLock.newCondition()
        this.slotAvail = pendingLock.newCondition()

        //
        this.submitRateLimit = createSubmitRateLimit()

        // remove pending tasks on termination
        session.onShutdown { this.cleanup() }

        // launch the thread polling the queue
        Threads.start('Task monitor') {
            try {
                pollLoop()
            }
            catch (Throwable e) {
                log.debug "Unexpected error in tasks monitor pool loop", e
            }
            finally {
                log.debug "<<< barrier arrives (monitor: ${this.name}) - terminating tasks monitor poll loop"
                session.barrier.arrive(this)
            }
        }

        // launch daemon that submits tasks for execution
        Threads.start('Task submitter', this.&submitLoop)

        return this
    }

    protected RateLimiter createSubmitRateLimit() {
        final limit = config.getExecConfigProp(name, 'submitRateLimit', null) as String
        if( !limit )
            return null

        final tokens = limit.tokenize('/')
        if( tokens.size() == 2 ) {
            /*
             * the rate limit is provide num of task over a duration
             * - eg. 100 / 5 min
             * - ie. max 100 task per 5 minutes
             */

            final X = tokens[0].trim()
            final Y = tokens[1].trim()

            return newRateLimiter(X, Y, limit)
        }

        /*
         * the rate limit is provide as a duration
         * - eg. 200 min
         * - ie. max 200 task per minutes
         */

        final matcher = (limit =~ RATE_FORMAT)
        if( !matcher.matches() )
            throw new IllegalArgumentException("Invalid submit-rate-limit value: $limit -- It must be provide using the following format `num request sec|min|hour` eg. 10 sec ie. max 10 tasks per second")

        final num = matcher.group(1) ?: '_'
        final unit = matcher.group(2) ?: 'sec'

        return newRateLimiter(num, "1 $unit", limit)
    }

    private RateLimiter newRateLimiter( String X, String Y, String limit ) {
        if( !X.isInteger() )
            throw new IllegalArgumentException("Invalid submit-rate-limit value: $limit -- It must be provided using the following format `num request / duration` eg. 10/1s")

        final num = Integer.parseInt(X)
        final duration = Y.isInteger() ? Duration.of( Y+'sec' ) : ( Y[0].isInteger() ? Duration.of(Y) : Duration.of('1'+Y) )
        long seconds = duration.toSeconds()
        if( !seconds )
            throw new IllegalArgumentException("Invalid submit-rate-limit value: $limit -- The interval must be at least 1 second")

        log.debug "Creating submit rate limit of $num submissions per $seconds seconds"
        return RateLimiter.create( num / seconds as double )
    }

    private void awaitTasks() {
        pendingLock.lock()
        try {
            if( pendingQueue.size()==0 ) {
                taskAvail.await()
            }
        }
        finally {
            pendingLock.unlock()
        }
    }

    private void awaitSlots() {
        pendingLock.lock()
        try {
            slotAvail.await(1, TimeUnit.SECONDS)
        }
        finally {
            pendingLock.unlock()
        }
    }

    /**
     * Wait for new tasks and submit for execution when a slot is available
     */
    protected void submitLoop() {
        while( true ) {
            // wait for at least at to be available
            awaitTasks()

            // try to submit all pending tasks
            int processed = submitPendingTasks()

            // if no task has been submitted wait for a new slot to be available
            if( !processed ) {
                Throttle.after(dumpInterval) { dumpSubmitQueue() }
                awaitSlots()
            }
        }
    }

    /**
     * Implements the polling strategy
     */
    protected void pollLoop() {

        int iteration=0
        int previous=-1
        while( true ) {
            final long time = System.currentTimeMillis()
            final tasks = new ArrayList(runningQueue)
            final sz = tasks.size()
            ++iteration
            if( log.isTraceEnabled() && sz!=previous ) {
                log.trace "Scheduler queue size: ${sz} (iteration: ${iteration})"
                previous = sz
            }

            // check all running tasks for termination
            checkAllTasks(tasks)

            // Check !hasInFlightSubmissions() BEFORE runningQueue.size()==0: submissions
            // move from inFlight -> runningQueue in the opposite order (addAll then
            // releaseInFlight), so reading inFlight first prevents exiting while a
            // newly admitted task is transitioning into runningQueue.
            final shouldBreak
                    =  (session.isTerminated() && !hasInFlightSubmissions() && runningQueue.size()==0 && pendingQueue.size()==0)
                    || (session.isCancelled() && !hasInFlightSubmissions() && runningQueue.size()==0) // cancel is set when error 'finish' is set, therefore tasks in the pending queue should not be taken in consideration
                    || session.isAborted()
            if( shouldBreak ) {
                break
            }

            await(time)

            if( session.isAborted() ) {
                break
            }

            // dump this line every two minutes
            Throttle.after(dumpInterval) {
                dumpRunningQueue()
                dumpCurrentThreads()
            }
        }
    }

    protected dumpCurrentThreads() {
        log.trace "Current running threads:\n${SysHelper.dumpThreads()}"
    }

    protected void dumpRunningQueue() {

        try {
            def pending = runningQueue.size()
            if( !pending ) {
                log.debug "!! executor $name > No more task to compute -- ${session.dumpNetworkStatus() ?: 'Execution may be stalled'}"
                return
            }

            def msg = []
            msg << "!! executor $name > tasks to be completed: ${runningQueue.size()} -- submitted tasks are shown below"
            // dump the first 10 tasks
            def i=0; def itr = runningQueue.iterator()
            while( i++<10 && itr.hasNext() )
                msg << "~> ${itr.next()}"
            if( pending>i )
                msg << ".. remaining tasks omitted."
            log.debug msg.join('\n')
        }
        catch (Throwable e) {
            log.debug "Unexpected exception dumping run queue", e
        }
    }

    protected void dumpSubmitQueue() {
        try {
            def pending = pendingQueue.size()
            if( !pending )
                return

            def msg = []
            msg << "%% executor $name > tasks in the submission queue: ${pending} -- tasks to be submitted are shown below"
            // dump the first 10 tasks
            def i=0; def itr = pendingQueue.iterator()
            while( i++<10 && itr.hasNext() )
                msg << "~> ${itr.next()}"
            if( pending>i )
                msg << ".. remaining tasks omitted."
            log.debug msg.join('\n')
        }
        catch (Throwable e) {
            log.debug "Unexpected exception dumping submit queue", e
        }
    }


    /**
     * Await for one or more tasks to be processed
     *
     * @param time
     *      The wait timeout in millis
     */
    protected void await( long time ) {
        def delta = this.pollIntervalMillis - (System.currentTimeMillis() - time)
        if( delta <= 0 )
            return

        taskCompleteLock.withLock {
            taskComplete.await( delta, TimeUnit.MILLISECONDS )
        }
    }

    /**
     * Signal that a task has been completed
     */
    @Override
    void signal() {
        taskCompleteLock?.withLock {
            taskComplete.signal()
        }
    }

    protected void setupBatchCollector(List<TaskHandler> queue) {
        Map<Class,BatchContext> collectors
        for( int i=0; i<queue.size(); i++ ) {
            final TaskHandler handler = queue.get(i)
            // ignore tasks but BatchHandler
            if( handler instanceof BatchHandler ) {
                // create the main collectors map
                if( collectors == null )
                    collectors = new LinkedHashMap<>()
                // create a collector instance for all task of the same class
                BatchContext c = collectors.getOrCreate(handler.getClass()) { new BatchContext() }
                // set the collector in the handler instance
                handler.batch(c)
            }
        }
    }

    /**
     * Check and update the status of queued tasks
     */
    protected void checkAllTasks(List<TaskHandler> queue) {

        // -- find all task handlers that are *batch* aware
        //    this allows to group multiple calls to a remote system together
        setupBatchCollector(queue)

        // -- iterate over the task and check the status
        for( int i=0; i<queue.size(); i++ ) {
            final handler = queue.get(i)
            try {
                checkTaskStatus(handler)
            }
            catch (Throwable error) {
                // At this point NF assumes job is not running, but there could be errors at monitoring that could leave a job running (#5516).
                // In this case, NF needs to ensure the job is killed.
                handler.kill()
                handleException(handler, error)
            }
        }

    }

    /**
     * Loop over the queue of pending tasks and submit all
     * of which satisfy the {@link #canSubmit(nextflow.processor.TaskHandler)}  condition
     *
     * @return The number of tasks submitted for execution
     */
    protected int submitPendingTasks() {

        int count = 0
        def itr = pendingQueue.iterator()
        while( itr.hasNext() && canAcceptSubmissions() ) {
            final handler = itr.next()
            submitRateLimit?.acquire()
            boolean forked = false
            try {
                if( !canSubmit(handler) )
                    continue

                count++
                handler.incProcessForks()
                forked = true
                submit(handler)
            }
            catch ( Throwable e ) {
                if( !canAcceptSubmissions() ) {
                    log.debug "Ignoring task submission error -- monitor no longer accepting submissions > $handler -- cause: ${e.message}"
                    if( forked ) {
                        evict(handler)
                        handler.decProcessForks()
                    }
                    itr.remove()
                    break
                }
                handleSubmitException(handler, e, forked)
            }
            // remove processed handler either on successful submit or failed one (managed by catch section)
            // when `canSubmit` return false the handler should be retained to be tried in a following iteration
            itr.remove()
        }

        return count
    }


    /**
     * Handle an error raised while submitting a task. Since the task
     * never ran, it is finalized here unless it is retried.
     *
     * A task array is handled as the failure of each of its child tasks.
     * Each failed task is reported to the observers before the session is faulted.
     *
     * @param forked Whether a fork slot was acquired for the task, i.e. the
     *      error was raised after the task was accepted for submission
     */
    final protected void handleSubmitException( TaskHandler handler, Throwable error, boolean forked ) {
        // release the fork slot even if the task never reached the running queue
        if( forked ) {
            evict(handler)
            handler.decProcessForks()
        }
        final handlers = handler.task instanceof TaskArrayRun
            ? (handler.task as TaskArrayRun).children
            : List.of(handler)
        // report every task before the fault: a fault that aborts the session completes
        // the flow, after which observers such as the Platform one drop task events
        TaskFault fault = null
        TaskHandler faulted = null
        try {
            for( TaskHandler it : handlers ) {
                final result = it.task.processor.finalizeFailedTask(it, error)
                if( fault == null && result instanceof TaskFault ) {
                    fault = result as TaskFault
                    faulted = it
                }
                session.notifyTaskComplete(it)
            }
        }
        finally {
            if( fault )
                session.fault(fault, faulted)
        }
    }

    /**
     * Handle an error raised while checking the status of a task.
     *
     * The task is finalized here only if it is still in the running queue,
     * since {@link #checkTaskStatus} evicts a completed task before finalizing it.
     * Otherwise the error was raised during or after finalization, and the
     * task must not be finalized again.
     */
    final protected void handleException( TaskHandler handler, Throwable error ) {
        def fault = null
        try {
            if( evict(handler) ) {
                handler.decProcessForks()
                fault = handler.task.processor.finalizeFailedTask(handler, error)
                session.notifyTaskComplete(handler)
            }
            else {
                fault = handler.task.processor.resumeOrDie(handler.task, error, handler.getTraceRecord())
                log.trace "Task fault (1): $fault"
            }
        }
        finally {
            // abort the session if a task task was returned
            if (fault instanceof TaskFault) {
                session.fault(fault, handler)
            }
        }
    }


    /**
     * Check the status of the given task
     *
     * @param handler
     *      The {@link TaskHandler} instance of the task to check
     */
    protected void checkTaskStatus( TaskHandler handler ) {
        assert handler

        // check if it is started
        if( handler.checkIfRunning() ) {
            log.trace "Task started > $handler"
            session.notifyTaskStart(handler)
        }

        // check if it is terminated
        boolean timeout=false
        if( handler.checkIfCompleted() || (timeout=handler.isSubmitTimeout()) ) {
            final state = timeout ? 'timed-out' : 'completed'
            log.debug "Task $state > $handler"
            // decrement forks count
            handler.decProcessForks()

            // since completed *remove* the task from the processing queue
            // note: this must happen before finalizing the task, see handleException
            evict(handler)

            // check if submit timeout is reached
            if( timeout ) {
                try { handler.kill() } catch( Throwable t ) { log.warn("Unable to cancel task ${handler.task.lazyName()}", t) }
                handler.task.error = new ProcessSubmitTimeoutException("Task '${handler.task.lazyName()}' could not be submitted within specified 'maxAwait' time: ${handler.task.config.getMaxSubmitAwait()}")
            }

            // finalize the task asynchronously
            if( enableAsyncFinalizer ) {
                finalizerPool.submit( ()-> safeFinalizeTask(handler) )
            }
            else {
                finalizeTask(handler)
            }
        }
    }

    protected void safeFinalizeTask(TaskHandler handler) {
        try {
            finalizeTask(handler)
        }
        catch (Throwable t) {
            log.error "Unexpected error while finalizing task '${handler.task.name}' - cause: ${t.message}"
            session.abort(t)
        }
    }

    protected void finalizeTask( TaskHandler handler ) {
        // finalize the task execution
        final fault = handler.task.processor.finalizeTask(handler)

        // notify task completion
        session.notifyTaskComplete(handler)

        // abort the execution in case of task failure
        if( fault instanceof TaskFault ) {
            session.fault(fault, handler)
        }
    }

    /**
     * Kill tasks whose in-flight submission completed after {@link #cleanup()}
     * closed the monitor. Notifications are intentionally omitted because
     * shutdown observers may already have completed.
     */
    private void killLateTasks(List<TaskHandler> handlers) {
        if( session.disableJobsCancellation ) {
            log.debug "Late in-flight tasks were not cancelled as requested (${handlers.size()})"
            return
        }
        log.warn "Killing late in-flight task submission (${handlers.size()})"
        // Clear any interrupt set by executor shutdown so handler.kill() (such as
        // submitting to a ThrottlingExecutor reaper) is not aborted by InterruptedException
        final interrupted = Thread.interrupted()
        final batch = new BatchCleanup()
        try {
            for( TaskHandler handler : handlers ) {
                try {
                    if( handler instanceof GridTaskHandler ) {
                        ((GridTaskHandler)handler).batch = batch
                    }
                    handler.kill()
                }
                catch( Throwable e ) {
                    log.warn "Failed to kill late in-flight task ${handler} -- cause: ${e.message}"
                }
                if( handler.task )
                    handler.task.aborted = true
            }
            try {
                batch.kill()
            }
            catch( Throwable e ) {
                log.warn "Failed to kill late in-flight tasks ${batch} -- cause: ${e.message}"
            }
        }
        finally {
            if( interrupted )
                Thread.currentThread().interrupt()
        }
    }

    /**
     * Kill all pending jobs when current execution session is aborted
     */
    protected void cleanup() {
        admissionLock.lock()
        try {
            closed = true
        }
        finally {
            admissionLock.unlock()
        }

        if( !runningQueue.size() )
            return
        if( session.disableJobsCancellation ) {
            log.debug "Running tasks were not cancelled as requested (${runningQueue.size()})"
            return
        }

        log.warn "Killing running tasks (${runningQueue.size()})"

        def batch = new BatchCleanup()
        TaskHandler handler
        while( (handler = runningQueue.poll()) != null ) {
            try {
                if( handler instanceof GridTaskHandler ) {
                    ((GridTaskHandler)handler).batch = batch
                }
                handler.kill()
            }
            catch( Throwable e ) {
                log.debug "Failed to kill pending tasks: ${handler} -- cause: ${e.message}"
            }

            // notify task completion
            handler.task.aborted = true
            session.notifyTaskComplete(handler)
        }

        try {
            batch.kill()
        }
        catch( Throwable e ) {
            log.debug "Failed to kill pending tasks ${batch} -- cause: ${e.message}"
        }
    }

    /**
     * The queue of tasks pending for submission to the underlying execution system
     */
    protected Queue<TaskHandler> getPendingQueue() {
        return pendingQueue
    }

    protected void notifyTaskPending(TaskHandler handler) {
        if( handler.task instanceof TaskArrayRun ) {
            final task = handler.task as TaskArrayRun
            for( TaskHandler it : task.children )
                session.notifyTaskPending(it)
        }
        else {
            session.notifyTaskPending(handler)
        }
    }

}

