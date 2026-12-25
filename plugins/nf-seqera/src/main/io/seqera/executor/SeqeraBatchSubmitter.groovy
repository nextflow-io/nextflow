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

package io.seqera.executor

import java.util.concurrent.CompletableFuture
import java.util.concurrent.ExecutorService
import java.util.concurrent.Executors
import java.util.concurrent.LinkedBlockingQueue
import java.util.concurrent.TimeUnit
import java.util.concurrent.TimeoutException

import com.google.common.util.concurrent.ThreadFactoryBuilder
import groovy.transform.CompileStatic
import groovy.transform.TupleConstructor
import groovy.util.logging.Slf4j
import io.seqera.sched.api.schema.v1b1.InputFilesV1b1
import io.seqera.sched.api.schema.v1b1.TaskSubmissionV1b1
import io.seqera.sched.client.SchedClient
import nextflow.SysEnv
import nextflow.processor.TaskRun
import nextflow.util.Duration
import nextflow.util.Threads

/**
 * Batches task submissions to the Seqera scheduler API.
 *
 * @author Lorenzo Fontana <fontanalorenz@gmail.com>
 */
@Slf4j
@CompileStatic
class SeqeraBatchSubmitter {

    /** Maximum tasks per API call */
    static final int TASKS_PER_REQUEST = SysEnv.getInteger('NXF_SEQERA_TASK_PER_REQUEST', 100)

    /** Default flush interval */
    static final Duration REQUEST_INTERVAL = SysEnv.get('NXF_SEQERA_REQUEST_INTERVAL', '1 sec') as Duration

    /** Keep-alive interval - send empty submission to maintain run */
    static final Duration KEEP_ALIVE_INTERVAL = SysEnv.get('NXF_SEQERA_KEEP_ALIVE_INTERVAL', '60 sec') as Duration

    /** Maximum time a batch waits for the input files metrics of its tasks */
    static final Duration METRICS_TIMEOUT = SysEnv.get('NXF_SEQERA_METRICS_TIMEOUT', '30 sec') as Duration

    /** Number of threads statting input files, shared by the metrics computations of all tasks */
    static final int METRICS_POOL_SIZE = Math.max(1, SysEnv.getInteger('NXF_SEQERA_METRICS_POOL_SIZE', 20))

    /**
     * Holds a task handler, its prepared Task object, and async metrics computation
     */
    @TupleConstructor
    static class PendingTask {
        SeqeraTaskHandler handler
        TaskSubmissionV1b1 task
        CompletableFuture<InputFilesV1b1> metricsFuture
    }

    /** Queued by {@link #shutdown()} to wake the sender thread from its poll */
    private static final PendingTask WAKE_UP = new PendingTask()

    private final SchedClient client
    private final String runId
    private final Duration requestInterval
    private final Duration keepAliveInterval
    private final Closure onError
    private final LinkedBlockingQueue<PendingTask> pendingQueue = new LinkedBlockingQueue<>()
    private Thread sender
    private volatile boolean completed = false

    /**
     * Set when the run is terminated: the scheduler then rejects any new task,
     * so a failed submission is expected and the run needs no keep-alive
     */
    volatile boolean runTerminated

    /**
     * Set on an abort when the run stays active: tasks still queued are failed instead of sent
     */
    volatile boolean discardPending

    /** Executor pool statting input files for the metrics computation */
    private final ExecutorService metricsExecutor

    /** Computes input files metrics, caching file stats across the tasks of the run */
    private final InputFilesProfiler profiler

    /** Maximum time a batch waits for metrics, see {@link #METRICS_TIMEOUT} */
    protected Duration metricsTimeout = METRICS_TIMEOUT

    SeqeraBatchSubmitter(SchedClient client, String runId) {
        this(client, runId, REQUEST_INTERVAL, KEEP_ALIVE_INTERVAL)
    }

    SeqeraBatchSubmitter(SchedClient client, String runId, Duration requestInterval) {
        this(client, runId, requestInterval, KEEP_ALIVE_INTERVAL)
    }

    SeqeraBatchSubmitter(SchedClient client, String runId, Duration requestInterval, Duration keepAliveInterval, Closure onError=null) {
        this.client = client
        this.runId = runId
        this.requestInterval = requestInterval
        this.keepAliveInterval = keepAliveInterval
        this.onError = onError
        // Fixed size pool: a ThreadPoolExecutor with an unbounded queue never grows beyond its core size.
        // Daemon threads, so idle pool threads never keep the JVM alive if shutdown() is skipped
        final threadFactory = new ThreadFactoryBuilder()
                .setNameFormat('seqera-metrics-%d')
                .setDaemon(true)
                .build()
        this.metricsExecutor = Executors.newFixedThreadPool(METRICS_POOL_SIZE, threadFactory)
        this.profiler = new InputFilesProfiler(metricsExecutor)
    }

    /**
     * Start the sender thread that processes the batch queue
     */
    void start() {
        log.debug "[SEQERA] Starting batch submitter - interval=${requestInterval}"
        this.sender = Threads.start('Seqera-batch-submitter', this.&sendTasks0)
    }

    /**
     * Enqueue a task for batch submission.
     * Starts async computation of input files metrics immediately.
     */
    void submit(SeqeraTaskHandler handler, TaskSubmissionV1b1 task) {
        if (completed) {
            throw new IllegalStateException("Batch submitter has been shutdown")
        }

        pendingQueue.add(new PendingTask(handler, task, computeMetrics(handler.task)))
    }

    /**
     * Start the async computation of the input files metrics of a task
     */
    protected CompletableFuture<InputFilesV1b1> computeMetrics(TaskRun task) {
        try {
            return profiler.computeAsync(task?.inputFiles)
        }
        catch (Exception e) {
            // a failure must not prevent the task submission, resolveMetrics reports it
            return CompletableFuture.<InputFilesV1b1>failedFuture(e)
        }
    }

    /**
     * Signal completion and wait for sender thread to finish
     */
    void shutdown() {
        log.debug "[SEQERA] Shutting down batch submitter"
        completed = true
        if (sender) {
            pendingQueue.add(WAKE_UP)
            sender.join()
        }
        // Shutdown metrics executor
        metricsExecutor.shutdown()
        try {
            if (!metricsExecutor.awaitTermination(30, TimeUnit.SECONDS)) {
                metricsExecutor.shutdownNow()
            }
        }
        catch (InterruptedException e) {
            metricsExecutor.shutdownNow()
            Thread.currentThread().interrupt()
        }
        log.debug "[SEQERA] Batch submitter shutdown complete"
    }

    /**
     * Sender thread loop
     */
    protected void sendTasks0(dummy) {
        final List<PendingTask> batch = new ArrayList<>(TASKS_PER_REQUEST)
        long previous = System.currentTimeMillis()
        final long period = requestInterval.millis
        final long delay = period / 10 as long

        try {
            while (!completed || !pendingQueue.isEmpty()) {
                // Poll with timeout
                final PendingTask pending = pendingQueue.poll(delay, TimeUnit.MILLISECONDS)
                if (pending && !pending.is(WAKE_UP)) {
                    // Start the batch timer when first task arrives
                    if (batch.isEmpty()) {
                        previous = System.currentTimeMillis()
                    }
                    batch.add(pending)
                }

                // Check if we should flush
                final now = System.currentTimeMillis()
                final delta = now - previous

                if (!batch.isEmpty()) {
                    // Flush if: time elapsed OR batch full OR shutting down
                    if (delta > period || batch.size() >= TASKS_PER_REQUEST || completed) {
                        flushBatch(batch)
                        previous = System.currentTimeMillis()
                        batch.clear()
                    }
                }
                else if (delta > keepAliveInterval.millis && !runTerminated) {
                    // Keep-alive: send empty submission to maintain run
                    try {
                        log.debug "[SEQERA] Sending keep-alive for run ${runId}"
                        client.createTasks(runId, Collections.emptyList())
                    }
                    catch (Exception e) {
                        log.warn "[SEQERA] Keep-alive failed: ${e.message}"
                        // Don't crash the thread for keep-alive failures
                    }
                    // Always update timestamp to avoid rapid retry on failure
                    previous = System.currentTimeMillis()
                }
            }

            // Final flush of any remaining tasks
            if (!batch.isEmpty()) {
                flushBatch(batch)
            }
        }
        catch (Throwable e) {
            log.error "[SEQERA] Fatal error in batch submitter thread", e
            // Convert Throwable to Exception for handler API
            final Exception exception = e instanceof Exception ? (Exception) e : new RuntimeException(e)
            // Fail any tasks in the current batch
            for (PendingTask pending : batch) {
                try {
                    pending.handler.onBatchSubmitFailure(exception)
                }
                catch (Exception ex) {
                    log.warn "[SEQERA] Error failing batch task", ex
                }
            }
            // Drain and fail any remaining pending tasks
            drainAndFailPendingTasks(exception)
            // Invoke error callback to abort run
            if (onError) {
                try {
                    onError.call(e)
                }
                catch (Throwable t) {
                    log.warn "[SEQERA] Error in failure callback", t
                }
            }
        }
    }

    /**
     * Drain the pending queue and fail all tasks with the given error
     */
    private void drainAndFailPendingTasks(Exception cause) {
        PendingTask pending
        while ((pending = pendingQueue.poll()) != null) {
            if (pending.is(WAKE_UP))
                continue
            try {
                pending.handler.onBatchSubmitFailure(cause)
            }
            catch (Exception e) {
                log.warn "[SEQERA] Error failing pending task", e
            }
        }
    }

    private void discardBatch(List<PendingTask> batch) {
        log.debug "[SEQERA] Discarding batch of ${batch.size()} tasks - run aborted"
        final cause = new IllegalStateException("Task not submitted - the run was aborted")
        for( PendingTask pending : batch ) {
            try {
                pending.handler.onBatchSubmitFailure(cause)
            }
            catch (Exception e) {
                log.warn "[SEQERA] Error failing discarded task", e
            }
        }
    }

    /**
     * Submit a batch of tasks to the scheduler API
     */
    protected void flushBatch(List<PendingTask> batch) {
        if( discardPending ) {
            discardBatch(batch)
            return
        }
        log.debug "[SEQERA] Submitting batch of ${batch.size()} tasks"

        try {
            // Resolve async metrics for all tasks in batch
            resolveMetrics(batch)

            // Extract Task objects for API call
            final List<TaskSubmissionV1b1> tasks = batch.collect { it.task }

            // Submit batch to API
            final response = client.createTasks(runId, tasks)
            final List<String> taskIds = response.getIds()

            // Validate response
            if (taskIds.size() != batch.size()) {
                throw new IllegalStateException("Seqera Scheduler API returned ${taskIds.size()} task IDs but submitted ${batch.size()} tasks")
            }

            // Map task IDs back to handlers
            for (int i = 0; i < batch.size(); i++) {
                final handler = batch[i].handler
                final taskId = taskIds[i]
                handler.setBatchTaskId(taskId)
            }

            log.debug "[SEQERA] Batch submission complete: ${taskIds.size()} tasks submitted"

        } catch (Exception e) {
            if( runTerminated )
                log.debug "[SEQERA] Batch of ${batch.size()} tasks rejected - run terminated -- cause: ${e.message}"
            else
                log.error "[SEQERA] Batch submission failed for ${batch.size()} tasks", e

            // Propagate failure to all handlers in this batch
            for (PendingTask pending : batch) {
                try {
                    pending.handler.onBatchSubmitFailure(e)
                } catch (Exception ex) {
                    log.warn "[SEQERA] Error handling batch failure for task", ex
                }
            }
        }
    }

    /**
     * Wait for and attach metrics to all tasks in the batch.
     * The whole batch shares a single deadline, so a slow computation does not
     * hold the batch: tasks whose metrics are not ready by then are sent without them.
     */
    private void resolveMetrics(List<PendingTask> batch) {
        final deadline = System.currentTimeMillis() + metricsTimeout.millis
        int timedOut = 0

        for (PendingTask pending : batch) {
            try {
                final remaining = Math.max(0L, deadline - System.currentTimeMillis())
                final metrics = pending.metricsFuture.get(remaining, TimeUnit.MILLISECONDS)
                if (metrics) {
                    pending.task.inputFiles(metrics)
                    log.debug "[SEQERA] Task `${pending.handler.task.name}` input files metrics: ${metrics}"
                }
            }
            catch (TimeoutException e) {
                log.debug "[SEQERA] Timeout computing input files metrics for task: ${pending.handler.task.name}"
                pending.metricsFuture.cancel(true)
                timedOut++
            }
            catch (Exception e) {
                log.warn "[SEQERA] Failed to compute input files metrics for task: ${pending.handler.task.name} - ${e.message}"
            }
        }

        if (timedOut)
            log.warn "[SEQERA] Input files metrics not ready within ${metricsTimeout} for ${timedOut} of ${batch.size()} tasks - submitting them without metrics"
    }
}
