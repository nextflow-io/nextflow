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

import java.nio.file.Files
import java.util.concurrent.locks.Lock
import java.util.concurrent.locks.ReentrantLock

import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import nextflow.executor.TaskArrayExecutor
import nextflow.file.FileHelper
import nextflow.util.CacheHelper
import nextflow.util.Duration
import nextflow.util.Escape
/**
 * Task monitor that batches tasks and submits them as job arrays
 * to an underlying task monitor.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
@Slf4j
@CompileStatic
class TaskArrayCollector {

    /**
     * The set of directives which are used by the job array.
     */
    private static final List<String> ARRAY_DIRECTIVES = [
            'accelerator',
            'arch',
            'clusterOptions',
            'cpus',
            'disk',
            'machineType',
            'memory',
            'queue',
            'resourceLabels',
            'resourceLimits',
            'time',
            // only needed for container-native executors and/or Fusion
            'container',
            'containerOptions',
            // only needed when using Wave
            'conda',
    ]

    private TaskProcessor processor

    private TaskArrayExecutor executor

    private int arraySize

    private Duration timeout

    private Timer timer

    private TimerTask pendingSubmit

    private Lock sync = new ReentrantLock()

    private List<TaskRun> array

    private boolean closed = false

    TaskArrayCollector(TaskProcessor processor, TaskArrayExecutor executor, int arraySize, Duration timeout=null) {
        this.processor = processor
        this.executor = executor
        this.arraySize = arraySize
        this.timeout = timeout
        this.array = new ArrayList<>(arraySize)
    }

    /**
     * Add a task to the current array, and submit the array when it
     * reaches the desired size or when the timeout elapses.
     *
     * @param task
     */
    void collect(TaskRun task) {
        sync.lock()
        try {
            // submit task directly if the collector is closed
            // or if the task is retried (since it might have dynamic resources)
            if( closed ) {
                executor.submit(task)
                return
            }

            // start the timeout when a new array is started
            if( timeout && array.isEmpty() )
                scheduleSubmit()

            // add task to the array
            array.add(task)

            // submit job array when it is ready
            if( array.size() == arraySize )
                flush()
        }
        finally {
            sync.unlock()
        }
    }

    private void scheduleSubmit() {
        if( !timer )
            timer = new Timer("TaskArrayCollector-${processor?.name}".toString(), true)
        pendingSubmit = new TimerTask() {
            @Override
            void run() { submitOnTimeout(this) }
        }
        timer.schedule(pendingSubmit, timeout.toMillis())
    }

    /**
     * Submit the current array, or the task itself if there is only one.
     */
    private void flush() {
        pendingSubmit?.cancel()
        pendingSubmit = null
        if( array.size() == 1 )
            executor.submit(array.first())
        else if( array.size() > 1 )
            executor.submit(createTaskArray(array))
        array = new ArrayList<>(arraySize)
    }

    /**
     * Submit the current array as a partial job array when the
     * timeout elapses before the array is full.
     *
     * @param source
     */
    private void submitOnTimeout(TimerTask source) {
        final session = processor.session
        Throwable error = null
        sync.lock()
        try {
            // ignore timeouts for arrays that were already submitted
            if( closed || source !== pendingSubmit || session.isAborted() )
                return
            log.debug "Submitting partial job array after timeout of ${timeout} (${array.size()} tasks) -- process: ${processor.name}"
            flush()
        }
        catch( Throwable e ) {
            error = e
        }
        finally {
            sync.unlock()
        }

        if( !error )
            return
        // the submission may be interrupted by the session shutting down
        if( session.isAborted() || session.isTerminated() ) {
            log.debug "Unable to submit job array for process '${processor.name}' -- cause: ${error.message ?: error}"
            return
        }
        log.error "Unable to submit job array for process '${processor.name}' -- cause: ${error.message ?: error}"
        session.abort(error)
    }

    /**
     * Close the collector, submitting any remaining tasks as a partial job array.
     */
    void close() {
        sync.lock()
        try {
            flush()
        }
        finally {
            timer?.cancel()
            closed = true
            sync.unlock()
        }
    }

    /**
     * Create the task run for a job array.
     *
     * @param tasks
     */
    protected TaskArrayRun createTaskArray(List<TaskRun> tasks) {
        // prepare child job launcher scripts
        final handlers = tasks.collect( t -> executor.createTaskHandler(t).withArrayChild(true) )
        processor.session.getArrayLauncherPool().prepare(handlers)

        // create work directory
        // from the work dirs rather than the hashes, which every attempt of a task shares
        final hash = CacheHelper.hasher( tasks.collect( t -> t.workDir.toUriString() ) ).hash()
        final workDir = FileHelper.getWorkFolder(executor.getWorkDir(), hash)
        Files.createDirectories(workDir)

        // create wrapper script
        final script = createArrayTaskScript(handlers)
        log.debug "Creating task array run >> $workDir\n$script"

        // create config for job array
        final rawConfig = new HashMap<String,Object>(ARRAY_DIRECTIVES.size())
        for( final key : ARRAY_DIRECTIVES ) {
            final value = processor.config.get(key)
            if( value != null )
                rawConfig[key] = value
        }

        // create job array
        final first = tasks.min( t -> t.index )
        final taskArray = new TaskArrayRun(
            id: first.id,
            index: first.index,
            processor: processor,
            type: processor.taskBody.type,
            config: new TaskConfig(rawConfig),
            context: new TaskContext(processor),
            hash: hash,
            workDir: workDir,
            script: script,
            children: handlers
        )
        taskArray.config.context = taskArray.context
        taskArray.config.process = taskArray.processor.name
        taskArray.config.executor = taskArray.processor.executor.name
        // the array job is submitted as a task on its own, therefore it needs the auto-derived
        // resource labels as much as the tasks it wraps -- see TaskProcessor#createTaskRun
        taskArray.config.setAutoResourceLabels(processor.session?.getAutoResourceLabels(), processor.session?.getAutoTaskLabelNames())

        return taskArray
    }

    /**
     * Create the wrapper script for a job array.
     *
     * @param array
     */
    protected String createArrayTaskScript(List<TaskHandler> array) {
        // get work directory and launch command for each task
        final workDirs = array.collect( h -> executor.getArrayWorkDir(h) )
        """
        array=( ${workDirs.collect( p -> Escape.path(p) ).join(' ')} )
        export nxf_array_task_dir=${getArrayIndexRef()}
        exec ${executor.getArrayLaunchCommand('$nxf_array_task_dir')}
        """.stripIndent().leftTrim()
    }

    protected String getArrayIndexRef() {
        final name = executor.getArrayIndexName()
        final start = executor.getArrayIndexStart()
        final index = start > 0 ? "${name} - ${start}" : name
        return '${array[' + index + ']}'
    }

}
