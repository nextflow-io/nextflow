# Eager cleanup of task outputs with lineage-based resume

- Authors: Ben Sherman
- Status: draft
- Deciders: Ben Sherman
- Date: 2026-12-30
- Tags: cleanup, resume, lineage, work-dir

Technical Story: [#452](https://github.com/nextflow-io/nextflow/issues/452), [#3849](https://github.com/nextflow-io/nextflow/pull/3849)

## Summary

Add `cleanup = 'eager'` to delete each task output file during the run, as soon as it has been published and no task can still use it. Tasks whose outputs were deleted can still be resumed, using the lineage of the deleted files, and deleted files are restored on demand by re-executing the tasks that produced them.

## Problem Statement

Every task output stays in the work directory until the run ends, so the peak disk usage of a run is roughly the sum of all intermediate files. For large pipelines (many samples, large intermediate files such as BAMs) this is often the limiting factor for where a pipeline can run, and users work around it by splitting runs into batches or by deleting files by hand.

The existing `cleanup = true` option deletes the entire work directory at the end of a successful run. It doesn't reduce the peak usage, and it prevents the run from being resumed.

Deleting files during the run raises three problems:

1. **When is a file no longer needed?** A file can be consumed by tasks that haven't been created yet, and it may still need to be published, either by a `publishDir` directive (attached to the task) or by a workflow output (defined at the workflow level, so the task doesn't know which of its outputs will be published).

2. **Resume depends on the work directory.** A task is resumed only if its outputs still exist, and a downstream task is hashed from the path, size and modification time of its input files. Once a file is deleted, the task that produced it can't be resumed, and neither can anything downstream of it, so a resumed run re-executes the whole pipeline.

3. **Restoring a deleted file.** If a task must be re-executed on resume (e.g. its script changed) and one of its inputs was deleted, the input must be recreated.

## Goals or Decision Drivers

- Reduce the peak disk usage of the work directory, not just the final size
- No changes to pipeline code: cleanup is enabled with a config option
- Keep resume working: an unchanged resume executes nothing, and a resume after a change executes only the affected tasks (plus whatever is needed to restore their deleted inputs)
- Never delete a file that may still be needed; when in doubt, keep it
- Keep the design simple enough to reason about, and accept known limitations where the general solution is much more complex

## Non-goals

- Tracking files that are read or written by operators or workflow logic (e.g. `splitCsv`, `.text`, `collectFile`)
- Deleting Nextflow helper files (`.command.*`), staged foreign files, or files published as symlinks
- Sharing a cache with other runs (e.g. a custom cache provided by a plugin), since another run may still use a deleted file

## Considered Options

Cleanup:

- **C1.** Delete the work directory at the end of the run (existing `cleanup = true`)
- **C2.** Explicit temporary outputs, declared by the pipeline author on each output (e.g. [#3818](https://github.com/nextflow-io/nextflow/pull/3818))
- **C3.** Automatic eager cleanup, using the workflow DAG to determine the consumers of each output

Resume:

- **R1.** No resume support: tasks whose outputs were deleted are re-executed
- **R2.** Optimistic resume from lineage, restoring deleted files on demand by re-executing their producers
- **R3.** Restore deleted files from their published copies

## Pros and Cons of the Options

### C1. Delete the work directory at the end of the run

- Good, because it is trivial and already exists
- Bad, because it doesn't reduce peak disk usage
- Bad, because the run can't be resumed

### C2. Explicit temporary outputs

- Good, because the pipeline author decides what may be deleted
- Bad, because it requires changes to every pipeline (and module) to benefit
- Bad, because Nextflow still has to determine when a temporary file is no longer needed, so it doesn't avoid the consumer tracking of C3
- Bad, because whether an output is temporary depends on how the process is used (e.g. whether the output is published), which the process author doesn't know

### C3. Automatic eager cleanup

- Good, because it works for existing pipelines with a single config option
- Good, because it frees each file as early as the DAG allows
- Bad, because a file is only safe to delete if every possible consumer is known, which limits what can be tracked (see [Consumers](#consumers))

### R1. No resume support

This is what the [nf-boost](https://github.com/bentsherman/nf-boost) cleanup does.

- Good, because it is simple
- Bad, because resuming a run re-executes everything downstream of a deleted file, i.e. nearly the whole pipeline, which makes eager cleanup unusable for most development and production workflows

### R2. Optimistic resume from lineage

- Good, because an unchanged resume executes nothing, even though the files are gone
- Good, because only the files that are actually needed are restored, by re-executing only the tasks that produced them
- Good, because it builds on the data lineage store, which already records the path, size and modification time of each task output
- Bad, because it requires lineage to be enabled for the run that deleted the files
- Bad, because a restored task must reproduce the same output file names
- Bad, because restoring the inputs of a task that consumes many upstream outputs (e.g. via `collect`) re-executes all of the upstream tasks, unless the restored files can be copied from their published copies (R3)

### R3. Restore from published copies

- Good, because restoring a file is a copy instead of a re-execution
- Bad, because it only works for files that were published, and requires verifying that the published copy is unchanged
- Bad, because published copies may be remote, slow to copy back, or modified by the user
- Good, because restores stop at the first published file, so changing a terminal `collect` step doesn't re-execute the upstream tasks

## Solution or decision outcome

Implement automatic eager cleanup (C3) with optimistic resume from lineage (R2). A deleted file is restored from its published copy when the copy is up to date (R3), otherwise by re-executing the task that produced it (R2).

## Rationale & discussion

### Cleanup

Eager cleanup is implemented by `CleanupObserver`, a trace observer that is created when `cleanup = 'eager'`.

When the workflow begins, the observer traverses the DAG to find, for each process output, the set of processes that may consume it (following edges through operators) and whether it may be published by a workflow output (following operator output channels to the channels published by the entry workflow). If a process may forward input files as an output (`includeInputs`), the consumers of that output are added as indirect consumers of the upstream output. For typed processes, forwarded inputs are detected per task when it completes: an output file that the task didn't create inherits the consumers of that output.

During the run, the observer tracks each output file and deletes it once:

- it has been published, or it won't be published: a file is marked as published when a `publishDir` directive or workflow output publishes it, or when all workflow outputs are complete and no `publishDir` directive matches it
- every process that may consume it is closed (all of its tasks have been created)
- every task that consumes it has completed, including retries
- it was not published as a symlink, since deleting it would break the published file

Events (task pending, task completed or cached, file published, workflow output completed, process closed) are queued and handled on a single background thread every few seconds, so the cleanup state doesn't need to be thread-safe and doesn't slow down the task lifecycle.

The outputs of cached tasks are tracked in the same way as completed tasks, so files left over from a previous run (e.g. one that was killed or ran without eager cleanup) are deleted on resume. Only files inside the task work directory are deleted, which excludes `storeDir` outputs.

#### Consumers

Only processes are considered consumers. Operators and workflow logic can read files at arbitrary points (e.g. `splitCsv`, `.text`, a closure in `map`) and there is no general way to know when they are done with a file. Treating every operator that touches a file as a consumer would require tracking files through arbitrary values and closures, which is much more complex and would make cleanup unpredictable.

Instead, this is a documented limitation: a file read by an operator may be deleted before it is read, and the recommended practice is to move such file I/O into a native (`exec:`) process, which is tracked like any other process. Supporting operators may be revisited in the future.

### Resume

Resume support is implemented in the `nf-lineage` module, as a `TaskCacheStrategy` and a `TaskHasherFactory`, and is enabled when eager cleanup and lineage are both enabled, the run is resumed, and the default cache is used.

- **Resuming a task with deleted outputs.** If any output file recorded in a task's lineage is missing from its work directory, the normal resume is skipped, since it only requires each non-optional output to match something and would accept a task whose deleted outputs were optional or matched a glob pattern along with files that still exist. Instead, its output files are loaded from its lineage record and the task is resumed with those files marked as deleted (`TaskRun.deletedOutputs`). The task output collector treats a deleted file as existing, so the task emits the same outputs as the previous run.

- **Hashing a deleted input.** A downstream task hashes each deleted input file from its lineage metadata (path, size and modification time) instead of the file itself, which produces the same hash as the original file. Tasks that hash their inputs by content (`cache 'deep'` or `cache 'sha256'`) can't do this, so they are re-executed.

- **Restoring a deleted input.** When a task must be executed and one of its inputs was deleted, the task that produced it is re-executed under its own hash in the next free attempt directory (e.g. `ab/cdef…-2`, the same layout as a retry), with `TaskRun.restoreDir` set to the original work directory. When it completes, its missing output files are moved back to the original work directory and the attempt directory is deleted. The restored task is not bound, published or cached, so the cache entry of the original task is kept. Using a separate directory ensures that outputs that were not deleted are not rewritten (which would change their modification time and the hash of downstream tasks), and that a failed restore never leaves partial outputs in the original work directory. A restored task restores its own deleted inputs first, so restores work recursively, and independent restores run in parallel. Restores are driven by the lineage of the deleted file, not by the current DAG, so they work even if processes were added between runs. If a restored task doesn't reproduce a deleted input file (e.g. its name contains a timestamp), the consuming task fails with an error that names the file and the producing task.

- **Restoring from a published copy.** Before re-executing a producer, each deleted input file that the task needs is looked up in the workflow outputs published by previous runs of the session (lineage records each published file with the task output it was published from). If a published copy still has the size and modification time recorded when it was published, it is copied back to the original path (through a temporary file, so that the original path is never partially written), and the producer is re-executed only for the files that couldn't be copied. A file needed by several tasks at once (e.g. a reference file used by every sample) is copied only once, and the other tasks wait for the copy in progress. Since a copied file doesn't need its own inputs, restores stop at the first published file. Only workflow outputs (and `publishDir` targets inside the output directory) are recorded by lineage, so other published files can't be used.

- **Resetting the modification time.** A restored file (copied or re-executed) has a new modification time. If its size matches the original file, its modification time is reset to that of the original file (from lineage), so that it has the same hash as the original file. This keeps downstream tasks cached on a later resume even if the restored file was not deleted again (e.g. the run was killed), and preserves the relative modification times of files (e.g. an index that must not be older than its data file). This is best effort, since object storage doesn't support setting the modification time.

- **Republishing a deleted output.** If a deleted output was published by a workflow output in a previous run of the session and the published copy has since changed, the task that produced it is re-executed so that it is published again. Conversely, the file publisher keeps an existing target if its source was deleted.

Restored files are tracked by the cleanup observer, so they are deleted again once they are no longer needed. A task is marked as a consumer of its deleted input files before they are restored, so that a restored file is not deleted again before the task is launched. Re-executed restores are tracked like any other task output, and files copied from a published copy are reported to the cleanup observer when they are copied.

### Limitations

- Files read by operators or workflow logic may be deleted before they are read (see [Consumers](#consumers))
- Deleted files that were not published by a workflow output are restored by re-executing the tasks that produced them, so re-executing a task that consumes many unpublished upstream outputs (e.g. via `collect`) re-executes all of the upstream tasks
- Output file names must be deterministic for tasks to be restored
- Only the outputs of tasks that complete (or are cached) are tracked. A task that fails or is aborted (e.g. because another task failed, or the run was killed) keeps its output files, even if it wrote all of them before it was stopped. On resume, it is executed again in a new work directory, and its previous work directory is left as is, as without eager cleanup
- Lineage must be enabled for deleted outputs to be resumed. Outputs deleted by a run without lineage, or the outputs of cached tasks whose producing run didn't record lineage, can't be resumed and are re-executed. Nextflow warns on every run that enables eager cleanup without lineage, rather than only on resume, when the outputs are already gone. Eager cleanup is still allowed without lineage, for runs that will never be resumed
- Tasks with `cache 'deep'` or `cache 'sha256'` are re-executed if their inputs were deleted
- Disabled with a custom cache provided by a plugin, since the cache may be shared with other runs
- A file that is published by both `publishDir` and a workflow output may be deleted after the first publish
- Files owned by another user (e.g. root-owned files created by a Docker container) can't be deleted and are left behind with a warning
- On Google Batch without Fusion, directory outputs can't be resumed. The work directory is mounted with gcsfuse, which creates a placeholder object for each directory a task creates, and the Google Cloud Storage file system can't delete it. After cleanup, a directory output still exists as an empty directory, so on resume its task is cached with an empty output and its consumers fail. Fusion doesn't have this problem
- On object storage, the modification time of a restored file can't be reset. If a run fails before a restored file is deleted again, the file is hashed from its new modification time on resume, so the tasks that consume it are re-executed, and the outputs of their previous executions are left behind

### Future work

- **Restore from other published copies.** Lineage only records files published into the output directory, so files published elsewhere by `publishDir` can't be used to restore deleted files.
- **Operators as consumers.** Revisit whether some operators (e.g. `splitCsv`, `collectFile`) can be tracked as consumers without tracking arbitrary closures.

## Links

- Builds on [Data lineage](20250508-data-lineage.md)
- Relates to [Typed processes](20251017-typed-processes.md) (forwarded inputs)
- Relates to [Workflow outputs](20251020-workflow-outputs.md) (publishing)

## More information

- [What is an ADR and why should you use them](https://github.com/thomvaill/log4brains/tree/master#-what-is-an-adr-and-why-should-you-use-them)
- [ADR GitHub organization](https://adr.github.io/)
