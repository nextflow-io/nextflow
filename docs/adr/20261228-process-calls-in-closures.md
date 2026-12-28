# Process calls in operator closures

- Authors: Ben Sherman
- Status: draft
- Date: 2026-12-28
- Tags: lang, dataflow, processes, operators, static-types

## Summary

Allow a typed process to be called inside a `map` closure, where it takes and returns plain values. Several steps on the same sample can then be written as ordinary code, instead of being split into channels and joined back together. The workflow graph is still built before anything runs.

## Problem Statement

A process call takes a channel and returns a channel with only the process outputs. Anything else known about the sample has to be carried around the process and joined back by key.

Records and static typing removed the positional part of this problem (tuple reshaping), but not the need to split and rejoin. The [migration of nf-core/methylseq](https://github.com/nf-core/methylseq/pull/593) to typed processes and records shows what is left. Its 14 main workflow files (excluding utility subworkflows) contain:

| Pattern | Count |
|---|---|
| Process calls | 89 |
| `map` | 165, of which about 129 only build a record |
| `join` | 68 |
| `combine` | 41, of which 38 only add reference files or other named values |

Most of this logic exists to prepare a process input or to reattach a process output. Three patterns recur.

**Running a step only for some samples.** Samples with several FASTQ files are concatenated first. This takes two filters, a join and a mix:

```nextflow
ch_samples_multiple = ch_samples.filter { s -> s.reads.size() > (s.single_end ? 1 : 2) }
ch_samples_single = ch_samples.filter { s -> s.reads.size() <= (s.single_end ? 1 : 2) }

ch_fastq = ch_samples_multiple
    .map { s -> record(id: s.id, meta: s.meta, single_end: s.single_end) }
    .join(CAT_FASTQ(ch_samples_multiple).map { r -> record(id: r.id, reads: r.reads) }, by: 'id')
    .mix(ch_samples_single)
```

**Using an output next to its input.** Indexing a BAM file requires a join to put the index next to the file it was made from:

```nextflow
ch_dedup = ch_markdup.join(SAMTOOLS_INDEX(ch_markdup.map { r -> record(id: r.id, meta: r.meta, bam: r.bam) }), by: 'id')
```

**Collecting the results of a sample.** Each subworkflow ends with a chain of joins that reassembles one record per sample.

These joins recover a relationship that was known at the call site. They also have costs beyond verbosity:

- They depend on a unique key. Duplicate ids produce extra combinations instead of an error.
- Same-named fields overwrite each other. The linter reports four such warnings for `meta` in `FASTQ_ALIGN_DEDUP_BWAMETH` alone.
- `join` with `remainder: true` emits unmatched records only once both channels are complete, so a sample that skips an optional step waits for every other sample.

## Goals

- Express a sequence of steps on one sample without splitting and joining channels.
- Allow a process to be called conditionally per sample.
- Keep building the whole graph before execution, including the DAG, `-preview`, and the way a run completes.
- Preserve per-process behavior: `maxForks`, job arrays, error strategies, caching, resume, and configuration by process name.
- Keep the parallelism across samples that the equivalent channel logic has today.

## Non-goals

- Loops, which are covered by [`iterate`](20261228-iterate-function.md), or iteration with `reduce`.
- Replacing direct process calls. `FASTQC(ch_reads)` remains the default for a single step.
- Legacy processes. Their optional outputs and `each` inputs have no well-defined value for a single call.
- Calling workflows, agents or operators in closures. Subworkflows are a known limitation, see below.

## Considered Options

1. Keep the current model.
2. Merge the process output into its input record.
3. Pass a process in place of the closure: `ch.map(SALMON, index: fasta)`.
4. Process calls in `map` closures, with the processes wired up front.

## Pros and Cons of the Options

### 1. Keep the current model

- Good, because there is one way to call a process and nothing changes in the runtime.
- Bad, because the split-and-join logic above remains, and records alone do not remove it.

### 2. Merge outputs into the input record

- Good, because it removes many joins with a small change.
- Bad, because it moves workflow logic into the process definition. A process would have to accept and return fields that it does not use, which is what typed processes and records are meant to avoid.
- Bad, because it does not help with conditional steps, or with choosing which output to keep.
- Bad, because name collisions become more likely: most steps in an alignment workflow both take and emit `bam`.

### 3. Process in place of a closure

- Good, because it is simple to implement and allows chaining.
- Bad, because the input still has to be prepared in a separate `map`, and the original record is still lost.

### 4. Process calls in `map` closures

- Good, because it addresses all three patterns above.
- Good, because the set of processes is known from the source, so the graph is still fixed before execution.
- Bad, because `map` gets a second execution mode, with changes in the compiler and runtime.
- Bad, because it adds a second way to call a process.

## Solution

Adopt option 4. A typed process can be called in a closure passed directly to `map`, on a channel or a dataflow value. The call takes plain values, waits for the task to complete, and returns the process output as a plain value. A process with multiple outputs returns a record.

The conditional step above becomes:

```nextflow
ch_fastq = ch_samples.map { s ->
    s.reads.size() > (s.single_end ? 1 : 2)
        ? s + record(reads: CAT_FASTQ(s).reads)
        : s
}
```

## Rationale & discussion

### Example: a complete subworkflow

`FASTQ_ALIGN_DEDUP_BWAMETH` aligns, sorts, indexes, optionally marks duplicates, and collects statistics. Its core can be written as:

```nextflow
ch_results = ch_reads
    .combine(fasta: val_fasta, fai: val_fasta_index, bwameth_index: val_bwameth_index)
    .map { r ->
        def ref = record(fasta: r.fasta, fai: r.fai)

        def aligned = BWAMETH_ALIGN(r)
        def sorted = SAMTOOLS_SORT(aligned + ref + record(output_prefix: "${r.id}.sorted"))
        def sorted_index = SAMTOOLS_INDEX_ALIGNMENTS(sorted)

        def markdup = skip_deduplication
            ? null
            : PICARD_MARKDUPLICATES(sorted + ref + record(output_prefix: "${r.id}.markdup.sorted"))

        def sorted_bai = sorted + record(bai: sorted_index.bai)
        def flagstat = SAMTOOLS_FLAGSTAT(sorted_bai)
        def stats = SAMTOOLS_STATS(sorted_bai + ref)

        def dedup_index = markdup ? SAMTOOLS_INDEX_DEDUPLICATED(markdup) : null

        record(
            id: r.id,
            meta: r.meta,
            bam: markdup ? markdup.bam : sorted.bam,
            bai: dedup_index ? dedup_index.bai : sorted_index.bai,
            // ...
        )
    }
```

This is abbreviated. The full rewrite, including the GPU branch, tool arguments and all result fields, compares as follows for the `main:` block:

| | Before | After |
|---|---|---|
| Lines of code | 44 | 33 |
| `map` | 11 | 1 |
| `join` | 6 | 0 |
| `combine` | 5 | 1 |

In stub mode, the rewrite produces the same outputs as the current version, and resumes every task from its cache, with and without deduplication.

The line count understates the change. Each value has one name and one definition, and the result record states where each field comes from.

### Every call waits

A process call blocks the closure until its task completes. Steps in the same closure therefore run one after the other for a given sample, while different samples run in parallel. In the example, `SAMTOOLS_FLAGSTAT` and `SAMTOOLS_STATS` run in sequence, where today they run at the same time.

This is the simplest rule to implement and to explain: a call behaves like a function call. Independent steps that should run in parallel can be kept on separate channels, for example by calling them on the output of the `map`.

The alternative is to submit the task immediately and wait only when the result is first read. It preserves more parallelism, but the point where a closure waits becomes implicit, and the compiler has to track how each result is used. It could be added later without changing the meaning of existing code.

### Dataflow values

A closure cannot use a channel or dataflow value as a process argument. Reference files are usually a `Value<Path>`, so they must first be added with `combine`, as in the example. Reading `val_fasta` directly would be shorter, but it would hide the difference between plain and dataflow values, which the typed workflows decision chose to keep visible. The type checker and the runtime both report an error that points to `combine`.

### Building the graph up front

The compiler records which processes each closure calls, and passes their names to the `map` operator. When the operator is created, the runtime creates one task processor per process. The processor has no dataflow operator: each call submits a task through the [`TaskRunner`](https://github.com/nextflow-io/nextflow/pull/7685) of the process and waits for the returned future.

- **Completion.** The processors are registered before execution starts. They close when the source channel is complete and no closure is still running, so the completion model does not change.
- **Directives and configuration.** `maxForks` and process selectors apply per process, because there is one processor per process rather than one per call.
- **Caching.** The task hash uses the process name and task inputs, neither of which depends on how the process was called. Moving a call into a closure in the same workflow preserves the cache if its inputs are the same.
- **DAG and preview.** All processes appear in the graph, including those behind a condition that is never true. The dependencies between calls in a closure are not visible at runtime, so each process is shown between the source channel and the `map`.
- **Naming.** The current rule applies: a process is called at one place per workflow, unless it is included under another name. Calling the same process at two places in a closure is a compile error. `cond ? FOO(a) : FOO(b)` can be written as `FOO(cond ? a : b)`.

Agents already call processes on demand during a run ([Agent primitive](20260801-agent-primitive.md)), using the same `TaskRunner` method. The two callers could share more code later.

### Running closures concurrently

A `map` closure that calls processes must run for many items at once, and results are emitted in completion order, as with a direct process call. Closures without process calls keep the current behavior, including order.

A waiting closure must not hold a dataflow thread, or a thread that runs tasks, because the tasks it waits for need those threads to make progress. Closures run on their own thread pool. Tasks never wait for a closure, so the size of the pool cannot cause a deadlock.

- With virtual threads (`NXF_ENABLE_VIRTUAL_THREADS`, Java 21 or later), there is no limit on the number of closures in progress.
- With platform threads, up to 1,000 closures can be in progress across the run, and the rest are queued.

The alternative is for the compiler to split the closure at each wait. This needs no extra threads, but is much harder to implement and debug, particularly with conditionals and `try`/`catch`. It is not proposed.

The backpressure added by the [new dataflow core](https://github.com/nextflow-io/nextflow/pull/7982) does not count closures in progress, so a source channel that only feeds such a closure is not slowed down.

### Job arrays

Tasks submitted from a closure are not collected into job arrays, and the `array` directive is ignored with a warning.

A process with `array 100` holds its tasks until it has 100 or its input is complete. Here, the input is complete only when every closure has finished, but the closures may be waiting for the tasks in the partial array. Supporting arrays requires submitting a partial array when every running closure is waiting.

### Failed tasks

- **`retry`**: the closure keeps waiting, and receives the result of the successful attempt.
- **`terminate` and `finish`**: the run stops as it does today, and waiting closures are stopped.
- **`ignore`**: the call has no value, so the closure stops and the item is dropped. This matches what happens today when an ignored failure leaves a sample out of an inner join.

The last case means that an ignored failure in an optional QC step drops the whole sample if the step is in the same closure as the alignment. A closure cannot recover from a failed task: the item is dropped even if the closure catches the error.

### Previous decision

[Typed workflows](20260310-typed-workflows.md) considered this syntax and rejected it, for three reasons that this proposal needs to answer:

- **"Mostly a cosmetic syntax improvement."** The decision expected records to remove much of the adapter logic. In methylseq, 68 joins remain after the migration. Conditional steps and optional results are also structural problems rather than syntax.
- **Complexity.** The cost is real, but the scope is narrower than an arbitrary closure: typed processes only, in a closure passed directly to `map`, with the processes known at compile time.
- **It would make workflows less like "processes connected by channels".** Direct calls remain the default. The proposal applies where a workflow is currently dominated by operators, and it leaves fewer of them.

### Limitations

- **Subworkflows.** A closure cannot call `BAM_STATS_SAMTOOLS`, which three methylseq subworkflows share. Such code stays on channels, or calls the processes directly. This also means that most of the 11 joins that build the final results in the main workflow remain.
- **Output timing.** A closure emits once, at the end. A downstream step that needs only the BAM file also waits for the statistics. Large closures trade parallelism between steps for simplicity.
- **Parallel steps within a sample.** Calls in the same closure run in sequence.
- **Job arrays.** The `array` directive is ignored.
- **Fan-out within a sample.** Calls in a nested closure, such as `r.files.collect { f -> FILTER(f) }`, are not supported. These cases still need `flatMap` and `groupBy`. The exception is the [`iterate`](20261228-iterate-function.md) function, which calls its closures in sequence.

## Next steps

1. Run the rewritten `FASTQ_ALIGN_DEDUP_BWAMETH` on real data and compare the run time with the current version.
2. Rewrite `FASTQ_ALIGN_DEDUP_BISMARK`, which has 9 process calls and 12 joins, to see whether the approach holds up on a larger workflow.
3. Decide whether job arrays are needed before this is released.

## Links

- Revisits an alternative rejected in [Typed workflows](20260310-typed-workflows.md)
- Related: [Record types](20260306-record-types.md)
- Related: [Agent primitive](20260801-agent-primitive.md)
- [nf-core/methylseq migration](https://github.com/nf-core/methylseq/pull/593)
- [Extract task execution to `TaskRunner`](https://github.com/nextflow-io/nextflow/pull/7685)
- [Replace GPars with a Nextflow-owned dataflow core](https://github.com/nextflow-io/nextflow/pull/7982)
