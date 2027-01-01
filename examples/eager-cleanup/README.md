# Eager cleanup

A small RNA-seq-shaped pipeline that exercises eager cleanup (`cleanup = 'eager'`): each output file in the work directory is deleted as soon as no task needs it anymore, and the pipeline can still be resumed.

The pipeline uses [static typing](../../docs/static-typing.mdx): typed params, typed processes with record inputs and outputs, and typed workflow outputs. The tools are fake. Every process writes a small text file derived from its inputs, so the results are deterministic and each run takes a few seconds.

## Running it

```bash
make compile
./examples/eager-cleanup/validate.sh
```

`validate.sh` runs the scenarios below in order, in one directory, with each run resuming the previous one. After each successful run it checks that:

- the work directory has no output files left, except the ones published as symlinks and the ones written by tasks that failed or were aborted
- the published results are identical to those of a fresh run with the same params and no cleanup
- the expected number of tasks were executed, re-run to restore deleted files, or restored from published copies

Runs use an isolated `NXF_HOME` and cache, so they don't touch your Nextflow cache.

To try it by hand:

```bash
cd $(mktemp -d)
nextflow run /path/to/examples/eager-cleanup/main.nf
nextflow run /path/to/examples/eager-cleanup/main.nf -resume --multiqc_title 'Changed title'
```

## The pipeline

Samples are taken from the FASTQ files in `data/` (`--reads`). Each sample goes through `FASTQC` and `TRIM` → `ALIGN` → `SAMTOOLS_INDEX` → `QUANT`. `ALIGN` uses the genome index from `GENOME_INDEX`, and `QUANT` uses the gene annotation from `GTF_TO_BED`. `MERGE_COUNTS` collects the counts from `QUANT`, and `MULTIQC` collects the FastQC, trim and align logs. Every published file is published by a workflow output.

Each process is in its own module, `modules/local/<name>/main.nf`, and covers a case that matters for eager cleanup in nf-core pipelines:

| Step | Case |
|---|---|
| `GENOME_INDEX` | A directory output that every sample consumes. It isn't published, so it's deleted once every `ALIGN` task is done, and it's restored by re-running the task. |
| `GTF_TO_BED` | A reference file that every sample consumes. It's published, so it's copied back once (not once per sample) when `QUANT` runs again. |
| `FASTQC` | Outputs published as symlinks (`mode 'symlink'`). They're kept, since deleting them would break the links. |
| `TRIM` | The trimmed reads are never published, so they're restored by re-running the task. The log is published, so it can be restored from the published copy. |
| `ALIGN` | Two outputs, the BAM and the log, that are published by different workflow outputs. |
| `SAMTOOLS_INDEX` | A process that forwards its BAM input. The forwarded BAM is still deleted, once `QUANT` is done with it. |
| `QUANT` | Fails for a sample when `FAIL_<sample>` exists in the launch directory, to simulate a crash. |
| `MERGE_COUNTS`, `MULTIQC` | `collect` steps that fan in every sample. Their inputs are published, so changing only these steps doesn't re-run anything upstream. |

## Scenarios

| # | Run | Executed | Re-run to restore | Restored from published copies |
|---|---|---|---|---|
| 1 | Fresh run | 19 | 0 | 0 |
| 2 | Unchanged resume | 0 | 0 | 0 |
| 3 | `--multiqc_title` | 1 (`MULTIQC`) | 0 | 6 (trim and align logs) |
| 4 | `--quant_args` | 4 (`QUANT`, `MERGE_COUNTS`) | 0 | 7 (forwarded BAMs, their indexes, and the BED file) |
| 5 | `--align_args` | 11 (`ALIGN` onwards) | 4 (`GENOME_INDEX`, `TRIM` × 3) | — |
| 6 | `--trim_quality` with `FAIL_S2` | fails | — | — |
| 7 | Same, resumed after removing `FAIL_S2` | the remaining tasks | — | — |
| 8 | Revert every change | the tasks whose published files are out of date, and everything downstream | — | — |
| 9 | Fresh run with lineage disabled | 19, with a warning that tasks can't be resumed | — | — |

Notes:

- **Scenario 5:** `GENOME_INDEX` is re-run once for all three `ALIGN` tasks. The `MULTIQC` inputs may be restored either by the `TRIM` re-runs or from their published copies, depending on timing.
- **Scenario 6:** when `QUANT` fails for `S2`, Nextflow aborts the other tasks that are still running. If an aborted task had already written its outputs, they stay in its work directory: eager cleanup only tracks the outputs of tasks that completed or were cached. The resume runs those tasks again in new work directories. This is a known limitation, and `validate.sh` lists these files instead of failing on them.
- **Scenario 8:** the published files are from the previous params, so the tasks that published them run again to publish the current version, along with everything downstream of them.

## Not covered

- **Operators that read files** (e.g. `splitCsv` or `.text` on a process output): only processes count as consumers, so these files may be deleted before they're read. Do the file I/O in a process instead.
- **Non-deterministic output file names:** a task that has to be re-run to restore a file must produce the same file names, otherwise the run fails with an error.
- **Containers:** with Docker, outputs can be owned by root, in which case they can't be deleted (see `docker.fixOwnership`).
- **Cloud executors and object storage.**
- **Peak disk usage:** the checks only look at the work directory after each run, not at how early files are deleted during the run.
