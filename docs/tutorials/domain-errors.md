(domain-errors-page)=

# Handling domain errors

Not every task failure is a problem with the pipeline or the infrastructure. Some samples simply cannot be processed: a library is too low-complexity to extrapolate, reads come from the wrong species, an input file is malformed. This tutorial shows how to handle these *domain errors* as regular outputs, so that the pipeline keeps running and failed samples can be handled with normal workflow logic.

The examples use {ref}`static typing <migrating-static-types>`, but the same approach works with legacy processes. Each example uses the {ref}`conda <process-conda>` directive to provision its tool, so you can run it with Conda enabled:

```bash
nextflow run main.nf -with-conda
```

## Overview

A task can fail for two different reasons:

- **Execution errors** occur when the infrastructure fails: out of memory, node lost, spot instance reclaimed. These are typically transient and should be handled by the {ref}`errorStrategy <process-error-strategy>` directive, e.g. by retrying the task.

- **Domain errors** occur when the tool runs correctly but fails on the data. These are an expected outcome for some inputs, and retrying the task will not help.

The `ignore` error strategy can keep the pipeline running in the presence of domain errors, but it discards the failed task entirely: there is no output for the failed sample, no error log, and no easy way to report which samples failed or why. Failed tasks are also not recorded in the {ref}`data lineage <data-lineage-page>`, so there is no record of the failed sample in the lineage of the pipeline run.

A better approach is to treat a domain error as a *successful task with a failed result*:

1. In the process script, catch the domain error and exit 0. Re-raise any other error so that it is still handled by the error strategy.
2. In the `output:` section, emit the tool log along with the usual outputs, and use a helper function to set a `failed` flag based on the log.
3. In the workflow, use the `failed` flag to separate successful and failed results.

Since the task exits successfully, it is treated like any other successful task:

- It is cached, so a resumed run will not re-execute samples that are known to fail.

- It is recorded in the {ref}`data lineage <data-lineage-page>`, along with its outputs, including the error log.

## Example: Preseq

[Preseq](https://github.com/smithlabcode/preseq) estimates the complexity of a sequencing library. The `lc_extrap` command fails on samples that do not have enough duplicate reads to extrapolate, or that are already saturated:

```console
$ preseq lc_extrap -bam -output low_complexity.lc_extrap.txt low_complexity.bam
ERROR:	max count before zero is less than min required count (4) duplicates removed
$ echo $?
1
```

Preseq exits with status 1 for *any* error, including a missing or corrupted input file, so the exit code alone cannot distinguish a domain error from an execution error. Instead, the script inspects the error message:

```nextflow
nextflow.enable.types = true

process PRESEQ_LCEXTRAP {
    tag id
    conda 'bioconda::preseq=3.2.0'

    input:
    record(
        id: String,
        single_end: Boolean,
        bam: Path
    )

    output:
    record(
        id: id,
        lc_extrap: file("${id}.lc_extrap.txt"),
        log: file("${id}.log"),
        failed: cannotExtrapolate(file("${id}.log")),
    )

    script:
    def paired_end = single_end ? '' : '-pe'
    """
    preseq lc_extrap -verbose -bam -seed 1 -seg_len 100000000 ${paired_end} \\
        -output ${id}.lc_extrap.txt ${bam} 2> ${id}.log || {
        rc=\$?
        # preseq exits 1 for any error, so check the message
        grep -q -e 'min required count' -e 'Saturation expected' ${id}.log || exit \$rc
        touch ${id}.lc_extrap.txt
    }
    """
}

def cannotExtrapolate(log: Path) -> Boolean {
    def text = log.text
    return text.contains('min required count') || text.contains('Saturation expected')
}
```

There are a few things to note about this process:

- The error output of `preseq` is saved to a log file, which is emitted as an output so that it can be inspected or reported downstream.

- When `preseq` fails, the script checks the log for a known domain error. If the error is not recognized, the script exits with the original exit code, and the task is handled by the error strategy as usual.

- When a domain error occurs, `preseq` does not create an output file. The script creates an empty placeholder so that `lc_extrap` can be declared as a required output. Otherwise, it would have to be declared with `optional: true`, which would make it nullable for *every* sample, even though it is only missing when `failed` is true.

- The `failed` flag is computed by a helper function in the `output:` section. Helper functions can be defined in the same script or {ref}`included <modules-page>` from another module.

The workflow can use the `failed` flag to separate successful and failed samples:

```nextflow
workflow {
    samples = channel.of(
        record(id: 'good', single_end: true, bam: file('good.bam')),
        record(id: 'low_complexity', single_end: false, bam: file('low_complexity.bam')),
        record(id: 'saturated', single_end: true, bam: file('saturated.bam')),
    )

    results = PRESEQ_LCEXTRAP(samples)

    passed = results.filter { r -> !r.failed }
    failed = results.filter { r -> r.failed }

    passed.view { r -> "Preseq passed for ${r.id}: ${r.lc_extrap}" }
    failed.view { r -> "Preseq failed for ${r.id}: ${r.log.readLines().last()}" }
}
```

Running this workflow produces the following output:

```console
Preseq failed for low_complexity: ERROR:	max count before zero is less than min required count (4) duplicates removed
Preseq failed for saturated: ERROR:	Saturation expected at double initial sample size. Unable to extrapolate
Preseq passed for good: /path/to/work/b1/3bd054.../good.lc_extrap.txt
```

All three tasks complete successfully, while an input that is genuinely broken (e.g. a truncated BAM file) still causes the task to fail.

:::{tip}
Because the error output is redirected to a log file, it will not appear in the error report when the task fails with an execution error. You can print the log to standard error before exiting so that it is shown in the error report:

```bash
grep -q ... ${id}.log || { cat ${id}.log >&2; exit \$rc; }
```
:::

## Example: STAR

Some tools do not fail at all on bad data. For example, [STAR](https://github.com/alexdobin/STAR) exits successfully even when almost none of the reads align, such as when a sample is contaminated or comes from the wrong species. In this case, the script requires no error handling, and the domain error is detected entirely from the log:

```nextflow
nextflow.enable.types = true

params {
    min_mapped_reads: Float = 5
}

process STAR_ALIGN {
    tag id
    conda 'bioconda::star=2.7.11b'

    input:
    record(
        id: String,
        reads: Path
    )
    index: Path
    gtf: Path
    min_mapped_reads: Float

    output:
    record(
        id: id,
        bam: file("${id}.Aligned.out.bam"),
        log: file("${id}.Log.final.out"),
        percent_mapped: percentMapped(file("${id}.Log.final.out")),
        failed: percentMapped(file("${id}.Log.final.out")) < min_mapped_reads,
    )

    script:
    """
    STAR --genomeDir ${index} --readFilesIn ${reads} --readFilesCommand zcat \\
        --sjdbGTFfile ${gtf} --runThreadN ${task.cpus} \\
        --outFileNamePrefix ${id}. --outSAMtype BAM Unsorted
    """
}

def percentMapped(log: Path) -> Float {
    def m = log.text =~ /Uniquely mapped reads %\s*\|\s*([\d.]+)%/
    return m.find() ? m.group(1).toFloat() : 0
}
```

The helper function extracts the percentage of uniquely mapped reads from the STAR log, and the `failed` flag compares it against a minimum threshold. The threshold is provided as a process input, so that it can be controlled by the pipeline (e.g. with a pipeline parameter).

The workflow separates the results in the same way as before:

```nextflow
workflow {
    samples = channel.of(
        record(id: 'yeast', reads: file('yeast.fastq.gz')),
        record(id: 'sarscov2', reads: file('sarscov2.fastq.gz')),
    )

    results = STAR_ALIGN(samples, file('star'), file('genes.gtf'), params.min_mapped_reads)

    passed = results.filter { r -> !r.failed }
    failed = results.filter { r -> r.failed }

    passed.view { r -> "${r.id}: ${r.percent_mapped}% uniquely mapped" }
    failed.view { r -> "${r.id}: only ${r.percent_mapped}% uniquely mapped (< ${params.min_mapped_reads}%), skipping" }
}
```

Aligning a yeast sample and a SARS-CoV-2 sample against the yeast genome produces the following output:

```console
sarscov2: only 0.0% uniquely mapped (< 5.0%), skipping
yeast: 91.22% uniquely mapped
```

:::{note}
The [nf-core/rnaseq](https://github.com/nf-core/rnaseq) pipeline uses this technique to filter out samples with a low mapping rate (`--min_mapped_reads`) or too few reads after trimming (`--min_trimmed_reads`).
:::

## Example: FASTA validation

Some tools use specific exit codes to report domain errors. For example, [py_fasta_validator](https://github.com/linsalrob/py_fasta_validator) uses a distinct exit code and message for each kind of invalid FASTA file:

| Exit code | Message |
|---|---|
| 1 | `<file> does not start with a >` |
| 2 | `<file> has multiple sequences with the same identifier` |
| 4 | `<file> has non-sequence characters in it` |

In this case, the script can check the exit code directly:

```nextflow
nextflow.enable.types = true

process FASTAVALIDATOR {
    tag id
    conda 'bioconda::py_fasta_validator=0.6'

    input:
    record(
        id: String,
        fasta: Path
    )

    output:
    record(
        id: id,
        fasta: fasta,
        log: file("${id}.log"),
        valid: !isInvalidFasta(file("${id}.log")),
    )

    script:
    """
    py_fasta_validator -f ${fasta} 2> ${id}.log || {
        rc=\$?
        # 1, 2, 4 = invalid FASTA; an unreadable file also exits 1, but without a message
        [[ \$rc =~ ^(1|2|4)\$ ]] && grep -q -e 'does not start with a >' -e 'same identifier' -e 'non-sequence characters' ${id}.log || exit \$rc
    }
    """
}

def isInvalidFasta(log: Path) -> Boolean {
    def errors = [
        'does not start with a >',
        'same identifier',
        'non-sequence characters',
    ]
    def text = log.text
    return errors.any { e -> text.contains(e) }
}
```

Even with dedicated exit codes, it is worth checking the log: `py_fasta_validator` also exits with status 1 when the input file cannot be read, but without printing a message. The script and helper function check for the specific error messages rather than any output in the log, since the tool may also print unrelated warnings (e.g. Python deprecation warnings).

Validating a directory of FASTA files produces the following output:

```console
Valid FASTA valid: /path/to/data/valid.fasta
Invalid FASTA bad_chars: bad_chars.fasta has non-sequence characters in it
Invalid FASTA no_header: no_header.fasta does not start with a >
Invalid FASTA duplicate_ids: duplicate_ids.fasta has multiple sequences with the same identifier
```

## Best practices

When handling domain errors in this way, keep the following guidelines in mind:

- **Be specific.** Only catch the errors that you know are caused by the data, and re-raise everything else with the original exit code. Catching every error would hide execution errors and prevent the error strategy from retrying them. Preserving the original exit code also allows the error strategy to inspect it (e.g. retry on exit code 137).

- **Avoid optional outputs.** When a tool does not produce an output on failure, create an empty placeholder in the script rather than declaring the output as optional. This way, downstream code can rely on the `failed` flag instead of checking every output for `null`.

- **Keep the log.** Emitting the log as an output makes it easy to report why a sample failed, for example by publishing the failed samples as a separate {ref}`workflow output <workflow-output-def>`.

- **Watch out for silent failures.** A domain error check can also match execution errors that look the same in the log. For example, if STAR cannot decompress the input reads, it still exits successfully and reports 0% mapped reads. Consider checking for these cases explicitly, such as failing the task when there are no input reads.
