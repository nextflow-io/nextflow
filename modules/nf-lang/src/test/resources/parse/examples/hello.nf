/*
 * Count the reads in each sample and summarize the samples that pass.
 *
 * The pipeline entry point is the only workflow defined in this file,
 * COUNT_READS. Its `take:` inputs are the pipeline params, and its
 * `emit:` outputs are the pipeline outputs:
 *
 *   nf run hello.nf -- --samples samples.csv --min_reads 5000
 */

nextflow.enable.types = true

enum Strandedness {
    FORWARD,
    REVERSE,
    UNSTRANDED,
}

record Sample {
    id: String
    fastq_1: Path
    fastq_2: Path?
    strandedness: Strandedness
}

record ReadCount {
    id: String
    reads: Integer
    counts: Path
}

workflow COUNT_READS {
    take:
    // Samplesheet (CSV, JSON or YAML) with one row per sample
    samples: Channel<Sample>

    // Extra arguments for the summary tool
    summary_args: String?

    // Minimum number of reads for a sample to pass (default: 1000)
    min_reads: Integer?

    // Title of the summary report (default: 'Read counts')
    title: String?

    main:
    min_reads = min_reads ?: 1000
    title = title ?: 'Read counts'

    counts = COUNT(samples)
    passed = counts
        .filter { c -> c.reads >= min_reads }
        .view { c -> "${c.id}: ${humanCount(c.reads)} reads" }

    summary = SUMMARIZE(
        passed.map { c -> c.counts }.collect(),
        title,
        summary_args ?: '',
    )

    emit:
    counts: Channel<ReadCount> = passed
    summary: Value<Path> = summary
}

process COUNT {
    tag id
    label 'process_low'
    cpus 2
    memory { 2.GB * task.attempt }
    errorStrategy { task.exitStatus in [137, 140] ? 'retry' : 'terminate' }

    input:
    record(
        id: String,
        fastq_1: Path,
        fastq_2: Path?,
    )

    output:
    record(
        id: id,
        reads: file('count.txt').text.toInteger(),
        counts: file("${id}.count.txt"),
    )

    script:
    def reads = fastq_2 != null ? "${fastq_1} ${fastq_2}" : "${fastq_1}"
    // Only `${...}` interpolates. Any other `$` is written `\$`, as in
    // shell variables (`\$NAME`), `\$1`, and `\$(...)`.
    """
    zcat ${reads} | awk 'END { print NR / 4 }' > count.txt
    SAMPLE_ID=${id}
    echo "\$SAMPLE_ID \$(awk '{ print \$1 }' count.txt)" > ${id}.count.txt
    """
}

process SUMMARIZE {
    input:
    counts: Bag<Path>
    title: String
    args: String

    output:
    file('summary.tsv')

    script:
    def sorted = counts.toSorted { f -> f.name }
    """
    echo "# ${title}" > summary.tsv
    cat ${sorted.join(' ')} | sort -k2,2nr ${args} >> summary.tsv
    """
}

def humanCount(n: Integer) -> String {
    if (n >= 1000000) {
        return "${n / 1000000}M"
    }
    else if (n >= 1000) {
        return "${n / 1000}k"
    }
    "${n}"
}
