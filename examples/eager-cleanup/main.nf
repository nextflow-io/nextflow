#!/usr/bin/env nextflow

// A small RNA-seq-shaped pipeline for exercising eager cleanup
// (`cleanup = 'eager'`). The tools are fake: every process writes a small
// text file derived from its inputs, so the results are deterministic and
// the pipeline runs anywhere in a few seconds.
//
// It mirrors the shapes that matter for eager cleanup in nf-core pipelines:
//
//   - reference files that every sample consumes, published and unpublished
//   - a directory output
//   - files published as copies and as symlinks
//   - intermediate files that are never published
//   - a process that forwards one of its inputs (SAMTOOLS_INDEX)
//   - `collect` steps that fan in every sample (MERGE_COUNTS, MULTIQC)
//
// See README.md for the scenarios and validate.sh for the checks.

nextflow.enable.types = true

include { SAMTOOLS_INDEX } from './modules/samtools_index'

params {
    // input FASTQ files, one per sample
    reads: String = "${projectDir}/data/*.fastq"
    fasta: Path = "${projectDir}/data/genome.fa"
    gtf: Path = "${projectDir}/data/genes.gtf"

    // changing one of these re-runs the matching step and everything downstream
    trim_quality: Integer = 20
    align_args: String = ''
    quant_args: String = ''
    multiqc_title: String = 'Eager cleanup example'
}

workflow {
    main:
    samples = channel.fromPath(params.reads).map { fastq -> record(id: fastq.baseName, fastq: fastq) }

    // reference files: single values consumed by every sample
    index = GENOME_INDEX(params.fasta)
    bed = GTF_TO_BED(params.gtf)

    fastqc = FASTQC(samples)
    trimmed = TRIM(samples, params.trim_quality)
    aligned = ALIGN(trimmed, index, params.align_args)
    indexed = SAMTOOLS_INDEX(aligned)
    counts = QUANT(indexed, bed, params.quant_args)

    merged_counts = MERGE_COUNTS(
        counts.map { r -> r.counts }.collect().map { files -> files.toSorted { f -> f.name } }
    )

    multiqc_files = fastqc.map { r -> r.zip }
        .mix(trimmed.map { r -> r.log })
        .mix(aligned.map { r -> r.log })
        .collect()
        .map { files -> files.toSorted { f -> f.name } }
    multiqc = MULTIQC(multiqc_files, params.multiqc_title)

    publish:
    reference = bed
    fastqc = fastqc
    trim_logs = trimmed.map { r -> r.log }
    align_logs = aligned.map { r -> r.log }
    bam = indexed
    counts = counts
    merged_counts = merged_counts
    multiqc = multiqc
}

output {
    reference: Path {
        path 'reference'
    }
    fastqc: Channel<FastqcResult> {
        // symlinks point into the work directory, so these files are not deleted
        path 'fastqc'
        mode 'symlink'
    }
    trim_logs: Channel<Path> {
        path 'trim'
    }
    align_logs: Channel<Path> {
        path 'align'
    }
    bam: Channel<IndexedBam> {
        path { r -> "align/${r.id}/" }
    }
    counts: Channel<Counts> {
        path 'quant'
    }
    merged_counts: Path {
        path '.'
    }
    multiqc: Path {
        path 'multiqc'
    }
}

record FastqcResult {
    id: String
    html: Path
    zip: Path
}

record IndexedBam {
    id: String
    bam: Path
    bai: Path
}

record Counts {
    id: String
    counts: Path
}

// Builds a directory output that every ALIGN task consumes. It is not
// published, so it is deleted once every ALIGN task is done, and it is
// restored by re-running this task when an ALIGN task has to run again.
process GENOME_INDEX {
    input:
    fasta: Path

    output:
    file('index')

    script:
    """
    mkdir index
    grep -v '>' ${fasta} | sort > index/genome.idx
    """
}

// A reference file that every QUANT task consumes. It is published, so it
// is copied back from the published copy when QUANT has to run again.
process GTF_TO_BED {
    input:
    gtf: Path

    output:
    file('genes.bed')

    script:
    """
    awk -v OFS='\\t' '{ print \$1, \$4 - 1, \$5 }' ${gtf} > genes.bed
    """
}

// Published as symlinks (see the output block), so its outputs stay in the
// work directory.
process FASTQC {
    tag id

    input:
    record(id: String, fastq: Path)

    output:
    record(id: id, html: file("${id}_fastqc.html"), zip: file("${id}_fastqc.zip"))

    script:
    """
    echo "<p>${id}: \$(wc -l < ${fastq}) lines</p>" > ${id}_fastqc.html
    echo "fastqc ${id} \$(grep -c '^@' ${fastq}) reads" > ${id}_fastqc.zip
    """
}

// The trimmed reads are never published, so they are restored by re-running
// this task when ALIGN has to run again. The log is published, so MULTIQC
// can restore it from the published copy.
process TRIM {
    tag id

    input:
    record(id: String, fastq: Path)
    quality: Integer

    output:
    record(id: id, fastq: file("${id}.trimmed.fastq"), log: file("${id}.trim.log"))

    script:
    """
    sed 's/N/A/g' ${fastq} > ${id}.trimmed.fastq
    echo "# trimmed at Q${quality}" >> ${id}.trimmed.fastq
    echo "trim ${id} Q${quality} \$(grep -c '^@' ${fastq}) reads" > ${id}.trim.log
    """
}

process ALIGN {
    tag id

    input:
    record(id: String, fastq: Path)
    index: Path
    args: String

    output:
    record(id: id, bam: file("${id}.bam"), log: file("${id}.align.log"))

    script:
    """
    cat ${index}/genome.idx ${fastq} > ${id}.bam
    echo "# args: ${args}" >> ${id}.bam
    echo "align ${id} \$(wc -l < ${id}.bam) lines args='${args}'" > ${id}.align.log
    """
}

// Creating the file `FAIL_<sample>` in the launch directory makes the task
// for that sample fail, which simulates a crash in the middle of a run.
process QUANT {
    tag id

    input:
    record(id: String, bam: Path, bai: Path)
    bed: Path
    args: String

    output:
    record(id: id, counts: file("${id}.counts.tsv"))

    script:
    """
    if [ -f "${workflow.launchDir}/FAIL_${id}" ]; then
        echo "simulated failure for ${id}" >&2
        exit 1
    fi
    printf '%s\\t%s\\t%s\\t%s\\n' ${id} \$(wc -l < ${bam}) \$(cat ${bai}) \$(wc -l < ${bed}) > ${id}.counts.tsv
    echo "# args: ${args}" >> ${id}.counts.tsv
    """
}

process MERGE_COUNTS {
    input:
    counts: List<Path>

    output:
    file('merged_counts.tsv')

    script:
    """
    cat ${counts.join(' ')} > merged_counts.tsv
    """
}

process MULTIQC {
    input:
    inputs: List<Path>
    title: String

    output:
    file('multiqc_report.html')

    script:
    """
    { echo "<h1>${title}</h1>"; cat ${inputs.join(' ')}; } > multiqc_report.html
    """
}
