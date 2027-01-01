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

include { GENOME_INDEX } from './modules/local/genome_index'
include { GTF_TO_BED } from './modules/local/gtf_to_bed'
include { FASTQC } from './modules/local/fastqc'
include { TRIM } from './modules/local/trim'
include { ALIGN } from './modules/local/align'
include { SAMTOOLS_INDEX } from './modules/local/samtools_index'
include { QUANT } from './modules/local/quant'
include { MERGE_COUNTS } from './modules/local/merge_counts'
include { MULTIQC } from './modules/local/multiqc'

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
