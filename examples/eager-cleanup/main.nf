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
//   - a typed process that forwards one of its inputs
//   - `collect` steps that fan in every sample (MERGE_COUNTS, MULTIQC)
//
// See README.md for the scenarios and validate.sh for the checks.

include { SAMTOOLS_INDEX } from './modules/samtools_index'

params.input         = "${projectDir}/data/samplesheet.csv"
params.fasta         = "${projectDir}/data/genome.fa"
params.gtf           = "${projectDir}/data/genes.gtf"

// changing one of these re-runs the matching step and everything downstream
params.trim_quality  = 20
params.align_args    = ''
params.quant_args    = ''
params.multiqc_title = 'Eager cleanup example'

workflow {
    main:
    samples = channel.fromPath(params.input)
        .splitCsv(header: true)
        .map { row -> tuple([id: row.sample], file("${projectDir}/data/${row.fastq}", checkIfExists: true)) }

    // reference files: single values consumed by every sample
    index = GENOME_INDEX(file(params.fasta))
    bed = GTF_TO_BED(file(params.gtf))

    FASTQC(samples)
    TRIM(samples, params.trim_quality)
    ALIGN(TRIM.out.reads, index, params.align_args)
    SAMTOOLS_INDEX(ALIGN.out.bam)
    QUANT(SAMTOOLS_INDEX.out, bed, params.quant_args)

    MERGE_COUNTS(
        QUANT.out.counts.map { meta, counts -> counts }.collect(sort: { f -> f.name })
    )

    multiqc_files = FASTQC.out.zip.map { meta, zip -> zip }
        .mix(TRIM.out.log, ALIGN.out.log)
        .collect(sort: { f -> f.name })
    MULTIQC(multiqc_files, params.multiqc_title)

    publish:
    reference = bed
    fastqc = FASTQC.out.html.join(FASTQC.out.zip)
    trim_logs = TRIM.out.log
    align_logs = ALIGN.out.log
    bam = SAMTOOLS_INDEX.out
    counts = QUANT.out.counts
    merged_counts = MERGE_COUNTS.out
    multiqc = MULTIQC.out
}

output {
    reference {
        path 'reference'
    }
    fastqc {
        // symlinks point into the work directory, so these files are not deleted
        path 'fastqc'
        mode 'symlink'
    }
    trim_logs {
        path 'trim'
    }
    align_logs {
        path 'align'
    }
    bam {
        path { meta, bam, bai -> "align/${meta.id}/" }
    }
    counts {
        path { meta, counts -> "quant/" }
    }
    merged_counts {
        path '.'
    }
    multiqc {
        path 'multiqc'
    }
}

// Builds a directory output that every ALIGN task consumes. It is not
// published, so it is deleted once every ALIGN task is done, and it is
// restored by re-running this task when an ALIGN task has to run again.
process GENOME_INDEX {
    input:
    path fasta

    output:
    path 'index'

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
    path gtf

    output:
    path 'genes.bed'

    script:
    """
    awk -v OFS='\\t' '{ print \$1, \$4 - 1, \$5 }' ${gtf} > genes.bed
    """
}

// Published as symlinks (see the output block), so its outputs stay in the
// work directory.
process FASTQC {
    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}_fastqc.html"), emit: html
    tuple val(meta), path("${meta.id}_fastqc.zip"), emit: zip

    script:
    """
    echo "<p>${meta.id}: \$(wc -l < ${reads}) lines</p>" > ${meta.id}_fastqc.html
    echo "fastqc ${meta.id} \$(grep -c '^@' ${reads}) reads" > ${meta.id}_fastqc.zip
    """
}

// The trimmed reads are never published, so they are restored by re-running
// this task when ALIGN has to run again. The log is published, so MULTIQC
// can restore it from the published copy.
process TRIM {
    input:
    tuple val(meta), path(reads)
    val quality

    output:
    tuple val(meta), path("${meta.id}.trimmed.fastq"), emit: reads
    path "${meta.id}.trim.log", emit: log

    script:
    """
    sed 's/N/A/g' ${reads} > ${meta.id}.trimmed.fastq
    echo "# trimmed at Q${quality}" >> ${meta.id}.trimmed.fastq
    echo "trim ${meta.id} Q${quality} \$(grep -c '^@' ${reads}) reads" > ${meta.id}.trim.log
    """
}

process ALIGN {
    input:
    tuple val(meta), path(reads)
    path index
    val args

    output:
    tuple val(meta), path("${meta.id}.bam"), emit: bam
    path "${meta.id}.align.log", emit: log

    script:
    """
    cat ${index}/genome.idx ${reads} > ${meta.id}.bam
    echo "# args: ${args}" >> ${meta.id}.bam
    echo "align ${meta.id} \$(wc -l < ${meta.id}.bam) lines args='${args}'" > ${meta.id}.align.log
    """
}

// Creating the file `FAIL_<sample>` in the launch directory makes the task
// for that sample fail, which simulates a crash in the middle of a run.
process QUANT {
    input:
    tuple val(meta), path(bam), path(bai)
    path bed
    val args

    output:
    tuple val(meta), path("${meta.id}.counts.tsv"), emit: counts

    script:
    """
    if [ -f "${launchDir}/FAIL_${meta.id}" ]; then
        echo "simulated failure for ${meta.id}" >&2
        exit 1
    fi
    printf '%s\\t%s\\t%s\\t%s\\n' ${meta.id} \$(wc -l < ${bam}) \$(cat ${bai}) \$(wc -l < ${bed}) > ${meta.id}.counts.tsv
    echo "# args: ${args}" >> ${meta.id}.counts.tsv
    """
}

process MERGE_COUNTS {
    input:
    path counts

    output:
    path 'merged_counts.tsv'

    script:
    """
    cat ${counts} > merged_counts.tsv
    """
}

process MULTIQC {
    input:
    path inputs
    val title

    output:
    path 'multiqc_report.html'

    script:
    """
    { echo "<h1>${title}</h1>"; cat ${inputs}; } > multiqc_report.html
    """
}
