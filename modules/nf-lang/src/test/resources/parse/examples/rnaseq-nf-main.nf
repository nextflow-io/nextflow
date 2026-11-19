#!/usr/bin/env nf

/*
 * Proof of concept of a RNAseq pipeline implemented with Nextflow.
 *
 * Adapted from nextflow-io/rnaseq-nf (branch static-typing, ce09c72).
 * The params block, entry workflow and output block are replaced by the
 * named workflow RNASEQ_NF, the only workflow defined in this file.
 *
 *   nf run main.nf -- --reads data/gut.csv --transcriptome ggal.fa
 */

nextflow.enable.types = true

include { RNASEQ ; Sample ; AlignedSample } from './modules/rnaseq'
include { MULTIQC } from './modules/multiqc'

workflow RNASEQ_NF {
    take:
    // The input samplesheet of paired-end reads. Nextflow loads the
    // samplesheet into a channel of records, one record per row.
    reads: Channel<Sample>

    // The input transcriptome file
    transcriptome: Path

    // Directory containing multiqc configuration (default: 'multiqc' in
    // the project directory)
    multiqc: Path?

    main:
    multiqc = multiqc ?: workflow.projectDir / 'multiqc'

    log.info("""\
      R N A S E Q - N F   P I P E L I N E
      ===================================
      transcriptome: ${transcriptome}
      outdir       : ${workflow.outputDir}
    """.stripIndent())

    // Run the RNASEQ sub-workflow over each read pair against the
    // transcriptome. It emits a channel of records with the fields
    // id, fastqc and quant.
    samples_ch = RNASEQ(reads, transcriptome)

    // Collect the FastQC and Salmon outputs so that MultiQC sees all
    // results at once.
    multiqc_files_ch = samples_ch
        .flatMap { r -> [r.fastqc, r.quant] }
        .collect()

    multiqc_report = MULTIQC(multiqc_files_ch, multiqc)

    // The pipeline outputs. The entry workflow must name its outputs, and
    // each one is written to the output index with its files. The per-file
    // layout of the old output block (fastqc/<id>, quant/<id>, samples.csv)
    // is deferred to a separate question (research 0005, "Review").
    emit:
    samples: Channel<AlignedSample> = samples_ch
    multiqc_report: Value<Path> = multiqc_report
}
