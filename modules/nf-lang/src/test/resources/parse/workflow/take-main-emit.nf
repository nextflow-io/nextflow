nextflow.enable.types = true

workflow RNASEQ {
    take:
    reads: Channel<Sample>
    transcriptome: Path

    main:
    index = INDEX(transcriptome)
    samples = QUANT(reads, index)

    emit:
    samples
}
