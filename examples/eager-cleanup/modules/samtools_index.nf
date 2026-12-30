nextflow.enable.types = true

// A typed process that forwards its BAM input alongside the new index, like
// the nf-core samtools/index module. Eager cleanup treats the forwarded BAM
// as an output of ALIGN, so it is deleted only after QUANT is done with it.
process SAMTOOLS_INDEX {
    input:
    tuple(meta: Map, bam: Path)

    output:
    tuple(meta, bam, file("${bam.name}.bai"))

    script:
    """
    wc -c < ${bam} > ${bam.name}.bai
    """
}
