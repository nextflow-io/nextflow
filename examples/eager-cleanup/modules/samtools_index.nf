nextflow.enable.types = true

// Forwards its BAM input alongside the new index, like the nf-core
// samtools/index module. Eager cleanup treats the forwarded BAM as an output
// of ALIGN, so it is deleted only after QUANT is done with it.
process SAMTOOLS_INDEX {
    tag id

    input:
    record(id: String, bam: Path)

    output:
    record(id: id, bam: bam, bai: file("${bam.name}.bai"))

    script:
    """
    wc -c < ${bam} > ${bam.name}.bai
    """
}
