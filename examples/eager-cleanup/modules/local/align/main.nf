nextflow.enable.types = true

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
