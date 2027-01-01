nextflow.enable.types = true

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
