nextflow.enable.types = true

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
