nextflow.enable.types = true

process P {
    input:
    record(id: String, fastq_1: Path, fastq_2: Path?)
    tuple(
        name: String,
        files: List<Path>,
    )
    index: Path
    output: Path
    record: Record

    script:
    'true'
}
