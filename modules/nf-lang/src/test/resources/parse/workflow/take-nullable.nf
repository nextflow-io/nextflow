nextflow.enable.types = true

workflow W {
    take:
    input: Path
    min_reads: Integer?

    main:
    threshold = min_reads ?: 1000
    f(input, threshold)
}
