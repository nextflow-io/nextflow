nextflow.enable.types = true

workflow W {
    take:
    input: Path
    min_reads: Integer = 1000

    main:
    f(input, min_reads)
}
