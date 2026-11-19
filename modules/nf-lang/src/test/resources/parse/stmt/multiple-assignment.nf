nextflow.enable.types = true

workflow {
    (a, b) = tuple(1, 'x')
    (
        c,
        d
    ) = tuple(a, b)
}
