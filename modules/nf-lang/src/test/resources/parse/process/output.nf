nextflow.enable.types = true

process P {
    input:
    id: String

    output:
    record(
        id: id,
        html: files('*.html'),
    )

    script:
    "touch ${id}.html"
}
