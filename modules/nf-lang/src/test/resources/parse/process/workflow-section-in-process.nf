nextflow.enable.types = true

process P {
    take:
    x: Path

    script:
    'true'
}
