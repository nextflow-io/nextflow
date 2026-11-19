nextflow.enable.types = true

process P {
    input:
    x: Path

    stage:
    script:
    'true'
}
