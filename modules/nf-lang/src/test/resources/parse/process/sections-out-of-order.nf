nextflow.enable.types = true

process P {
    output:
    file('x')

    input:
    x: Path

    script:
    'true'
}
