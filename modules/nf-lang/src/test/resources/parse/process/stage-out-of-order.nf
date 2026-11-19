nextflow.enable.types = true

process P {
    input:
    x: Path

    output:
    file('y')

    stage:
    stageAs x, 'y'

    script:
    'true'
}
