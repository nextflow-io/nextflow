nextflow.enable.types = true

process P {
    input:
    x: Path

    stage:
    def name = 'x.txt'
    stageAs x, name

    script:
    'true'
}
