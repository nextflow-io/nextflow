nextflow.enable.types = true

process P {
    input:
    reads: List<Path>
    index: Path

    stage:
    stageAs reads, 'reads/?/*'
    stageAs(index, 'genome.idx')
    stageAs file("${moduleDir}/bin/helper.sh"), 'helper.sh'

    script:
    'true'
}
