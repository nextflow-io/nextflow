nextflow.enable.types = true

process P {
    cpus 1

    input:
    x: Path
}
