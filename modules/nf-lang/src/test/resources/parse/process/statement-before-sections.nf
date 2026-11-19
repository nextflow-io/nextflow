nextflow.enable.types = true

process P {
    cpus 1
    def x = 1

    script:
    'true'
}
