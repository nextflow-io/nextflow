nextflow.enable.types = true

process P {
    def x = 1
    "echo ${x}"
}
