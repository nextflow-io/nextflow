nextflow.enable.types = true

process P {
    cpus 2
    """
    echo hello
    """
}
