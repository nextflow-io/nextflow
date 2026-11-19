nextflow.enable.types = true

process P {
    script:
    """
    echo $1 $(pwd) ${x}
    echo cost: $
    """
}
