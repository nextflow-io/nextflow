nextflow.enable.types = true

process P {
    input:
    id: String

    script:
    """
    run.sh ${id} > out.txt
    """

    stub:
    """
    touch out.txt
    """
}
