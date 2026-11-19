nextflow.enable.types = true

process FOO {
    input:
    tuple val(meta), path(reads)
    val x
    path(y)
    id: String

    output:
    path '*.txt', emit: txt
    stdout emit: out

    script:
    """
    echo ${id}
    """
}
