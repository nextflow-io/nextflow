nextflow.enable.types = true

process P {
    input:
    x: Path

    script:
    def args = task.ext.args ?: ''
    // the last statement is the script
    """
    cat ${x} ${args} \
        > out.txt
    echo \$HOME
    """
}
