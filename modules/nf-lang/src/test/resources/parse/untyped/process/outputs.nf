process FOO {
    output:
    val id
    path '*.txt'
    path("${id}.log")
    tuple val(meta), path("${id}.bam")
    env 'BAR'
    eval('cmd --version')
    stdout
    file 'x.log'

    script:
    """
    echo hello
    """
}
