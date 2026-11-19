process FOO {
    input:
    path reads

    stage:
    stageAs reads, 'x.fq'

    output:
    path 'out.txt'

    topic:
    'x' >> 'versions'

    script:
    """
    cat x.fq > out.txt
    """
}
