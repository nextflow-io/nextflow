process FOO {
    input:
    id: String
    record(meta: Map, reads: Path)
    val x

    output:
    out: Path = file('out.txt')
    path 'log.txt'

    script:
    """
    echo $x
    """
}
