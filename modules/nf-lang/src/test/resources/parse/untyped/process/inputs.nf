process FOO {
    input:
    val id
    path reads
    tuple val(meta), path(fasta), file(x)
    each mode
    each path(y)
    env FOO
    env 'BAR'
    stdin
    path 'fixed.txt'
    val(z)

    script:
    """
    echo $id $reads
    """
}
