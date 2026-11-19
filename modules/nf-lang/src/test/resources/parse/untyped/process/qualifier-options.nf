process FOO {
    input:
    path reads, stageAs: 'r/*', arity: '1..*'
    tuple val(meta), path(fasta, stageAs: '?.fa', name: 'ref.fa')

    output:
    path '*.txt', emit: txt, optional: true
    tuple val(meta), path('*.bam'), emit: bam, topic: bams
    eval('cmd --version'), emit: version, topic: versions
    path 'out', includeInputs: true, hidden: true, followLinks: true, maxDepth: 1, type: 'dir'
    stdout emit: out

    script:
    """
    echo $reads
    """
}
