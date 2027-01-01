nextflow.enable.types = true

// Builds a directory output that every ALIGN task consumes. It is not
// published, so it is deleted once every ALIGN task is done, and it is
// restored by re-running this task when an ALIGN task has to run again.
process GENOME_INDEX {
    input:
    fasta: Path

    output:
    file('index')

    script:
    """
    mkdir index
    grep -v '>' ${fasta} | sort > index/genome.idx
    """
}
