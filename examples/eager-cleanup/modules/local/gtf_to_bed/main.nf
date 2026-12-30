nextflow.enable.types = true

// A reference file that every QUANT task consumes. It is published, so it
// is copied back from the published copy when QUANT has to run again.
process GTF_TO_BED {
    input:
    gtf: Path

    output:
    file('genes.bed')

    script:
    """
    awk -v OFS='\\t' '{ print \$1, \$4 - 1, \$5 }' ${gtf} > genes.bed
    """
}
