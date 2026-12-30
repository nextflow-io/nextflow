nextflow.enable.types = true

process MERGE_COUNTS {
    input:
    counts: List<Path>

    output:
    file('merged_counts.tsv')

    script:
    """
    cat ${counts.join(' ')} > merged_counts.tsv
    """
}
