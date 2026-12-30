nextflow.enable.types = true

process MULTIQC {
    input:
    inputs: List<Path>
    title: String

    output:
    file('multiqc_report.html')

    script:
    """
    { echo "<h1>${title}</h1>"; cat ${inputs.join(' ')}; } > multiqc_report.html
    """
}
