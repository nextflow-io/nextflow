nextflow.enable.types = true

params {
    // the input samplesheet
    input: Path
    count: Integer = 3
    outdir: String? = null
}

workflow {
    println(params.count)
}
