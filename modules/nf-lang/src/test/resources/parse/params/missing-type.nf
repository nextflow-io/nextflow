nextflow.enable.types = true

params {
    count = 3
}

workflow {
    println(params.count)
}
