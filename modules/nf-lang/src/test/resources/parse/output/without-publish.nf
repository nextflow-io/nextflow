nextflow.enable.types = true

workflow {
    println('hello')
}

output {
    samples {
        path '.'
    }
}
