nextflow.enable.types = true

params.input = 'samples.csv'

workflow {
    println(params.input)
}
