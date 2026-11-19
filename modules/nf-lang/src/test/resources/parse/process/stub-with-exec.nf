nextflow.enable.types = true

process P {
    exec:
    println('running')

    stub:
    'true'
}
