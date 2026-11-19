nextflow.enable.types = true

workflow {
    main:
    samples = channel.of(record(id: 'a', reads: file('a.fq')))

    publish:
    samples = samples
}

output {
    samples {
        path { sample -> [(sample.reads): "reads/${sample.id}/"] }
    }
}
