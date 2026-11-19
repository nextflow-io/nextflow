nextflow.enable.types = true

workflow {
    main:
    samples = channel.of(1)

    publish:
    samples
}

output {
    samples {
    }
}
