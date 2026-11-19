nextflow.enable.types = true

workflow {
    main:
    samples = channel.of(1, 2)
    report = samples.collect()

    publish:
    samples: Channel<Integer> = samples
    report = report
}

output {
    samples {
        path '.'
    }
    report {
        path '.'
    }
}
