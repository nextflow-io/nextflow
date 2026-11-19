nextflow.enable.types = true

workflow {
    main:
    samples = channel.of(1)

    publish:
    samples = samples
}

output {
    samples: Channel<Integer>
}

workflow W {
    println('still parsed')
}
