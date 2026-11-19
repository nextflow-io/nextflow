nextflow.enable.types = true

workflow W {
    main:
    a = f()

    emit:
    samples: Channel<Sample> = a
    report: Value<Path> = g(a)
}
