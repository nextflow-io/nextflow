nextflow.enable.types = true

workflow {
    main:
    x = f()

    onComplete:
    log.info("done: ${x}")

    onError:
    log.error('failed')
}
