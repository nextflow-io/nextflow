nextflow.enable.types = true

workflow W {
    main:
    f()

    onComplete:
    log.info('done')
}
