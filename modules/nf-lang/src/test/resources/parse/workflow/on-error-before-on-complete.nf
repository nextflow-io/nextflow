nextflow.enable.types = true

workflow {
    main:
    f()

    onError:
    log.error('failed')

    onComplete:
    log.info('done')
}
