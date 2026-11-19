nextflow.enable.types = true

workflow W {
    main:
    f()

    cleanup:
    log.info('done')
}
