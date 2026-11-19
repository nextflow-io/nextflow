nextflow.enable.types = true

workflow W {
    main:
    x = 1

    publish:
    x = x
}
