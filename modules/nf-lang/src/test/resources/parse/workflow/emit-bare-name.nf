nextflow.enable.types = true

workflow W {
    main:
    ch = f()

    emit:
    ch
}
