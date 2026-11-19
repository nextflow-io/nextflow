nextflow.enable.types = true

workflow W {
    main:
    x = f()

    emit:
    x
    x.view()
}
