nextflow.enable.types = true

workflow W {
    main:
    a = f()

    emit:
    a.map { v -> v.id }
}
