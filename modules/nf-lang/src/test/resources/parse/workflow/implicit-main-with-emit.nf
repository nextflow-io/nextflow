nextflow.enable.types = true

workflow W {
    x = f()

    emit:
    x
}
