nextflow.enable.types = true

workflow W {
    main:
    f()

    take:
    x: Integer
}
