nextflow.enable.types = true

workflow W {
    f()

    take:
    x: Integer

    main:
    g(x)
}
