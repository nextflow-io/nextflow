nextflow.enable.types = true

workflow W {
    take:
    main: Path
    emit: String

    main:
    f(main, emit)
}
