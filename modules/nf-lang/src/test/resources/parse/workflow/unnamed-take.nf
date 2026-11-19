nextflow.enable.types = true

workflow {
    take:
    x: Integer

    main:
    println(x)
}
