nextflow.enable.types = true

workflow {
    main:
    ch = channel.of(1)

    publsh:
    x = ch
}
