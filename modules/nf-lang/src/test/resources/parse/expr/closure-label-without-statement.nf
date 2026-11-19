nextflow.enable.types = true

workflow {
    channel.of(1).branch { v ->
        small:
    }
}
