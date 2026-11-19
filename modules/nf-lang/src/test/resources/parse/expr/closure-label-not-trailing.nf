nextflow.enable.types = true

workflow {
    channel.of(1).map({ v -> a: v })
    channel.of(1).map { v ->
        if (true) {
            b: v
        }
    }
}
