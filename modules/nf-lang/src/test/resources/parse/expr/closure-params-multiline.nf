nextflow.enable.types = true

workflow {
    channel.of(tuple(1, 'a')).map {
        n, s ->
        n
    }
    channel.of(tuple(1, 'a')).map { n,
        s -> s }
    channel.of(1).map {
        n
        -> n
    }
}
