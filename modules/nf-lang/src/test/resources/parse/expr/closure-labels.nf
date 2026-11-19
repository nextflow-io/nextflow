nextflow.enable.types = true

workflow {
    channel.of(1, 20).branch { v ->
        small: v < 10
        large: true
    }
    channel.of(1).multiMap { v ->
        a: b: v
        c:
        v + 1
    }
    channel.of(1).branch {
        small: it < 10
    }
}
