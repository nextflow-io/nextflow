nextflow.enable.types = true

process P {
    input:
    x: Integer

    when:
    x > 0

    exec:
    println(x)
}
