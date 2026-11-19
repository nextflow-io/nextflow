nextflow.enable.types = true

process P {
    input:
    x: Integer

    output:
    y: Integer = x + 1

    exec:
    println(x)
}
