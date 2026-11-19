nextflow.enable.types = true

process P {
    input:
    x: Integer

    output:
    a = x
    x + 1

    exec:
    println(x)
}
