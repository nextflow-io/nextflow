nextflow.enable.types = true

process P {
    input:
    x: Integer

    output:
    y

    exec:
    y = x * 2
}
