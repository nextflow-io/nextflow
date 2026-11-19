nextflow.enable.types = true

workflow HELLO {
    take:
    name: String

    emit:
    greeting = "hello ${name}"
}

workflow ONE {
    emit:
    1
}
