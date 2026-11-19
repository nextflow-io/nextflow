nextflow.enable.types = true

agent qa {
    input:
    question: String

    output:
    stdout()
}
