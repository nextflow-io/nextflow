nextflow.enable.types = true

agent qa {
    input:
    question: String

    output:
    answer: String
    confidence: Float

    prompt:
    "Answer: ${question}"
}
