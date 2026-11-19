agent summarizer {
    input:
    text: String

    output:
    stdout()

    prompt:
    "Summarize: ${text}"
}

workflow {
    summarizer('Nextflow is a workflow system.').view()
}
