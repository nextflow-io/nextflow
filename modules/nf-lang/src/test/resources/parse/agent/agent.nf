nextflow.enable.types = true

agent reviewer {
    model 'openai/gpt-5-mini'
    instruction 'You are a careful reviewer.'
    tools 'fs:*', 'nf:module_run'

    input:
    record(id: String, reads: Path)

    output:
    record(id: id, summary: stdout())

    prompt:
    def files = reads.name
    """
    Review the reads in ${files} for sample ${id}.
    """
}

workflow {
    main:
    reviewer(record(id: 'a', reads: file('a.fq'))).view()
}
