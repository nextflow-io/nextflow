nextflow.enable.types = true

proces FOO {
    script:
    'true'
}

workflw {
    FOO()
}
