nextflow.enable.types = true

process P {
    cpus (2) * task.attempt
    tag (id) + '_x', 'y'
    container (cond
        ? 'a'
        : 'b')
    publishDir(path, mode: 'copy') { p -> p }

    script:
    'true'
}
