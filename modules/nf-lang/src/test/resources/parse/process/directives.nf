nextflow.enable.types = true

process P {
    tag id
    label 'process_low'
    cpus 4
    cpus(4)
    cpus (4)
    memory { 2.GB * task.attempt }
    errorStrategy { task.exitStatus in [137, 140] ? 'retry' : 'terminate' }
    publishDir 'out', mode: 'copy'
    ext args: '--quiet', prefix: id
    maxRetries -1
    clusterOptions(['--x', '--y'])
    containerOptions '--a',
        '--b'

    script:
    'true'
}
