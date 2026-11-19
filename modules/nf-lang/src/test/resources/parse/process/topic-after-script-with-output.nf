nextflow.enable.types = true

process P {
    output:
    file('out.txt')

    script:
    'touch out.txt'

    topic:
    stdout() >> 'logs'
}
