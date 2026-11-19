nextflow.enable.types = true

process P {
    input:
    x: String

    script:
    "echo ${x} > out.txt"

    stub:
    'touch out.txt'

    output:
    file('out.txt')

    topic:
    stdout() >> 'logs'
}
