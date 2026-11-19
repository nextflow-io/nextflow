nextflow.enable.types = true

process P {
    input:
    id: String

    output:
    file('out.txt')

    topic:
    tuple('cat', eval('cat --version')) >> 'versions'
    stdout() >> "logs_${id}"

    script:
    "cat ${id} > out.txt"
}
