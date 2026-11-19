nextflow.enable.types = true

process P {
    topic:
    eval('cat --version')
    'cat' >> 'versions'

    script:
    'true'
}
