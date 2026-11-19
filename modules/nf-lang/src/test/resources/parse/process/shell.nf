nextflow.enable.types = true

process P {
    input:
    x: Integer

    shell:
    '''
    echo !{x}
    '''
}
