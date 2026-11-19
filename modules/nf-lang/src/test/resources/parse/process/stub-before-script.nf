nextflow.enable.types = true

process P {
    stub:
    'touch out.txt'

    script:
    'run.sh > out.txt'
}
