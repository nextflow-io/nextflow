nextflow.enable.types = true

process P {
    shell ['/bin/bash', '-eu']
    secret ['TOKEN']

    script:
    "true"
}
