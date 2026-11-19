nextflow.enable.types = true

include { A } from './a'

def f() {
}

process P {
    script:
    'true'
}

workflow W {
    main:
    P()
}

record R {
    x: Integer
}

enum E { A }
