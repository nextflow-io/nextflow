nextflow.enable.types = true

process P {
    input:
    message: String

    stage:
    env 'MESSAGE', message
    stdin message

    output:
    record(home: env('HOME'), version: eval('cat --version'), log: stdout())

    script:
    'cat -'
}
