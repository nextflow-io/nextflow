process P {
    publishDir 'results'
        , mode: 'copy'

    output:
    tuple val(meta), path('*.json')
        , emit: json

    script:
    'echo'
}
