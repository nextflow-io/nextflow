nextflow.enable.types = true

process P {
    input:
    x: Integer

    output:
    a: Integer = x
    b = file('b.txt')
    c: String
    d

    script:
    c = 'c'
    d = 'd'
    """
    echo ${x} > b.txt
    """
}
