nextflow.enable.types = true

def f(x: Integer) {
    assert x > 0
    assert x : 'x must be set'
    assert x < 10 :
        "x is ${x}"
}
