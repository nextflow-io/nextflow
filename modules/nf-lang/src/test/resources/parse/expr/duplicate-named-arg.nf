nextflow.enable.types = true

def f() {
    g(a: 1, b: 2, a: 3)
    g 'x', b: 1, b: 2
}
