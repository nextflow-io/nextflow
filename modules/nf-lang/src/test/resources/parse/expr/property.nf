nextflow.enable.types = true

def f() {
    a.b.c
    a?.b
    a.in
    f(x).y
    (a + b).size
}
