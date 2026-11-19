nextflow.enable.types = true

def f() {
    g()
    g(1, 2)
    g(a: 1, 'b-c': 2, process: 3, x)
    a.b(x)
    a?.b(x)
    (e).b(x)
    g { v -> v }
    g(x) { v -> v }
    a.b { }
    f(x).g(y)[0]
    g(
        a,
        b,
    )
}
