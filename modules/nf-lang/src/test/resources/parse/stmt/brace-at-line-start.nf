nextflow.enable.types = true

def f() {
    xs.each
    { x -> g(x) }
}
