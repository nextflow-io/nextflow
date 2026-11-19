nextflow.enable.types = true

def f(m: Map<String, Integer>) {
    m.'a-b'
    m."a b"
    m?.'c'
    'abc'.'size'()
}
