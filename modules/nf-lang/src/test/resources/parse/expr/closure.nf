nextflow.enable.types = true

def f() {
    def z = { -> x }
    def a = { v -> v * 2 }
    def b = { x, y -> x + y }
    def c = { x: Integer, y: String -> "${x}${y}" }
    def d = { }
    def e = { log.info('hi') }
    def g = {
        def t = 1
        t + 1
    }
}
