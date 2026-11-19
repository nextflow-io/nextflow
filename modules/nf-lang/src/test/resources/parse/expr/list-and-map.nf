nextflow.enable.types = true

def f() {
    def a = []
    def b = [1, 2, 3,]
    def c = [:]
    def d = [id: 'a', 'b-c': 2, (key): v, in: 1]
    def e = [(a) + b, c]
    def g = [c ? a : b]
    def h = [
        id: 1,
        name: 'x',
    ]
}
