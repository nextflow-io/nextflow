nextflow.enable.types = true

def f() {
    def a = [a.b: 1]
    def b = [1 + 1: 2]
    def c = [x: 1, -1: 2]
}
