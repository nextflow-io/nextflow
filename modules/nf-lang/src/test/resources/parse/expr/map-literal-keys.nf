nextflow.enable.types = true

def f(k: String) {
    def a = [1: 'one', 2: 'two']
    def b = [1.5: 'x', (2): 'y']
    def c = ["${k}": 1, "x${k}y": 2]
    def d = [a: 1, 3: 'three']
}
