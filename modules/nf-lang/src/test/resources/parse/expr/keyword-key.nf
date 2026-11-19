nextflow.enable.types = true

def f() {
    g(if: 1)
    def m = [else: 2]
    def n = [enum: 3, 'if': 4]
}
