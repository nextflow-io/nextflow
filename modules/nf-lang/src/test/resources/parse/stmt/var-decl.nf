nextflow.enable.types = true

def f() {
    def x = 1
    def y: Integer = 2
    def (a, b) = pair
    def (c: String, d) = pair
}
