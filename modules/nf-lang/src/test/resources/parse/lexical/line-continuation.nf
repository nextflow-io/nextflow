nextflow.enable.types = true

def f(x: Integer) {
    def y = x + \
        1
    def z = x \
        + y
}
