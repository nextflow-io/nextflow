nextflow.enable.types = true

def f() {
    def a = x +
        y
    def b = x
        .y()
        ?.z
    def c = cond
        ? 1
        : 2
    def d = a
        && b
        || c
    def e = a ?:
        b
    def g = a
        ?: b
    def h = [
        1,
        2,
    ]
    x = 1; y = 2
    if (a) {
    }
    else {
    }
}
