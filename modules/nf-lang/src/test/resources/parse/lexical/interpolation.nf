nextflow.enable.types = true

def f() {
    def a = "x=${x}"
    def b = "${a}${b.c}"
    def c = "${f(1, "inner ${y}")}"
    def d = """
    multi ${line}
    """
    def e = "${xs.collect { v -> v * 2 }}"
    def g = "${a +
        b}"
}
