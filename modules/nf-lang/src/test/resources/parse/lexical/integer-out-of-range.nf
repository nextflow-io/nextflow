nextflow.enable.types = true

def f() {
    def ok = -9223372036854775808L
    def a = 9223372036854775808L
    def b = -9223372036854775809L
    def c = 2147483648i
    def big = 9223372036854775808
}
