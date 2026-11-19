nextflow.enable.types = true

def f() {
    def ints = [0, 42, 1000000, 9223372036854775807, -9223372036854775808]
    def floats = [1.5, 0.5, 2e-3, 1.5E10, 1e+3, 1000.0001]
    def hex = [0x1F, 0XFF, 0x1FL]
    def suffixes = [10L, 10l, 1.5f, 1e3d, 1f, 2D]
    def memory = 2.GB
    def duration = 1.h
    def range = 1..5
}
