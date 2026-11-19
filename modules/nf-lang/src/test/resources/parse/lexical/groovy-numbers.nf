nextflow.enable.types = true

def f() {
    def octal = [017, 0789, 00]
    def binary = 0b101
    def separators = [1_000_000, 1_000.000_1, 0xFF_FF, 1__000, 1000_]
    def suffixes = [10i, 10G, 1.5G]
}
