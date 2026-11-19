nextflow.enable.types = true

def f() {
    def a = /\d+\.txt$/
    def b = name.replaceAll(/\.fastq(\.gz)?$/, '')
    def c = name =~ /^(\w+)_R[12]/
    def d = /a\/b/
    def e = /multi
line/
    def g = x / 2 / y
}
