nextflow.enable.types = true

def f() -> String {
    String name = 'a'
    def int count = 1
    FOO name
    "${name} ${count}"
}
