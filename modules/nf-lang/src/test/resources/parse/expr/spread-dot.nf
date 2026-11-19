nextflow.enable.types = true

def f() {
    xs*.name
    xs*.size()
    xs
        *.name
}
