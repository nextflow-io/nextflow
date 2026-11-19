nextflow.enable.types = true

def f() {
    a ? b : c ? d : e
    x ? y ?: z : w
}
