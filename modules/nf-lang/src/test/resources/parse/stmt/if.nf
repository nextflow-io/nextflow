nextflow.enable.types = true

def f() {
    if (a) {
        g()
    }
    if (a) {
        g()
    } else {
        h()
    }
    if (a) {
        g()
    }
    else if (b) {
        h()
    }
    else {
        i()
    }
}
