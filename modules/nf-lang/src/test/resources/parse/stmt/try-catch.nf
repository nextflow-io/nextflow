nextflow.enable.types = true

def f() {
    try {
        g()
    }
    catch (e: IOException) {
        h()
    }
    try {
        g()
    } catch (e: IOException | RuntimeException) {
        h()
    }
    try {
        g()
    }
    catch (IOException e) {
        h()
    }
    catch (e) {
        i()
    }
    try {
        g()
    }
    try g()
    catch (e) h()
}
