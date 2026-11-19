nextflow.enable.types = true

def f(x: Integer) {
    if (x < 0)
        throw new IllegalArgumentException("negative: ${x}")
    throw new Exception()
}
