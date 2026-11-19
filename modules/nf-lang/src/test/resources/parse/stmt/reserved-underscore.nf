nextflow.enable.types = true

def f(_: String) {
    def _ = 1
    _ = 2
    println(_)
    [1].each { _ -> null }
}
