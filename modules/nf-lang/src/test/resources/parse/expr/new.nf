nextflow.enable.types = true

def f() {
    def e = new Exception('message', new RuntimeException())
    println(new IllegalStateException())
    throw e
}
