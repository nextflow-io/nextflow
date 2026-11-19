nextflow.enable.types = true

def f() {
    def a: Map<String,List<Path>> = [:]
    def b: List<List<Integer>>= []
    def c: String?= null
    def d = a >> 1
}
