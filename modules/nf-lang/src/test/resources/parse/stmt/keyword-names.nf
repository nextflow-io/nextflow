nextflow.enable.types = true

def f(in: Integer, from: Integer) {
    def process = in + from
    [1].collect { in -> in * process }
    [1].each { from, process -> println(from) }
    println process
}
