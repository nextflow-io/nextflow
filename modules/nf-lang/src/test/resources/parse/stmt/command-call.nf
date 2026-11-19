nextflow.enable.types = true

def f(x: String) {
    println 'hello'
    log.info "a ${x}", 'b'
    g x, key: 1
    log?.warn x
    println !x
    [1].each { n -> println n }
    if (x) println x
}
