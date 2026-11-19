nextflow.enable.types = true

def f() {
    log.info('done')
    xs.each { x -> println(x) }
    g()
}
