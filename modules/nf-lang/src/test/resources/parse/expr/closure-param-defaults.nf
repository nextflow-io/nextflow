nextflow.enable.types = true

workflow {
    main:
    [a: 1].each { k, v = 0 -> println("${k} ${v}") }
    [b: 2].each {
        k, v = 1 ->
        println("${k} ${v}")
    }
}
