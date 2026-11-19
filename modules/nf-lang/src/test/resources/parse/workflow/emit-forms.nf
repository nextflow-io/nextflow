nextflow.enable.types = true

workflow W {
    main:
    ch = f()
    v = g()
    out = h()

    emit:
    named: Channel<Integer> = ch
    untyped = v.map { x -> x + 1 }
    out: Channel<Integer>
    v
}
