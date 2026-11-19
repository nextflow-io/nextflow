workflow SUB {
    take:
    reads
    index

    main:
    aligned = reads.combine(index)

    emit:
    aligned
    index = index
}

workflow ONE {
    take:
    ch

    main:
    ch.view()

    emit:
    ch.map { v -> v * 2 }
}
