workflow SUB {
    take:
    reads: Channel<Path>

    main:
    counts = reads.count()

    emit:
    counts: Value<Integer> = counts
    total = counts
}
