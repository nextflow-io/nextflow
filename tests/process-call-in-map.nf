#!/usr/bin/env nextflow

nextflow.enable.types = true

process CONCAT {
    input:
    record(id: String, reads: List<Path>)

    output:
    record(id: id, reads: file("${id}.merged.txt"))

    script:
    """
    cat ${reads.join(' ')} > ${id}.merged.txt
    """
}

process ALIGN {
    input:
    record(id: String, reads: Path, ref: Path)

    output:
    record(id: id, bam: file("${id}.bam"))

    topic:
    tuple(task.process, 'align', '1.0') >> 'versions'

    script:
    """
    cat ${ref} ${reads} > ${id}.bam
    """
}

process INDEX {
    input:
    record(id: String, bam: Path)

    output:
    record(id: id, bai: file("${bam}.bai"))

    script:
    """
    wc -l < ${bam} > ${bam}.bai
    """
}

workflow {
    main:
    ch_samples = channel.of(
        record(id: 'a', reads: [file("$projectDir/data/p1.fa")]),
        record(id: 'b', reads: [file("$projectDir/data/p1.fa"), file("$projectDir/data/p2.fa")]),
    )
    val_ref = channel.value(file("$projectDir/data/p3.fa"))

    ch_aligned = ch_samples
        .combine(ref: val_ref)
        .map { s ->
            def reads = s.reads.size() > 1
                ? CONCAT(record(id: s.id, reads: s.reads)).reads
                : s.reads[0]
            def aligned = ALIGN(record(id: s.id, reads: reads, ref: s.ref))
            def index = INDEX(aligned)
            record(id: s.id, bam: aligned.bam, bai: index.bai)
        }

    ch_aligned.view { r -> "${r.id} ${r.bam.name} ${r.bai.name}" }
    channel.topic('versions').view { v -> "version ${v}" }
}
