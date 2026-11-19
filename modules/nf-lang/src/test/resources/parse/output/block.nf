nextflow.enable.types = true

workflow {
    main:
    samples = channel.of(record(id: 'a', reads: file('a.fq')))
    report = channel.value(file('report.html'))

    publish:
    samples = samples
    report = report
}

output {
    samples: Channel<Record> {
        path { sample ->
            sample.reads >> "reads/${sample.id}/"
        }
        index {
            path 'samples.csv'
            header true
            sep ','
        }
        label 'reads'
    }

    report: Path {
    }
}
