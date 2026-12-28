#!/usr/bin/env nextflow

nextflow.enable.types = true

process SETUP {
    input:
    record(id: String)

    output:
    record(model: file('model.txt'), score: 0)

    script:
    """
    echo ${id} > model.txt
    """
}

process UPDATE {
    input:
    record(id: String, model: Path, score: Integer, rate: Integer)

    stage:
    // the model of the previous iteration has the same name as the output
    stageAs model, 'previous.txt'

    output:
    record(model: file('updated.txt'), score: score + rate)

    script:
    """
    cat previous.txt > updated.txt
    echo ${score + rate} >> updated.txt
    """
}

process CONVERGED {
    input:
    score: Integer

    output:
    stdout().trim() == 'yes'

    script:
    """
    [ ${score} -ge 6 ] && echo yes || echo no
    """
}

workflow {
    channel.of( record(id: 'a', rate: 2), record(id: 'b', rate: 3), record(id: 'c', rate: 1) )
        .map { s ->
            def result = iterate(SETUP(s), until: { m -> CONVERGED(m.score) }, maxIterations: 4) { m ->
                UPDATE(m + record(id: s.id, rate: s.rate))
            }
            "${s.id} score=${result.score} steps=${result.model.readLines().size() - 1}"
        }
        .view()
}
