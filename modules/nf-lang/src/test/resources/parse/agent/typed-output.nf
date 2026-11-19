nextflow.enable.types = true

record Verdict {
    ok: Boolean
    reason: String
}

agent judge {
    input:
    claim: String

    output:
    verdict: Verdict

    prompt:
    "Is this claim true? ${claim}"
}

workflow {
    main:
    judge('The sky is blue').view { v -> v.reason }
}
