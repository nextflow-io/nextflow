nextflow.enable.types = true

// Creating the file `FAIL_<sample>` in the launch directory makes the task
// for that sample fail, which simulates a crash in the middle of a run. The
// file is checked when the task is created, rather than by the task itself,
// so that it also works when tasks run in the cloud.
process QUANT {
    tag id

    input:
    record(id: String, bam: Path, bai: Path)
    bed: Path
    args: String

    output:
    record(id: id, counts: file("${id}.counts.tsv"))

    script:
    def fail = file("${workflow.launchDir}/FAIL_${id}").exists()
    """
    ${fail ? "echo 'simulated failure for ${id}' >&2 && exit 1" : ''}
    printf '%s\\t%s\\t%s\\t%s\\n' ${id} \$(wc -l < ${bam}) \$(cat ${bai}) \$(wc -l < ${bed}) > ${id}.counts.tsv
    echo "# args: ${args}" >> ${id}.counts.tsv
    """
}
