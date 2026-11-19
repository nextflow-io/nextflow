/*
 * nf-core/modules fastqc (modules/nf-core/fastqc/main.nf), adapted to the
 * proposed syntax. Changes from the original:
 *
 * - typed record input instead of `tuple val(meta), path(reads)`
 * - one record output instead of the named `html` and `zip` outputs
 * - the `stageAs: '?/*'` staging of `reads` in a `stage:` section
 * - dropped, since `nf run` does not support them (`nf lint` does): the
 *   `versions` topic and the `stub:` section
 * - no `when:` section (deprecated)
 * - `instanceof` and spread-dot `*.` replaced by plain calls
 * - the name pairs built as strings, since a list cannot mix `Path` and
 *   `String`
 * - only `${...}` interpolates; shell variables keep their `\$` escape,
 *   since a bare `$name` is an error
 *
 * Copyright (c) Philip Ewels
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 */

nextflow.enable.types = true

process FASTQC {
    tag id
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container (workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/fastqc:0.12.1--hdfd78af_0'
        : 'quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0')

    input:
    record(
        id: String,
        reads: List<Path>,
    )

    stage:
    stageAs reads, '?/*'

    output:
    record(
        id: id,
        html: files('*.html'),
        zip: files('*.zip'),
    )

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: id
    // Make list of old name and new name pairs to use for renaming in the bash while loop
    def old_new_pairs = reads.size() == 1
        ? ["${reads[0]} ${prefix}.${reads[0].extension}"]
        : reads.withIndex().collect { entry, index -> "${entry} ${prefix}_${index + 1}.${entry.extension}" }.toList()
    def rename_to = old_new_pairs.join(' ')
    def renamed_files = old_new_pairs.collect { pair -> pair.tokenize(' ')[1] }.join(' ')

    // The total amount of RAM allocated by FastQC is the number of threads
    // (--threads) times the amount of RAM per thread (--memory)
    def memory_in_mb = task.memory
        ? (task.memory.toUnit('MB') / task.cpus).intValue()
        : null
    // FastQC memory value allowed range (100 - 10000)
    def fastqc_memory = memory_in_mb > 10000 ? 10000 : (memory_in_mb < 100 ? 100 : memory_in_mb)
    def fastqc_memory_arg = fastqc_memory ? "--memory ${fastqc_memory}" : ''

    """
    printf "%s %s\\n" ${rename_to} | while read old_name new_name; do
        [ -f "\${new_name}" ] || ln -s \$old_name \$new_name
    done

    fastqc \\
        ${args} \\
        --threads ${task.cpus} \\
        ${fastqc_memory_arg} \\
        ${renamed_files}
    """
}
