params.input = 'samples.csv'
params.outdir = 'results'
params.foo.bar = 1

workflow {
    println params.input
}
