nextflow.enable.types = true

workflow {
    channel.of('a').map { String s -> s }
    channel.of('a').map { def s -> s }
    channel.of(tuple(1, 'a')).map { Integer n, def String s -> s }
    channel.of(['a']).map { List<String> xs -> xs }
    channel.of('1.0').map { nextflow.script.types.VersionNumber v -> v }
}
