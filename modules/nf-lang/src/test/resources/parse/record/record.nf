nextflow.enable.types = true

record Sample {
    id: String
    fastq_1: Path
    fastq_2: Path?
    meta: Map<String,List<String>>
}

record Pair { left: Integer; right: Integer }
