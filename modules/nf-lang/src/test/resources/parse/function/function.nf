nextflow.enable.types = true

def none() {
}

def typed(n: Integer, s: String) -> String {
    "${n}${s}"
}

def defaults(n: Integer, suffix: String = '', opts: Map<String,Integer> = [:]) -> String {
    if (n >= 1000) {
        return "${n / 1000}k${suffix}"
    }
    "${n}${suffix}"
}

def nullable(x: Path?) -> List<Path> {
    return x != null ? [x] : []
}
