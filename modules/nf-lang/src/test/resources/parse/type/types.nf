nextflow.enable.types = true

def f(a: Integer, b: List<String>, c: Map<String,List<Path>>, d: Path?, e: List<?>, g: Map<String,?>?) -> Tuple<Integer,String> {
    x as Integer
    x as List<Integer>?
    x as Integer ? a : b
}

def g(xs: List<Integer>= []) {
}
