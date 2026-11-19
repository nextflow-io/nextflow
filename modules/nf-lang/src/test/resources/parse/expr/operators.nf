nextflow.enable.types = true

def f() {
    a ?: b || c && d == e < f + g * h
    !a && -b
    x in xs
    (a + b) * c
    1..n
    x as List<Integer>
}
