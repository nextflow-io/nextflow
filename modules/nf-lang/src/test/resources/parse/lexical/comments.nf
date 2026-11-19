nextflow.enable.types = true

// A line comment
/*
 * A block comment
 */
def f() -> Integer { // trailing comment
    /* inline */ 1 /* after */
}
/** A doc comment */
record R {
    x: Integer // field comment
}
