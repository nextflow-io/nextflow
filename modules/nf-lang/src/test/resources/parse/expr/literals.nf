nextflow.enable.types = true

def f() {
    record(integer: 42, float: 1.5, single: 'a', double: "b", yes: true, no: false, none: null)
}
