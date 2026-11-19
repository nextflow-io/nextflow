nextflow.enable.types = true

def f() {
    a | b ^ c & d
    ~a
    a << 2 >> 1
    path << 'text' << 'more'
}
