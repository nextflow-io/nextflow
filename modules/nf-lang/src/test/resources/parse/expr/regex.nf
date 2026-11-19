nextflow.enable.types = true

def f(name: String) -> Boolean {
    def found = name =~ '^S\\d+'
    def matched = name==~'[a-z]+'
    name ==~ 'a.*' && name =~ 'b'
    a == b =~ c != d
    name
        =~ 'x'
}
