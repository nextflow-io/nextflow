nextflow.enable.types = true

def f() {
    def a = 'single'
    def b = "double"
    def c = '''triple
single'''
    def d = """triple
double"""
    def e = 'it\'s \"x\" \\ \t \n \b \f \r \s \$ é'
    def g = "escaped dollars: \$1 \$(pwd) \$\$ \$HOME end\$"
    def h = 'line \
continued'
    def i = ''
}
