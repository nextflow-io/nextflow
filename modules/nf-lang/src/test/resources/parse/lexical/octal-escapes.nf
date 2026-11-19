nextflow.enable.types = true

def f() {
    def reset = "\033[0m"
    def a = '\101\60\0'
    def b = "\377 ${reset} \7"
}
