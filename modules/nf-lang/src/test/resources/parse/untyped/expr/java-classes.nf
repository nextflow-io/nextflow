def f(path) {
    def date = new java.util.Date()
    def names = new ArrayList<String>()
    def file = java.nio.file.Paths.get(path)
    def text = path as java.lang.String
    def isText = text instanceof java.lang.CharSequence
    try {
        file.text
    }
    catch (java.io.IOException | java.lang.IllegalStateException e) {
        println(e)
    }
    return [date, names, isText]
}
