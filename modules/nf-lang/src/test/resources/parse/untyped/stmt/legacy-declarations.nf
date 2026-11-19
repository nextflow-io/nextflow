def f(input) {
    String name = 'a'
    int count
    def String greeting = "Hello ${name}"
    List<String> names = [name, greeting]
    Map<String, List<Integer>> sizes = [:]
    String[] words = ['x']
    int[][] grid
    Map.Entry<String, Integer> entry = null
    def InputStream stream = input
    def java.util.Date date = null
    names.each { String[] parts, int _n -> println(parts) }
    return [name, count, names, sizes, words, grid, entry, stream, date]
}
