String greet(String name, int times = 1) {
    "Hello ${name}" * times
}

def String shout(def message) {
    message.toUpperCase()
}

List<String> names(String[] values) {
    values.toList()
}

Map<String, Integer>[] counts() {
    null
}

def java.util.Date today() {
    null
}

boolean isEmpty(Map<String, ?> m) {
    m.isEmpty()
}
