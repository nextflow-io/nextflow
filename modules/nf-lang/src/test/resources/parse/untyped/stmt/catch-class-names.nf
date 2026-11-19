def f() {
    try { g() } catch (List<String> e) { h() }
    try { g() } catch (e: Exception?) { h() }
    try { g() } catch (e: foo) { h() }
}
