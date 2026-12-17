/*
 * Copyright 2013-2026, Seqera Labs
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */
package nextflow.util

import static nextflow.util.Ansi.*

import java.nio.charset.Charset

import spock.lang.Specification
/**
 * Expected values match the output of the jansi library bundled with jline 2.9
 */
class AnsiTest extends Specification {

    def setup() {
        Ansi.setEnabled(true)
    }

    def cleanup() {
        Ansi.setEnabled(true)
    }

    private static Closure lazy(Closure builder) { builder }

    private static String esc(Object value) {
        value.toString().replace('\033', 'ESC').replace(System.lineSeparator(), '\\n')
    }

    def 'should render escape sequences'() {
        expect:
        esc(ANSI()) == EXPECTED

        where:
        ANSI                                                                                                             | EXPECTED
        lazy { ansi() }                                                                                                  | ''
        lazy { ansi().a('x') }                                                                                           | 'x'
        lazy { ansi().fg(Color.RED).a('x') }                                                                             | 'ESC[31mx'
        lazy { ansi().fg(Color.RED).a('x').fg(Color.DEFAULT) }                                                           | 'ESC[31mxESC[39m'
        lazy { ansi().bg(Color.BLUE).a('x').bg(Color.DEFAULT) }                                                          | 'ESC[44mxESC[49m'
        lazy { ansi().a('x').reset() }                                                                                   | 'xESC[m'
        lazy { ansi().a('x').reset().fg(Color.BLUE).a('y').reset() }                                                     | 'xESC[0;34myESC[m'
        lazy { ansi().a(Attribute.INTENSITY_FAINT).a('x').reset() }                                                      | 'ESC[2mxESC[m'
        lazy { ansi().a(Attribute.ITALIC).a(Attribute.INTENSITY_FAINT).a('Plus ').bold().a(3).reset() }                  | 'ESC[3;2mPlus ESC[1m3ESC[m'
        lazy { ansi().bold().a('x').boldOff() }                                                                          | 'ESC[1mxESC[22m'
        lazy { ansi().a('x').a(Attribute.RESET) }                                                                        | 'xESC[m'
        lazy { ansi().cursorUp(3) }                                                                                      | 'ESC[3A'
        lazy { ansi().cursorUp(0) }                                                                                      | 'ESC[0A'
        lazy { ansi().eraseLine() }                                                                                      | 'ESC[K'
        lazy { ansi().a('\r').eraseLine(Erase.ALL) }                                                                     | '\rESC[2K'
        lazy { ansi().eraseLine().newline() }                                                                            | 'ESC[K\\n'
        lazy { ansi().fg(Color.GREEN).a('x').fg(Color.DEFAULT).eraseLine() }                                             | 'ESC[32mxESC[39mESC[K'
        lazy { ansi().a('x').reset().eraseLine() }                                                                       | 'xESC[mESC[K'
        lazy { ansi().a('x').reset().newline() }                                                                         | 'xESC[m\\n'
        lazy { ansi().fg(Color.RED).cursorUp(2) }                                                                        | 'ESC[31mESC[2A'
        lazy { ansi().a('x').fg(Color.CYAN) }                                                                            | 'xESC[36m'
        lazy { ansi().a((String) null) }                                                                                 | 'null'
        lazy { ansi().a(42).a('c' as char).a(1.5).a(true) }                                                              | '42c1.5true'
        lazy { ansi().fg(Color.BLACK).fg(Color.RED).fg(Color.GREEN).fg(Color.YELLOW).fg(Color.BLUE).fg(Color.MAGENTA).fg(Color.CYAN).fg(Color.WHITE).fg(Color.DEFAULT) } | 'ESC[30;31;32;33;34;35;36;37;39m'
        lazy { ansi().bg(Color.BLACK).bg(Color.WHITE).bg(Color.DEFAULT) }                                                | 'ESC[40;47;49m'
    }

    def 'should render plain text when disabled'() {
        given:
        Ansi.setEnabled(false)

        expect:
        !Ansi.isEnabled()
        esc(ansi().a('x').reset().fg(Color.BLUE).a('y').reset()) == 'xy'
        esc(ansi().a(Attribute.ITALIC).a('Plus ').bold().a(3).reset()) == 'Plus 3'
        esc(ansi().cursorUp(3).eraseLine().a('x').eraseLine(Erase.ALL)) == 'x'
        esc(ansi().fg(Color.GREEN).a('x').fg(Color.DEFAULT).eraseLine().newline()) == 'x\\n'
    }

    def 'should inherit enabled flag in child threads'() {
        given:
        Ansi.setEnabled(false)
        Boolean child = null

        when:
        def thread = Thread.start { child = Ansi.isEnabled() }
        thread.join()

        then:
        child == false
    }

    def 'should strip escape sequences'() {
        given:
        def buffer = new ByteArrayOutputStream()
        def stream = new AnsiConsole.StripOutputStream(buffer)

        when:
        stream.write(INPUT.getBytes('UTF-8'))
        stream.flush()

        then:
        buffer.toString('UTF-8') == EXPECTED

        where:
        INPUT                                                                                                   | EXPECTED
        '\033[1m\033[38;5;232m\033[48;5;43m N E X T F L O W \033[m'                                             | ' N E X T F L O W '
        '\033[2m[\033[0;34m\033]8;;file:///tmp/work/ab/cdef\007ab/cdef\033]8;;\007\033[0;2m] \033[mfoo\033[K\n'  | '[ab/cdef] foo\n'
        '\033[3Aup\033[2Kclr\r\n'                                                                               | 'upclr\r\n'
        'plain \u2714 text\n'                                                                                   | 'plain \u2714 text\n'
        '\033]0;title\007after\n'                                                                               | 'after\n'
        '\033]8;;file:///x\033\\link\033]8;;\033\\end\n'                                                    | 'linkend\n'
    }

    def 'should strip escape sequences split across writes'() {
        given:
        def buffer = new ByteArrayOutputStream()
        def stream = new AnsiConsole.StripOutputStream(buffer)

        when:
        '\033[0;3'.getBytes('UTF-8').each { stream.write(it as int) }
        stream.write('4mblue\033'.getBytes('UTF-8'))
        stream.write('[m!'.getBytes('UTF-8'))

        then:
        buffer.toString('UTF-8') == 'blue!'
    }

    def 'should recover from unterminated escape sequences'() {
        given:
        def buffer = new ByteArrayOutputStream()
        def stream = new AnsiConsole.StripOutputStream(buffer)

        when:
        stream.write(INPUT.getBytes('UTF-8'))

        then:
        buffer.toString('UTF-8') == EXPECTED

        where:
        INPUT                                                       | EXPECTED
        'start \033]8;;file:///x unterminated\nline 1\nline 2\n'    | 'start \nline 1\nline 2\n'
        'start \033[12;\nline 1\n'                                  | 'start \nline 1\n'
        'a\033[' + '1' * (AnsiConsole.StripOutputStream.MAX_SEQUENCE + 10) + 'b' | 'a' + '1' * 10 + 'b'
    }

    def 'should strip hyperlinks longer than the max sequence length'() {
        given:
        def buffer = new ByteArrayOutputStream()
        def stream = new AnsiConsole.StripOutputStream(buffer)
        def url = 'file:///scratch/' + 'x' * AnsiConsole.StripOutputStream.MAX_SEQUENCE + '/work/fa/71091a'

        when:
        stream.write("[\033]8;;${url}\007fa/71091a\033]8;;\007] foo\n".toString().getBytes('UTF-8'))

        then:
        buffer.toString('UTF-8') == '[fa/71091a] foo\n'
    }

    def 'should encode console streams with the default charset'() {
        given:
        def buffer = new ByteArrayOutputStream()
        def ascii = new PrintStream(buffer, true, 'US-ASCII')

        when:
        def stream = AnsiConsole.wrap(ascii, STRIP)
        stream.print('done \u2714')
        stream.flush()

        then:
        buffer.toByteArray() == 'done \u2714'.getBytes(Charset.defaultCharset())

        where:
        STRIP << [false, true]
    }
}
