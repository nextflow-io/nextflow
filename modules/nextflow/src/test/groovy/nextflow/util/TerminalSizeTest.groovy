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

import spock.lang.Specification

class TerminalSizeTest extends Specification {

    def 'should parse stty size output'() {
        expect:
        TerminalSize.parse(TEXT) == EXPECTED

        where:
        TEXT            | EXPECTED
        '24 80\n'       | [24, 80] as int[]
        '  50   200  '  | [50, 200] as int[]
        '0 0'           | null
        '24'            | null
        '24 80 1'       | null
        'foo bar'       | null
        ''              | null
        null            | null
    }

    def 'should return the queried size'() {
        given:
        def terminal = Spy(TerminalSize) { query() >> '40 120' }

        expect:
        terminal.size() == [40, 120] as int[]
    }

    def 'should fall back to default size'() {
        given:
        def terminal = Spy(TerminalSize) { query() >> QUERY }

        expect:
        terminal.size() == [TerminalSize.DEFAULT_ROWS, TerminalSize.DEFAULT_COLS] as int[]

        where:
        QUERY << [null, '', '0 0', 'stty: invalid argument']
    }

    def 'should cache the size'() {
        given:
        def terminal = Spy(TerminalSize)

        when:
        def first = terminal.size()
        def second = terminal.size()

        then:
        1 * terminal.query() >> '30 100'
        first == [30, 100] as int[]
        second == [30, 100] as int[]
    }

    def 'should query again when the cache expires'() {
        given:
        def terminal = Spy(TerminalSize)

        when:
        def first = terminal.size()
        def second = terminal.size()
        def third = terminal.size()

        then:
        3 * terminal.now() >>> [1_000L, 1_500L, 2_500L]
        2 * terminal.query() >>> ['30 100', '40 120']
        first == [30, 100] as int[]
        second == [30, 100] as int[]
        third == [40, 120] as int[]
    }
}
