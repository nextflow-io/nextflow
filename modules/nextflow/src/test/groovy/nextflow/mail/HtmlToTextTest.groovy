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

package nextflow.mail

import spock.lang.Specification
import spock.lang.Timeout
import spock.lang.Unroll

class HtmlToTextTest extends Specification {

    @Unroll
    def 'should convert html to text: #html'() {
        expect:
        HtmlToText.convert(html) == expected

        where:
        html                                                        | expected
        null                                                        | null
        ''                                                          | ''
        '<h1>Big title</h1><p>Hello <b>world</b></p>'               | 'Big title\nHello world'
        'one<br>two<BR/>three</br>four'                             | 'one\ntwo\nthree\nfour'
        '<P class="x">a</P><pre>b</pre><param name="c">'            | '\nab'
        '<h1>1 < 5</h1> a<b'                                        | '1 < 5 a'
        '<a title="a>b" alt=\'c>d\'>link</a>'                       | 'link'
        '<a b"c>d</a>'                                              | 'd'
        'a<!-- comment -->b<!DOCTYPE html><?xml x?><![CDATA[c]]>d'  | 'abd'
        'a<!-- unterminated'                                        | 'a'
        'a<!-->b<!--->c<p>d'                                        | 'abc\nd'
        '<p>a</p><!--[if mso]><table><tr><td>mso</td></tr></table><![endif]--><!--[if !mso]><!--><p>b</p><!--<![endif]-->' | '\na\nb'
        '<html><head><title>T</title></head><body><p>Hi</p></body></html>' | 'T\nHi'
        '<iframe>a</iframe><xmp><i>b</i></xmp><noembed>c</noembed><noframes>d</noframes>e' | 'e'
        '<style>p{}</style  ><SCRIPT>1 < 2</SCRIPT>text'            | 'text'
        'a<script>unterminated <b>x</b>'                            | 'a'
        '<script>a</scriptx>b</script>c'                            | 'c'
        '<textarea><b>raw</b> &amp;</textarea>'                     | '<b>raw</b> &'
        '</ x>a</>b'                                                | 'ab'
    }

    @Unroll
    def 'should decode character references: #html'() {
        expect:
        HtmlToText.convert(html) == expected

        where:
        html                                        | expected
        '&amp; &lt; &gt; &quot; &apos; &AMP;'       | '& < > " \' &'
        '&eacute; &szlig; &times; &hearts; &lang;'  | '\u00e9 \u00df \u00d7 \u2665 \u27e8'
        '&#65;&#x41;&#X41; &#128512;'               | 'AAA \ud83d\ude00'
        '&amp &copy 2020 &notit'                    | '& \u00a9 2020 \u00acit'
        '&unknown; AT&T; &; &#; &#x;'               | '&unknown; AT&T; &; &#; &#x;'
        '&#150; &#x80;'                             | '\u2013 \u20ac'
        '&#\u0661\u0662\u0663;'                         | '&#\u0661\u0662\u0663;'
        '&#0; &#xD800; &#x110000; &#99999999999;'   | '\ufffd \ufffd \ufffd \ufffd'
        '<a href="?a=1&amp;b=2">x</a>'              | 'x'
    }

    @Timeout(10)
    def 'should run in linear time on malformed input'() {
        expect:
        HtmlToText.convert(input * 100_000) != null

        where:
        input << ['a<b ', '<!--', '<script>', '<a x="', '&#1', '&amp', '<</']
    }
}
