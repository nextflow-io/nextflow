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

import groovy.transform.CompileStatic

/**
 * Converts an HTML document to plain text, for the text alternative of an email.
 *
 * Tags, comments and script/style bodies are removed, {@code <br>} and {@code <p>}
 * become line breaks, and character references are decoded. Follows the HTML5
 * tokenizer rules closely enough to match a full parser on real-world emails,
 * in a single linear pass.
 */
@CompileStatic
class HtmlToText {

    // elements whose content is not parsed as markup
    private static final Set<String> RAW_TEXT_TAGS = Set.of('script', 'style', 'textarea', 'title', 'iframe', 'xmp', 'noembed', 'noframes')

    private static final Set<String> DROPPED_TEXT_TAGS = Set.of('script', 'style', 'iframe', 'xmp', 'noembed', 'noframes')

    // HTML 4.01 named character references, with HTML5 code points
    private static final Map<String,Integer> ENTITIES = [
            'QUOT': 34, 'quot': 34, 'AMP': 38, 'amp': 38, 'apos': 39, 'LT': 60, 'lt': 60, 'GT': 62,
            'gt': 62, 'nbsp': 160, 'iexcl': 161, 'cent': 162, 'pound': 163, 'curren': 164, 'yen': 165, 'brvbar': 166,
            'sect': 167, 'uml': 168, 'COPY': 169, 'copy': 169, 'ordf': 170, 'laquo': 171, 'not': 172, 'shy': 173,
            'REG': 174, 'reg': 174, 'macr': 175, 'deg': 176, 'plusmn': 177, 'sup2': 178, 'sup3': 179, 'acute': 180,
            'micro': 181, 'para': 182, 'middot': 183, 'cedil': 184, 'sup1': 185, 'ordm': 186, 'raquo': 187, 'frac14': 188,
            'frac12': 189, 'frac34': 190, 'iquest': 191, 'Agrave': 192, 'Aacute': 193, 'Acirc': 194, 'Atilde': 195, 'Auml': 196,
            'Aring': 197, 'AElig': 198, 'Ccedil': 199, 'Egrave': 200, 'Eacute': 201, 'Ecirc': 202, 'Euml': 203, 'Igrave': 204,
            'Iacute': 205, 'Icirc': 206, 'Iuml': 207, 'ETH': 208, 'Ntilde': 209, 'Ograve': 210, 'Oacute': 211, 'Ocirc': 212,
            'Otilde': 213, 'Ouml': 214, 'times': 215, 'Oslash': 216, 'Ugrave': 217, 'Uacute': 218, 'Ucirc': 219, 'Uuml': 220,
            'Yacute': 221, 'THORN': 222, 'szlig': 223, 'agrave': 224, 'aacute': 225, 'acirc': 226, 'atilde': 227, 'auml': 228,
            'aring': 229, 'aelig': 230, 'ccedil': 231, 'egrave': 232, 'eacute': 233, 'ecirc': 234, 'euml': 235, 'igrave': 236,
            'iacute': 237, 'icirc': 238, 'iuml': 239, 'eth': 240, 'ntilde': 241, 'ograve': 242, 'oacute': 243, 'ocirc': 244,
            'otilde': 245, 'ouml': 246, 'divide': 247, 'oslash': 248, 'ugrave': 249, 'uacute': 250, 'ucirc': 251, 'uuml': 252,
            'yacute': 253, 'thorn': 254, 'yuml': 255, 'OElig': 338, 'oelig': 339, 'Scaron': 352, 'scaron': 353, 'Yuml': 376,
            'fnof': 402, 'circ': 710, 'tilde': 732, 'Alpha': 913, 'Beta': 914, 'Gamma': 915, 'Delta': 916, 'Epsilon': 917,
            'Zeta': 918, 'Eta': 919, 'Theta': 920, 'Iota': 921, 'Kappa': 922, 'Lambda': 923, 'Mu': 924, 'Nu': 925,
            'Xi': 926, 'Omicron': 927, 'Pi': 928, 'Rho': 929, 'Sigma': 931, 'Tau': 932, 'Upsilon': 933, 'Phi': 934,
            'Chi': 935, 'Psi': 936, 'Omega': 937, 'alpha': 945, 'beta': 946, 'gamma': 947, 'delta': 948, 'epsilon': 949,
            'zeta': 950, 'eta': 951, 'theta': 952, 'iota': 953, 'kappa': 954, 'lambda': 955, 'mu': 956, 'nu': 957,
            'xi': 958, 'omicron': 959, 'pi': 960, 'rho': 961, 'sigmaf': 962, 'sigma': 963, 'tau': 964, 'upsilon': 965,
            'phi': 966, 'chi': 967, 'psi': 968, 'omega': 969, 'thetasym': 977, 'upsih': 978, 'piv': 982, 'ensp': 8194,
            'emsp': 8195, 'thinsp': 8201, 'zwnj': 8204, 'zwj': 8205, 'lrm': 8206, 'rlm': 8207, 'ndash': 8211, 'mdash': 8212,
            'lsquo': 8216, 'rsquo': 8217, 'sbquo': 8218, 'ldquo': 8220, 'rdquo': 8221, 'bdquo': 8222, 'dagger': 8224, 'Dagger': 8225,
            'bull': 8226, 'hellip': 8230, 'permil': 8240, 'prime': 8242, 'Prime': 8243, 'lsaquo': 8249, 'rsaquo': 8250, 'oline': 8254,
            'frasl': 8260, 'euro': 8364, 'image': 8465, 'weierp': 8472, 'real': 8476, 'trade': 8482, 'alefsym': 8501, 'larr': 8592,
            'uarr': 8593, 'rarr': 8594, 'darr': 8595, 'harr': 8596, 'crarr': 8629, 'lArr': 8656, 'uArr': 8657, 'rArr': 8658,
            'dArr': 8659, 'hArr': 8660, 'forall': 8704, 'part': 8706, 'exist': 8707, 'empty': 8709, 'nabla': 8711, 'isin': 8712,
            'notin': 8713, 'ni': 8715, 'prod': 8719, 'sum': 8721, 'minus': 8722, 'lowast': 8727, 'radic': 8730, 'prop': 8733,
            'infin': 8734, 'ang': 8736, 'and': 8743, 'or': 8744, 'cap': 8745, 'cup': 8746, 'int': 8747, 'there4': 8756,
            'sim': 8764, 'cong': 8773, 'asymp': 8776, 'ne': 8800, 'equiv': 8801, 'le': 8804, 'ge': 8805, 'sub': 8834,
            'sup': 8835, 'nsub': 8836, 'sube': 8838, 'supe': 8839, 'oplus': 8853, 'otimes': 8855, 'perp': 8869, 'sdot': 8901,
            'lceil': 8968, 'rceil': 8969, 'lfloor': 8970, 'rfloor': 8971, 'loz': 9674, 'spades': 9824, 'clubs': 9827, 'hearts': 9829,
            'diams': 9830, 'lang': 10216, 'rang': 10217,
    ]

    // HTML5 accepts these without a trailing semicolon
    private static final Set<String> LEGACY_ENTITIES = ENTITIES.findAll { name, cp -> cp >= 160 && cp <= 255 || cp in [34, 38, 60, 62] }.keySet()

    private static final int MAX_LEGACY_ENTITY_LENGTH = 6

    // numeric references in 0x80-0x9F are interpreted as windows-1252
    private static final int[] WINDOWS_1252 = [
            0x20AC, 0x81, 0x201A, 0x0192, 0x201E, 0x2026, 0x2020, 0x2021, 0x02C6, 0x2030, 0x0160, 0x2039, 0x0152, 0x8D, 0x017D, 0x8F,
            0x90, 0x2018, 0x2019, 0x201C, 0x201D, 0x2022, 0x2013, 0x2014, 0x02DC, 0x2122, 0x0161, 0x203A, 0x0153, 0x9D, 0x017E, 0x0178,
    ] as int[]

    private final String html

    private final StringBuilder text

    private int pos

    private HtmlToText(String html) {
        this.html = html
        this.text = new StringBuilder(html.length())
    }

    static String convert(String html) {
        return html ? new HtmlToText(html).run() : html
    }

    private String run() {
        while( pos < html.length() ) {
            final ch = html.charAt(pos)
            if( ch == '<' as char && consumeMarkup() )
                continue
            if( ch == '&' as char )
                consumeEntity()
            else
                text.append(html.charAt(pos++))
        }
        return text.toString()
    }

    /**
     * Consume the markup starting at the current '<', if any.
     *
     * @return {@code true} if markup was consumed, {@code false} if the '<' is plain text
     */
    private boolean consumeMarkup() {
        final n = html.length()
        int i = pos + 1
        if( html.startsWith('!--', i) ) {
            // `<!-->` and `<!--->` are empty comments
            if( html.startsWith('>', i + 3) )
                pos = i + 4
            else if( html.startsWith('->', i + 3) )
                pos = i + 5
            else
                pos = endOf('-->', i + 3)
            return true
        }
        if( i < n && (html.charAt(i) == '!' as char || html.charAt(i) == '?' as char) ) {
            pos = endOf('>', i)
            return true
        }
        final closing = i < n && html.charAt(i) == '/' as char
        if( closing )
            i++
        if( i >= n || !isAsciiLetter(html.charAt(i)) ) {
            if( !closing )
                return false
            // e.g. `</ x>` is a bogus comment
            pos = endOf('>', i)
            return true
        }

        final nameStart = i
        while( i < n && !isTagNameEnd(html.charAt(i)) )
            i++
        final name = html.substring(nameStart, i).toLowerCase(Locale.ROOT)
        pos = endOfTag(i)

        if( name == 'br' || (name == 'p' && !closing) )
            text.append('\n')
        if( !closing && name in RAW_TEXT_TAGS )
            consumeRawText(name)
        return true
    }

    /**
     * Find the end of a start or end tag, skipping quoted attribute values.
     * An unterminated tag runs to the end of the input.
     */
    private int endOfTag(int i) {
        final n = html.length()
        boolean afterEquals = false
        while( i < n ) {
            final ch = html.charAt(i)
            if( ch == '>' as char )
                return i + 1
            if( afterEquals && (ch == '"' as char || ch == '\'' as char) ) {
                final close = html.indexOf((int) ch, i + 1)
                if( close < 0 )
                    return n
                i = close + 1
                afterEquals = false
                continue
            }
            if( ch == '=' as char )
                afterEquals = true
            else if( !Character.isWhitespace(ch) )
                afterEquals = false
            i++
        }
        return n
    }

    /**
     * Consume the content of a raw text element up to its end tag,
     * keeping it as text (textarea, title) or dropping it (script, style).
     */
    private void consumeRawText(String name) {
        final n = html.length()
        int end = html.indexOf('</', pos)
        while( end >= 0 && !isEndTag(end, name) )
            end = html.indexOf('</', end + 2)
        if( end < 0 )
            end = n
        if( name in DROPPED_TEXT_TAGS ) {
            pos = end
            return
        }
        while( pos < end ) {
            if( html.charAt(pos) == '&' as char )
                consumeEntity()
            else
                text.append(html.charAt(pos++))
        }
    }

    private boolean isEndTag(int i, String name) {
        final after = i + 2 + name.length()
        return html.regionMatches(true, i + 2, name, 0, name.length())
                && (after == html.length() || isTagNameEnd(html.charAt(after)))
    }

    /**
     * Decode the character reference starting at the current '&',
     * or emit the '&' as is if there is none.
     */
    private void consumeEntity() {
        final n = html.length()
        int i = pos + 1
        if( i < n && html.charAt(i) == '#' as char ) {
            i++
            final hex = i < n && (html.charAt(i) == 'x' as char || html.charAt(i) == 'X' as char)
            if( hex )
                i++
            final radix = hex ? 16 : 10
            final digitsStart = i
            long codePoint = 0
            int digit
            while( i < n && (digit = asciiDigit(html.charAt(i), radix)) >= 0 ) {
                if( codePoint <= Character.MAX_CODE_POINT )
                    codePoint = codePoint * radix + digit
                i++
            }
            if( i == digitsStart ) {
                text.append('&')
                pos++
                return
            }
            if( i < n && html.charAt(i) == ';' as char )
                i++
            text.appendCodePoint(sanitize(codePoint))
            pos = i
            return
        }

        final nameStart = i
        while( i < n && isAsciiLetterOrDigit(html.charAt(i)) )
            i++
        final name = html.substring(nameStart, i)
        if( i < n && html.charAt(i) == ';' as char && ENTITIES.containsKey(name) ) {
            text.appendCodePoint(ENTITIES.get(name))
            pos = i + 1
            return
        }
        for( int len = Math.min(name.length(), MAX_LEGACY_ENTITY_LENGTH); len >= 2; len-- ) {
            final prefix = name.substring(0, len)
            if( prefix in LEGACY_ENTITIES ) {
                text.appendCodePoint(ENTITIES.get(prefix))
                pos = nameStart + len
                return
            }
        }
        text.append('&')
        pos++
    }

    private static int sanitize(long codePoint) {
        if( codePoint == 0 || codePoint > Character.MAX_CODE_POINT || (codePoint >= 0xD800 && codePoint <= 0xDFFF) )
            return 0xFFFD
        if( codePoint >= 0x80 && codePoint <= 0x9F )
            return WINDOWS_1252[(int) codePoint - 0x80]
        return (int) codePoint
    }

    private int endOf(String delimiter, int from) {
        final i = html.indexOf(delimiter, from)
        return i < 0 ? html.length() : i + delimiter.length()
    }

    private static int asciiDigit(char ch, int radix) {
        return ch < 128 ? Character.digit(ch, radix) : -1
    }

    private static boolean isTagNameEnd(char ch) {
        return ch == '>' as char || ch == '/' as char || Character.isWhitespace(ch)
    }

    private static boolean isAsciiLetter(char ch) {
        return (ch >= 'a' as char && ch <= 'z' as char) || (ch >= 'A' as char && ch <= 'Z' as char)
    }

    private static boolean isAsciiLetterOrDigit(char ch) {
        return isAsciiLetter(ch) || (ch >= '0' as char && ch <= '9' as char)
    }
}
