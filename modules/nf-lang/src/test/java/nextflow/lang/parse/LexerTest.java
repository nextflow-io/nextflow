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
package nextflow.lang.parse;

import static org.assertj.core.api.Assertions.assertThat;

import java.util.ArrayList;
import java.util.List;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.source.Comment;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

/**
 * Specifies how source text becomes tokens, trivia, and lexical errors.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class LexerTest {

    static Tokens tokens(String source) {
        return Lexer.lex(new SourceFile("test.nf", source), true);
    }

    /**
     * The tokens of a script, without EOF, as {@code KIND} for punctuation and
     * keywords and {@code KIND(text)} for tokens with variable text.
     */
    static String lex(String source) {
        var tokens = tokens(source);
        var out = new ArrayList<String>();
        for (int i = 0; i < tokens.count() - 1; i++) {
            var kind = tokens.kind(i);
            out.add(switch (kind) {
                case IDENT, INTEGER, FLOAT, STRING, STRING_TEXT, ERROR -> kind + "(" + tokens.text(i) + ")";
                default -> kind.name();
            });
        }
        return String.join(" ", out);
    }

    static List<ErrorCode> errors(String source) {
        return tokens(source).diagnostics().stream().map(Diagnostic::code).toList();
    }

    @Nested
    class Identifiers {

        @ParameterizedTest
        @CsvSource(delimiter = '|', textBlock = """
            x              | IDENT(x)
            _a1            | IDENT(_a1)
            fastq_2        | IDENT(fastq_2)
            workflow       | IDENT(workflow)
            record         | IDENT(record)
            takeX          | IDENT(takeX)
            """)
        void areAsciiLettersDigitsAndUnderscores(String source, String tokens) {
            assertThat(lex(source)).isEqualTo(tokens);
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', textBlock = """
            as        | AS
            assert    | ASSERT
            catch     | CATCH
            def       | DEF
            else      | ELSE
            enum      | ENUM
            false     | FALSE
            from      | FROM
            if        | IF
            in        | IN
            include   | INCLUDE
            new       | NEW
            null      | NULL
            process   | PROCESS
            return    | RETURN
            throw     | THROW
            true      | TRUE
            try       | TRY
            """)
        void reservedKeywordsAreTheirOwnTokens(String source, String tokens) {
            assertThat(lex(source)).isEqualTo(tokens);
        }

        @ParameterizedTest
        @ValueSource(strings = {"ass", "deff", "iff", "include_", "Process", "nulls"})
        void wordsThatStartWithAKeywordAreIdentifiers(String source) {
            assertThat(lex(source)).isEqualTo("IDENT(" + source + ")");
        }

        @Test
        void mayContainDollarAndNonAsciiLetters() {
            assertThat(lex("$x")).isEqualTo("IDENT($x)");
            assertThat(lex("a$b")).isEqualTo("IDENT(a$b)");
            assertThat(lex("caf\u00e9")).isEqualTo("IDENT(caf\u00e9)");
            assertThat(errors("caf\u00e9")).isEmpty();
        }

        @Test
        void interpolatedNamesDoNotContainDollar() {
            assertThat(lex("\"$a$b\"")).isEqualTo("STRING_START INTERP_PATH INTERP_PATH STRING_END");
        }
    }

    @Nested
    class Numbers {

        @ParameterizedTest
        @CsvSource(delimiter = '|', textBlock = """
            0              | INTEGER(0)
            42             | INTEGER(42)
            1.5            | FLOAT(1.5)
            0.5            | FLOAT(0.5)
            2e-3           | FLOAT(2e-3)
            1.5E10         | FLOAT(1.5E10)
            1e+3           | FLOAT(1e+3)
            """)
        void areDecimalIntegersAndFloats(String source, String tokens) {
            assertThat(lex(source)).isEqualTo(tokens);
            assertThat(errors(source)).isEmpty();
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', textBlock = """
            2.GB           | INTEGER(2) DOT IDENT(GB)
            1..5           | INTEGER(1) RANGE INTEGER(5)
            -1             | MINUS INTEGER(1)
            1.5.round()    | FLOAT(1.5) DOT IDENT(round) LPAREN RPAREN
            """)
        void dotBelongsToANumberOnlyBeforeADigit(String source, String tokens) {
            assertThat(lex(source)).isEqualTo(tokens);
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', textBlock = """
            0x1F           | INTEGER(0x1F)
            0XFF           | INTEGER(0XFF)
            10L            | INTEGER(10L)
            10l            | INTEGER(10l)
            0x1FL          | INTEGER(0x1FL)
            1.5f           | FLOAT(1.5f)
            1e3d           | FLOAT(1e3d)
            1f             | FLOAT(1f)
            2D             | FLOAT(2D)
            """)
        void haveHexAndTypeSuffixes(String source, String tokens) {
            assertThat(lex(source)).isEqualTo(tokens);
            assertThat(errors(source)).isEmpty();
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', textBlock = """
            0x         | INTEGER(0x)
            10GB       | INTEGER(10GB)
            1e         | FLOAT(1e)
            1.5L       | FLOAT(1.5L)
            """)
        void malformedLiteralIsOneTokenWithAnError(String source, String tokens) {
            assertThat(lex(source)).isEqualTo(tokens);
            assertThat(errors(source)).containsExactly(ErrorCode.E0006);
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', textBlock = """
            017        | INTEGER(017)
            00         | INTEGER(00)
            09.5       | FLOAT(09.5)
            0b101      | INTEGER(0b101)
            1_000      | INTEGER(1_000)
            1.0_1      | FLOAT(1.0_1)
            0xFF_FF    | INTEGER(0xFF_FF)
            10i        | INTEGER(10i)
            10G        | INTEGER(10G)
            1.5g       | FLOAT(1.5g)
            .5         | FLOAT(.5)
            """)
        void haveGroovyForms(String source, String tokens) {
            assertThat(lex(source)).isEqualTo(tokens);
            assertThat(errors(source)).isEmpty();
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', quoteCharacter = '`', textBlock = """
            09         | INTEGER(09)     | invalid octal number
            1_         | INTEGER(1_)     | number ending with '_' is invalid
            0b         | INTEGER(0b)     | missing digits after '0b'
            """)
        void malformedGroovyFormsAreOneTokenWithAnError(String source, String tokens, String message) {
            assertThat(lex(source)).isEqualTo(tokens);
            assertThat(tokens(source).diagnostics()).singleElement()
                .satisfies(d -> assertThat(d.code()).isEqualTo(ErrorCode.E0006))
                .satisfies(d -> assertThat(d.message()).isEqualTo(message));
        }

        @Test
        void dotStartsANumberOnlyWhereAValueCanStart() {
            assertThat(lex("x >= .80")).isEqualTo("IDENT(x) GE FLOAT(.80)");
            assertThat(lex("x.5")).isEqualTo("IDENT(x) DOT INTEGER(5)");
        }
    }

    @Nested
    class Strings {

        @ParameterizedTest
        @CsvSource(delimiter = '|', quoteCharacter = '`', textBlock = """
            'a b'          | STRING('a b')
            "a b"          | STRING("a b")
            '''a'''        | STRING('''a''')
            ""\"a""\"      | STRING(""\"a""\")
            'a"b'          | STRING('a"b')
            "it's"         | STRING("it's")
            ''             | STRING('')
            '\\n\\t\\$'    | STRING('\\n\\t\\$')
            """)
        void withoutInterpolationAreOneToken(String source, String tokens) {
            assertThat(lex(source)).isEqualTo(tokens);
            assertThat(errors(source)).isEmpty();
        }

        @Test
        void tripleQuotedStringsMaySpanLines() {
            assertThat(lex("'''a\nb'''")).isEqualTo("STRING('''a\nb''')");
            assertThat(lex("\"\"\"a\nb\"\"\"")).isEqualTo("STRING(\"\"\"a\nb\"\"\")");
        }

        @Test
        void backslashNewlineIsALineContinuation() {
            assertThat(lex("'a\\\nb'")).isEqualTo("STRING('a\\\nb')");
            assertThat(errors("'a\\\nb'")).isEmpty();
        }

        @ParameterizedTest
        @ValueSource(strings = {"\"\\$PWD\"", "\"\\$1 \\$(pwd) \\$\\$\"", "'$PWD'", "'''$1'''"})
        void escapedDollarOrDollarInSingleQuotesIsLiteral(String source) {
            assertThat(lex(source)).isEqualTo("STRING(" + source + ")");
            assertThat(errors(source)).isEmpty();
        }

        @ParameterizedTest
        @ValueSource(strings = {"\"$1\"", "\"$(pwd)\"", "\"a $ b\"", "\"a$\"", "\"\"\"$1\"\"\"", "\"${x}$\""})
        void dollarNotFollowedByANameOrBraceIsAnError(String source) {
            assertThat(errors(source)).containsExactly(ErrorCode.E0005);
        }

        @Test
        void bareDollarErrorCoversTheDollarWithAHint() {
            var diagnostics = tokens("\"a $(pwd)\"").diagnostics();
            assertThat(diagnostics).extracting(Diagnostic::code).containsExactly(ErrorCode.E0005);
            assertThat(diagnostics.get(0).span()).isEqualTo(new Span(3, 4));
            assertThat(diagnostics.get(0).hint()).isEqualTo("write '\\$' for a literal '$'");
        }

        @Test
        void eachBareDollarIsAnError() {
            assertThat(errors("\"$$\"")).containsExactly(ErrorCode.E0005, ErrorCode.E0005);
        }

        @ParameterizedTest
        @ValueSource(strings = {"'\\033[0m'", "'\\101'", "'\\0'", "\"\\377\\477\"", "'\\7'"})
        void octalEscapesAreValid(String source) {
            assertThat(lex(source)).isEqualTo("STRING(" + source + ")");
            assertThat(errors(source)).isEmpty();
        }

        @ParameterizedTest
        @ValueSource(strings = {"'\\d+'", "\"\\q\"", "'\\u12'", "'\\u12G4'", "'\\8'"})
        void invalidEscapeIsAnError(String source) {
            assertThat(errors(source)).containsExactly(ErrorCode.E0004);
        }

        @ParameterizedTest
        @ValueSource(strings = {"'abc", "\"abc", "'''abc", "\"\"\"abc"})
        void unterminatedStringIsAnError(String source) {
            assertThat(errors(source)).containsExactly(ErrorCode.E0002);
        }

        @Test
        void singleLineStringEndsAtTheNewline() {
            assertThat(lex("x = 'a\ny = 1")).isEqualTo("IDENT(x) ASSIGN STRING('a) NL IDENT(y) ASSIGN INTEGER(1)");
            assertThat(errors("x = 'a\ny = 1")).containsExactly(ErrorCode.E0002);
        }
    }

    @Nested
    class Interpolation {

        @ParameterizedTest
        @CsvSource(delimiter = '|', quoteCharacter = '`', textBlock = """
            "${x}"                | STRING_START INTERP_START IDENT(x) INTERP_END STRING_END
            "a ${x} b"            | STRING_START STRING_TEXT(a ) INTERP_START IDENT(x) INTERP_END STRING_TEXT( b) STRING_END
            "${a}${b}"            | STRING_START INTERP_START IDENT(a) INTERP_END INTERP_START IDENT(b) INTERP_END STRING_END
            "${x.y(1)}"           | STRING_START INTERP_START IDENT(x) DOT IDENT(y) LPAREN INTEGER(1) RPAREN INTERP_END STRING_END
            "${m['k']}"           | STRING_START INTERP_START IDENT(m) LBRACKET STRING('k') RBRACKET INTERP_END STRING_END
            "${"in ${x}"}"        | STRING_START INTERP_START STRING_START STRING_TEXT(in ) INTERP_START IDENT(x) INTERP_END STRING_END INTERP_END STRING_END
            "${f { v -> v }}"     | STRING_START INTERP_START IDENT(f) LBRACE IDENT(v) ARROW IDENT(v) RBRACE INTERP_END STRING_END
            "\\${x}"              | STRING("\\${x}")
            '${x}'                | STRING('${x}')
            "$x"                  | STRING_START INTERP_PATH STRING_END
            "a $b.c d"            | STRING_START STRING_TEXT(a ) INTERP_PATH STRING_TEXT( d) STRING_END
            "$x."                 | STRING_START INTERP_PATH STRING_TEXT(.) STRING_END
            "$x.1"                | STRING_START INTERP_PATH STRING_TEXT(.1) STRING_END
            "$a$b"                | STRING_START INTERP_PATH INTERP_PATH STRING_END
            "$x-${y}"             | STRING_START INTERP_PATH STRING_TEXT(-) INTERP_START IDENT(y) INTERP_END STRING_END
            """)
        void splitsTheStringAroundEachExpression(String source, String tokens) {
            assertThat(lex(source)).isEqualTo(tokens);
            assertThat(errors(source)).isEmpty();
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', quoteCharacter = '`', textBlock = """
            "$x"           | $x
            "a $b.c.d e"   | $b.c.d
            "$x.y."        | $x.y
            "$x_1.y_2"     | $x_1.y_2
            """)
        void dollarPathIsANameAndItsProperties(String source, String path) {
            var tokens = tokens(source);
            var i = 0;
            while (tokens.kind(i) != TokenKind.INTERP_PATH)
                i++;
            assertThat(tokens.text(i)).isEqualTo(path);
        }

        @ParameterizedTest
        @ValueSource(strings = {"\"$in\"", "\"$from.x\"", "\"$process\""})
        void dollarBeforeAKeywordThatIsAlsoANameIsAPath(String source) {
            assertThat(lex(source)).contains("INTERP_PATH");
            assertThat(errors(source)).isEmpty();
        }

        @ParameterizedTest
        @ValueSource(strings = {"\"$if\"", "\"$true.x\""})
        void dollarBeforeAReservedWordIsAnError(String source) {
            assertThat(errors(source)).containsExactly(ErrorCode.E0005);
        }

        @Test
        void tripleQuotedStringsInterpolate() {
            assertThat(lex("\"\"\"\n$x\n\"\"\"")).isEqualTo("STRING_START STRING_TEXT(\n) INTERP_PATH STRING_TEXT(\n) STRING_END");
            assertThat(lex("\"\"\"\na ${x}\n\"\"\"")).isEqualTo("STRING_START STRING_TEXT(\na ) INTERP_START IDENT(x) INTERP_END STRING_TEXT(\n) STRING_END");
        }

        @Test
        void newlinesAreIgnoredInsideInterpolation() {
            assertThat(lex("\"${a +\nb}\"")).isEqualTo("STRING_START INTERP_START IDENT(a) PLUS IDENT(b) INTERP_END STRING_END");
        }

        @Test
        void unterminatedInterpolationIsClosedAtEndOfFile() {
            assertThat(lex("\"${x")).isEqualTo("STRING_START INTERP_START IDENT(x) INTERP_END STRING_END");
            assertThat(errors("\"${x")).containsExactly(ErrorCode.E0002);
        }
    }

    @Nested
    class SlashyStrings {

        @ParameterizedTest
        @CsvSource(delimiter = '|', quoteCharacter = '`', textBlock = """
            x = /a+/           | IDENT(x) ASSIGN STRING(/a+/)
            f(/a/, /b/)        | IDENT(f) LPAREN STRING(/a/) COMMA STRING(/b/) RPAREN
            x =~ /\\d+/        | IDENT(x) REGEX_FIND STRING(/\\d+/)
            return /a/         | RETURN STRING(/a/)
            x in /a/           | IDENT(x) IN STRING(/a/)
            [/a/]              | LBRACKET STRING(/a/) RBRACKET
            /a\\/b/            | STRING(/a\\/b/)
            /$/                | STRING(/$/)
            /a$/               | STRING(/a$/)
            """)
        void startWhereAValueCannotEnd(String source, String tokens) {
            assertThat(lex(source)).isEqualTo(tokens);
            assertThat(errors(source)).isEmpty();
        }

        @ParameterizedTest
        @CsvSource(delimiter = '|', quoteCharacter = '`', textBlock = """
            x / 2 / 3          | IDENT(x) SLASH INTEGER(2) SLASH INTEGER(3)
            f() / 2            | IDENT(f) LPAREN RPAREN SLASH INTEGER(2)
            xs[0] / 2          | IDENT(xs) LBRACKET INTEGER(0) RBRACKET SLASH INTEGER(2)
            1.5 / x            | FLOAT(1.5) SLASH IDENT(x)
            'a' / x            | STRING('a') SLASH IDENT(x)
            "${a}" / x         | STRING_START INTERP_START IDENT(a) INTERP_END STRING_END SLASH IDENT(x)
            x /= 2             | IDENT(x) SLASH_ASSIGN INTEGER(2)
            """)
        void slashAfterAValueIsDivision(String source, String tokens) {
            assertThat(lex(source)).isEqualTo(tokens);
        }

        @Test
        void slashAtTheStartOfALineStartsASlashyString() {
            // as in Nextflow, a value can start after a newline
            assertThat(lex("{\nx\n/ 2/\n}")).isEqualTo("LBRACE NL IDENT(x) NL STRING(/ 2/) NL RBRACE");
        }

        @Test
        void slashAtTheStartOfALineInParenthesesIsDivision() {
            assertThat(lex("(x\n/ 2)")).isEqualTo("LPAREN IDENT(x) SLASH INTEGER(2) RPAREN");
        }

        @Test
        void maySpanLines() {
            assertThat(lex("x = /a\nb/")).isEqualTo("IDENT(x) ASSIGN STRING(/a\nb/)");
        }

        @Test
        void commentsAreNotSlashyStrings() {
            assertThat(lex("x = // c\ny = /* c */ 1")).isEqualTo("IDENT(x) ASSIGN NL IDENT(y) ASSIGN INTEGER(1)");
        }

        @ParameterizedTest
        @ValueSource(strings = {"/a$b/", "/a${b}/"})
        void interpolationIsAnError(String source) {
            assertThat(errors(source)).containsExactly(ErrorCode.E0005);
        }

        @Test
        void unterminatedIsAnError() {
            assertThat(lex("x = /a\ny")).isEqualTo("IDENT(x) ASSIGN STRING(/a\ny)");
            assertThat(errors("x = /a\ny")).containsExactly(ErrorCode.E0002);
        }
    }

    @Nested
    class Operators {

        @ParameterizedTest
        @CsvSource(delimiterString = " -- ", textBlock = """
            ( ) [ ] { } , ; :          --  LPAREN RPAREN LBRACKET RBRACKET LBRACE RBRACE COMMA SEMI COLON
            . ?. .. -> ? ?:            --  DOT SAFE_DOT RANGE ARROW QUESTION ELVIS
            = += -= *= x /= %=         --  ASSIGN PLUS_ASSIGN MINUS_ASSIGN STAR_ASSIGN IDENT(x) SLASH_ASSIGN PERCENT_ASSIGN
            == != < <= > >=            --  EQ NE LT LE GT GE
            =~ ==~                     --  REGEX_FIND REGEX_MATCH
            && || | ! + - * x / %      --  AND OR PIPE NOT PLUS MINUS STAR IDENT(x) SLASH PERCENT
            a?.b?:c                    --  IDENT(a) SAFE_DOT IDENT(b) ELVIS IDENT(c)
            """)
        void punctuationAndOperators(String source, String tokens) {
            assertThat(lex(source)).isEqualTo(tokens);
        }

        @Test
        void shiftLikeClosersAreSeparateTokens() {
            assertThat(lex("Map<String,List<Path>>")).isEqualTo("IDENT(Map) LT IDENT(String) COMMA IDENT(List) LT IDENT(Path) GT GT");
            assertThat(lex(">>>")).isEqualTo("GT GT GT");
        }

        @ParameterizedTest
        @CsvSource(delimiterString = " -- ", textBlock = """
            ** <=> ..< *. & ^ ~ <<       --  POWER SPACESHIP RANGE_EXCLUSIVE SPREAD_DOT AMP CARET TILDE SHL
            **= &= |= ^= <<= ?=          --  POWER_ASSIGN AMP_ASSIGN PIPE_ASSIGN CARET_ASSIGN SHL_ASSIGN ELVIS_ASSIGN
            xs*.name                     --  IDENT(xs) SPREAD_DOT IDENT(name)
            x instanceof T               --  IDENT(x) INSTANCEOF IDENT(T)
            1..<5                        --  INTEGER(1) RANGE_EXCLUSIVE INTEGER(5)
            """)
        void groovyOperators(String source, String tokens) {
            assertThat(lex(source)).isEqualTo(tokens);
        }

        @ParameterizedTest
        @CsvSource(delimiterString = " -- ", textBlock = """
            x !in xs                     --  IDENT(x) NOT_IN IDENT(xs)
            x!in[1]                      --  IDENT(x) NOT_IN LBRACKET INTEGER(1) RBRACKET
            x !in(xs)                    --  IDENT(x) NOT_IN LPAREN IDENT(xs) RPAREN
            !input                       --  NOT IDENT(input)
            !in.x                        --  NOT IN DOT IDENT(x)
            x !instanceof T              --  IDENT(x) NOT_INSTANCEOF IDENT(T)
            !instanceofX                 --  NOT IDENT(instanceofX)
            """)
        void negatedInAndInstanceofNeedASeparatorAfter(String source, String tokens) {
            assertThat(lex(source)).isEqualTo(tokens);
        }

        @ParameterizedTest
        @CsvSource(delimiterString = " -- ", textBlock = """
            a==~b       --  IDENT(a) REGEX_MATCH IDENT(b)
            a=~b        --  IDENT(a) REGEX_FIND IDENT(b)
            a = ~b      --  IDENT(a) ASSIGN TILDE IDENT(b)
            a == ~b     --  IDENT(a) EQ TILDE IDENT(b)
            a===~b      --  IDENT(a) EQ REGEX_FIND IDENT(b)
            """)
        void regexOperatorsAreTheLongestMatch(String source, String tokens) {
            assertThat(lex(source)).isEqualTo(tokens);
        }

        @Test
        void notFollowedByAnIdentifierStartingWithInIsNot() {
            assertThat(lex("!inside")).isEqualTo("NOT IDENT(inside)");
        }
    }

    @Nested
    class Newlines {

        @Test
        void runOfNewlinesIsOneToken() {
            assertThat(lex("a\n\n\nb")).isEqualTo("IDENT(a) NL IDENT(b)");
        }

        @Test
        void commentsAndBlankLinesBetweenNewlinesAreTrivia() {
            assertThat(lex("a\n// c\n\n/* d */\nb")).isEqualTo("IDENT(a) NL IDENT(b)");
        }

        @Test
        void leadingNewlinesAreNotEmitted() {
            assertThat(lex("\n\na")).isEqualTo("IDENT(a)");
        }

        @Test
        void areIgnoredInsideParenthesesAndBrackets() {
            assertThat(lex("f(a,\nb)\n[1,\n2]")).isEqualTo("IDENT(f) LPAREN IDENT(a) COMMA IDENT(b) RPAREN NL LBRACKET INTEGER(1) COMMA INTEGER(2) RBRACKET");
        }

        @Test
        void areEmittedInsideBracesEvenWithinParentheses() {
            assertThat(lex("f({\na\nb\n})")).isEqualTo("IDENT(f) LPAREN LBRACE NL IDENT(a) NL IDENT(b) NL RBRACE RPAREN");
        }

        @Test
        void closingBraceClosesUnclosedParenthesesInside() {
            assertThat(lex("{ f(\n}\na")).isEqualTo("LBRACE IDENT(f) LPAREN RBRACE NL IDENT(a)");
        }

        @Test
        void backslashAtTheEndOfALineIsWhitespace() {
            assertThat(lex("x = 1 + \\\n2")).isEqualTo("IDENT(x) ASSIGN INTEGER(1) PLUS INTEGER(2)");
            assertThat(lex("x = 1 \\\r\n+ 2")).isEqualTo("IDENT(x) ASSIGN INTEGER(1) PLUS INTEGER(2)");
            assertThat(errors("x = 1 + \\\n2")).isEmpty();
        }

        @Test
        void backslashElsewhereIsUnexpected() {
            assertThat(errors("x = 1 \\ 2")).containsExactly(ErrorCode.E0001);
        }

        @Test
        void carriageReturnIsWhitespace() {
            assertThat(lex("a\r\nb")).isEqualTo("IDENT(a) NL IDENT(b)");
            assertThat(errors("a\r\nb\r\n")).isEmpty();
        }

        @Test
        void carriageReturnWithoutNewlineIsReportedOnce() {
            assertThat(errors("a\rb\rc")).containsExactly(ErrorCode.E0001);
            assertThat(errors("x = 'a\rb'")).containsExactly(ErrorCode.E0001);
            assertThat(errors("// a\rb\nc /* \r */")).isEmpty();
        }
    }

    @Nested
    class Trivia {

        @Test
        void commentsAreCollectedInSourceOrder() {
            var tokens = tokens("// one\na /* two */ b\n/** three */");
            assertThat(tokens.comments()).containsExactly(
                new Comment(new Span(0, 6), Comment.Kind.LINE),
                new Comment(new Span(9, 18), Comment.Kind.BLOCK),
                new Comment(new Span(21, 33), Comment.Kind.BLOCK));
        }

        @Test
        void lineCommentDoesNotIncludeTheNewline() {
            assertThat(lex("a // c\nb")).isEqualTo("IDENT(a) NL IDENT(b)");
            assertThat(tokens("a // c\r\nb").comments().get(0).span()).isEqualTo(new Span(2, 6));
        }

        @Test
        void blockCommentOverSeveralLinesEndsTheLine() {
            assertThat(lex("a /* b */ c")).isEqualTo("IDENT(a) IDENT(c)");
            assertThat(lex("a /* b\n */ c")).isEqualTo("IDENT(a) NL IDENT(c)");
            assertThat(lex("a /* b\n */\nc")).isEqualTo("IDENT(a) NL IDENT(c)");
            assertThat(lex("(a /* b\n */ c)")).isEqualTo("LPAREN IDENT(a) IDENT(c) RPAREN");
        }

        @Test
        void blockCommentsDoNotNest() {
            assertThat(lex("/* a /* b */ c */")).isEqualTo("IDENT(c) STAR SLASH");
        }

        @Test
        void unterminatedBlockCommentIsAnError() {
            var tokens = tokens("a /* b");
            assertThat(tokens.diagnostics()).extracting(Diagnostic::code).containsExactly(ErrorCode.E0003);
            assertThat(tokens.comments()).containsExactly(new Comment(new Span(2, 6), Comment.Kind.BLOCK));
        }

        @Test
        void slashesInStringsAreNotComments() {
            assertThat(lex("'http://x' /* c */")).isEqualTo("STRING('http://x')");
        }

        @Test
        void shebangOnTheFirstLineOfAScriptIsTrivia() {
            var tokens = tokens("#!/usr/bin/env nf\na");
            assertThat(tokens.shebang()).isEqualTo(new Span(0, 17));
            assertThat(lex("#!/usr/bin/env nf\na")).isEqualTo("IDENT(a)");
        }

        @Test
        void shebangIsNotAllowedInConfigOrAfterTheFirstLine() {
            var config = Lexer.lex(new SourceFile("a.config", "#!/bin/nf"), false);
            assertThat(config.shebang()).isNull();
            assertThat(config.diagnostics()).extracting(Diagnostic::code).containsExactly(ErrorCode.E0001);
            assertThat(errors("\n#!/bin/nf")).containsExactly(ErrorCode.E0001);
        }
    }

    @Nested
    class Spans {

        @Test
        void tokensHaveUtf16Offsets() {
            var tokens = tokens("x = '\u00e9\uD83D\uDE00' + y");
            assertThat(tokens.span(2)).isEqualTo(new Span(4, 9));
            assertThat(tokens.span(4)).isEqualTo(new Span(12, 13));
        }

        @Test
        void endOfFileIsAZeroWidthTokenAtTheEnd() {
            var tokens = tokens("a ");
            assertThat(tokens.kind(tokens.count() - 1)).isEqualTo(TokenKind.EOF);
            assertThat(tokens.span(tokens.count() - 1)).isEqualTo(new Span(2, 2));
        }
    }
}
