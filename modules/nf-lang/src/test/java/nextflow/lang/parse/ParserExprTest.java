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

import java.util.List;
import java.util.Random;
import nextflow.lang.ast.Expr;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.source.SourceFile;
import org.junit.jupiter.api.Nested;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

/**
 * Specifies how expressions are parsed: precedence, associativity, calls, literals, and newlines.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
class ParserExprTest {

    static ParseResult<Expr> parseResult(String source) {
        return Parser.parseExpression(new SourceFile("test.nf", source));
    }

    /** Parse a valid expression as an S-expression. */
    static String parse(String source) {
        var result = parseResult(source);
        assertThat(result.diagnostics()).as("diagnostics for %s", source).isEmpty();
        return Sexpr.of(result.root());
    }

    static List<ErrorCode> errors(String source) {
        return parseResult(source).diagnostics().stream().map(Diagnostic::code).toList();
    }

    @Nested
    class Precedence {

        @ParameterizedTest(name = "{0}  =>  {1}")
        @CsvSource(delimiterString = "=>", textBlock = """
            a ?: b || c            => (?: a (|| b c))
            a || b && c            => (|| a (&& b c))
            a && b =~ c            => (&& a (=~ b c))
            a || b ==~ c && d      => (|| a (&& (==~ b c) d))
            a =~ b == c            => (=~ a (== b c))
            a == b ==~ c           => (==~ (== a b) c)
            a ==~ b + c            => (==~ a (+ b c))
            a && b == c            => (&& a (== b c))
            a == b < c             => (== a (< b c))
            a < b + c              => (< a (+ b c))
            x in xs + ys           => (in x (+ xs ys))
            a + b as T == c        => (== (as (+ a b) T) c)
            a + b .. c * d         => (.. (+ a b) (* c d))
            a .. b as List         => (as (.. a b) List)
            a + b * c              => (+ a (* b c))
            a * b + c              => (+ (* a b) c)
            -a * b                 => (* (- a) b)
            !a && b                => (&& (! a) b)
            !x in xs               => (in (! x) xs)
            -a.b                   => (- (. a b))
            -f(x)                  => (- (call f x))
            !a.b()                 => (! (call .a b))
            a.b[0].c               => (. (index (. a b) 0) c)
            (a + b) * c            => (* (() (+ a b)) c)
            c ? a + 1 : b * 2      => (? c (+ a 1) (* b 2))
            a || b ? x : y         => (? (|| a b) x y)
            a ?: b ? x : y         => (?: a (? b x y))
            a || b | c             => (|| a (| b c))
            a && b | c             => (&& a (| b c))
            a | b ^ c              => (| a (^ b c))
            a ^ b & c              => (^ a (& b c))
            a & b =~ c             => (& a (=~ b c))
            a !in b + c            => (!in a (+ b c))
            x instanceof T && y    => (&& (instanceof x T) y)
            x !instanceof T || y   => (|| (!instanceof x T) y)
            a == x instanceof T    => (== a (instanceof x T))
            a < b << c             => (< a (<< b c))
            a << b + c             => (<< a (+ b c))
            a >> b * c             => (>> a (* b c))
            a >>> b * c            => (>>> a (* b c))
            a + b ..< c            => (..< (+ a b) c)
            a * b ** c             => (* a (** b c))
            -a ** b                => (- (** a b))
            +a ** b                => (+ (** a b))
            -2 ** 2                => (- (** 2 2))
            !a ** b                => (** (! a) b)
            ~a ** b                => (** (~ a) b)
            a ** -b                => (** a (- b))
            ~a + b                 => (+ (~ a) b)
            xs*.name.size()        => (call .(*. xs name) size)
            xs*.f(x)               => (call *.xs f x)
            """)
        void bindsTighterOperatorsFirst(String source, String parsed) {
            assertThat(parse(source)).isEqualTo(parsed);
        }

        @Test
        void spaceshipIsAnEqualityOperator() {
            assertThat(parse("a <=> b < c")).isEqualTo("(<=> a (< b c))");
        }
    }

    @Nested
    class Associativity {

        @ParameterizedTest(name = "{0}  =>  {1}")
        @CsvSource(delimiterString = "=>", textBlock = """
            a - b - c              => (- (- a b) c)
            a / b / c              => (/ (/ a b) c)
            a % b * c              => (* (% a b) c)
            a || b || c            => (|| (|| a b) c)
            a && b && c            => (&& (&& a b) c)
            x as A as B            => (as (as x A) B)
            a ?: b ?: c            => (?: a (?: b c))
            a ? b : c ? d : e      => (? a b (? c d e))
            a ? b ? c : d : e      => (? a (? b c d) e)
            --a                    => (- (- a))
            !!a                    => (! (! a))
            ~~a                    => (~ (~ a))
            +-a                    => (+ (- a))
            a ** b ** c            => (** (** a b) c)
            a << b >> c            => (>> (<< a b) c)
            a >> b >>> c           => (>>> (>> a b) c)
            a | b | c              => (| (| a b) c)
            a & b ^ c & d          => (^ (& a b) (& c d))
            """)
        void leftExceptTernaryElvisAndPrefix(String source, String parsed) {
            assertThat(parse(source)).isEqualTo(parsed);
        }

        @ParameterizedTest
        @ValueSource(strings = {"a == b == c", "a != b == c", "a < b < c", "a <= b in c", "1..2..3", "a =~ b =~ c", "a ==~ b =~ c",
            "a <=> b == c", "a !in b < c", "1..<2..3", "a << 1..2", "1..2 >> a"})
        void comparisonsAndRangesCannotBeChained(String source) {
            assertThat(errors(source)).containsExactly(ErrorCode.E0103);
        }

        @Test
        void chainedComparisonStillParsesLeftToRight() {
            var result = parseResult("a < b < c");
            assertThat(Sexpr.of(result.root())).isEqualTo("(< (< a b) c)");
        }
    }

    @Nested
    class Calls {

        @ParameterizedTest(name = "{0}  =>  {1}")
        @CsvSource(delimiterString = "=>", textBlock = """
            f()                    => (call f)
            f(x, y)                => (call f x y)
            f(x,)                  => (call f x)
            a.b(x)                 => (call .a b x)
            a?.b(x)                => (call ?.a b x)
            (e).b(x)               => (call .(() e) b x)
            f { }                  => (call f {})
            f(x) { v -> v }        => (call f x {v -> v})
            a.b { }                => (call .a b {})
            a.b(x) { }             => (call .a b x {})
            f(x).y                 => (. (call f x) y)
            f(x)[0]                => (index (call f x) 0)
            f(x).g(y)              => (call .(call f x) g y)
            f(a: 1, 'b-c': 2, from: 3) => (call f a: 1 b-c: 2 from: 3)
            f("k": v)              => (call f k: v)
            f(x, by: 'id')         => (call f x by: 'id')
            a.in(x)                => (call .a in x)
            a.process              => (. a process)
            """)
        void calleeIsANameOrMember(String source, String parsed) {
            assertThat(parse(source)).isEqualTo(parsed);
        }

        @ParameterizedTest
        @ValueSource(strings = {"(e) { }", "f { } { }", "1 { }"})
        void anyOtherCalleeOfAClosureIsAnError(String source) {
            assertThat(errors(source)).containsExactly(ErrorCode.E0104);
        }

        @ParameterizedTest(name = "{0}  =>  {1}")
        @CsvSource(delimiterString = "=>", textBlock = """
            f(x)(y)          => (invoke (call f x) y)
            (f)(x)           => (invoke (() f) x)
            xs[0](x)         => (invoke (index xs 0) x)
            { a -> a }(1)    => (invoke {a -> a} 1)
            f(x) { }(y)      => (invoke (call f x {}) y)
            """)
        void anyOtherExpressionCanBeCalledWithParentheses(String source, String expected) {
            assertThat(parse(source)).isEqualTo(expected);
        }

        @Test
        void invalidNamedArgumentIsAnError() {
            assertThat(errors("f(a.b: 1)")).containsExactly(ErrorCode.E0105);
            assertThat(errors("f(\"${k}\": 1)")).containsExactly(ErrorCode.E0105);
        }

        @ParameterizedTest
        @ValueSource(strings = {"f(if: 1)", "f(else: 1)", "f(enum: 1)", "f(new: 1)", "f(try: 1)", "f(assert: 1)"})
        void statementKeywordsAreNotArgumentNames(String source) {
            assertThat(errors(source)).containsExactly(ErrorCode.E0105);
        }

        @ParameterizedTest
        @ValueSource(strings = {"a.if", "a.else(x)", "a?.enum", "a.new", "a.catch(x)", "a.throw"})
        void statementKeywordsAreNotMemberNames(String source) {
            assertThat(errors(source)).containsExactly(ErrorCode.E0100);
        }
    }

    @Nested
    class Literals {

        @ParameterizedTest(name = "{0}  =>  {1}")
        @CsvSource(delimiterString = "=>", textBlock = """
            42                     => 42
            9223372036854775807    => 9223372036854775807
            -9223372036854775808   => (- 9223372036854775808)
            1.5                    => 1.5
            2e-3                   => 0.002
            true                   => true
            false                  => false
            null                   => null
            """)
        void numbersBooleansAndNull(String source, String parsed) {
            assertThat(parse(source)).isEqualTo(parsed);
        }

        @ParameterizedTest(name = "{0}  =>  {1}")
        @CsvSource(delimiterString = "=>", textBlock = """
            0x1F                   => 31
            0xff                   => 255
            0                      => 0
            10L                    => 10
            0x10L                  => 16
            1.5f                   => 1.5
            1e3d                   => 1000.0
            2D                     => 2.0
            0x7FFFFFFFFFFFFFFF     => 9223372036854775807
            """)
        void numbersHaveHexAndTypeSuffixes(String source, String parsed) {
            assertThat(parse(source)).isEqualTo(parsed);
        }

        @Test
        void minimumIntegerIsTheOnlyNegatedOverflow() {
            var value = (Expr.Unary) parseResult("-9223372036854775808").root();
            assertThat(((Expr.IntLit) value.operand()).value()).isEqualTo(Long.MIN_VALUE);
        }

        @ParameterizedTest
        @ValueSource(strings = {"9223372036854775808L", "0x8000000000000000L", "-9223372036854775809L", "-9223372036854775808L.abs()", "2147483648i"})
        void integerOutOfRangeOfItsSuffixIsAnError(String source) {
            assertThat(errors(source)).containsExactly(ErrorCode.E0007);
        }

        @ParameterizedTest
        @ValueSource(strings = {"9223372036854775808", "99999999999999999999", "99999999999999999999G"})
        void integerBeyond64BitsWithoutSuffixIsBig(String source) {
            assertThat(errors(source)).isEmpty();
        }

        @ParameterizedTest
        @ValueSource(strings = {"1e999d", "1e-999d", "0.1e-400f"})
        void floatOutOfRangeIsAnError(String source) {
            assertThat(errors(source)).containsExactly(ErrorCode.E0008);
        }

        @ParameterizedTest
        @ValueSource(strings = {"1e999", "1e-999", "1e999G"})
        void decimalWithoutRangeSuffixIsBig(String source) {
            assertThat(errors(source)).isEmpty();
        }

        @Test
        void zeroFloatIsNotAnUnderflow() {
            assertThat(parse("0.0e-999")).isEqualTo("0.0");
        }

        @ParameterizedTest(name = "{0}  =>  {1}")
        @CsvSource(delimiterString = "=>", quoteCharacter = '`', textBlock = """
            'a b'                  => 'a b'
            "a b"                  => 'a b'
            'it\\'s'               => 'it's'
            "\\$x"                 => '$x'
            '\\u0041\\s\\\\'       => 'A \\'
            '\\101\\60\\0619'      => 'A019'
            "\\$1 \\$(x) \\$\\$"   => '$1 $(x) $$'
            "a${x}b"               => (str 'a' x 'b')
            "${a}${b.c}"           => (str a (. b c))
            "${"n${x}"}"           => (str (str 'n' x))
            "a $x b"               => (str 'a ' x ' b')
            "$a.b.c."              => (str (. (. a b) c) '.')
            "$x.in"                => (str (. x in))
            /\\d+\\.txt/            => '\\d+\\.txt'
            /a\\/b/                 => 'a/b'
            /it's "x"/             => 'it's "x"'
            """)
        void stringsAreDecoded(String source, String parsed) {
            assertThat(parse(source)).isEqualTo(parsed);
        }

        @Test
        void lineContinuationIsRemovedFromTheValue() {
            assertThat(parse("'''a\\\nb'''")).isEqualTo("'ab'");
        }

        @Test
        void dollarPathHasTheSameTreeAsBraces() {
            assertThat(parse("\"$a.b\"")).isEqualTo(parse("\"${a.b}\""));
        }

        @Test
        void emptyInterpolationIsAnError() {
            assertThat(errors("\"${}\"")).containsExactly(ErrorCode.E0100);
        }
    }

    @Nested
    class ListsAndMaps {

        @ParameterizedTest(name = "{0}  =>  {1}")
        @CsvSource(delimiterString = "=>", textBlock = """
            []                     => []
            [:]                    => [:]
            [1, 2,]                => [1 2]
            [a: 1, 'b-c': 2]       => ['a': 1 'b-c': 2]
            [as: 1, in: 2]         => ['as': 1 'in': 2]
            [(k): v]               => [(() k): v]
            [(a) + b]              => [(+ (() a) b)]
            [(a).b, c]             => [(. (() a) b) c]
            [c ? a : b]            => [(? c a b)]
            [[1], [a: 2]]          => [[1] ['a': 2]]
            [1: a, 2.5: b]         => [1: a 2.5: b]
            [1 + 1, 2]             => [(+ 1 1) 2]
            [a: 1, 2: b]           => ['a': 1 2: b]
            """)
        void areDecidedAfterTheBracket(String source, String parsed) {
            assertThat(parse(source)).isEqualTo(parsed);
        }

        @ParameterizedTest
        @ValueSource(strings = {"[a.b: 1]", "[1 + 1: 2]", "[-1: 2]", "[a: 1, b.c: 2]", "[a: 1, 1 + 1: 2]"})
        void keyThatIsNotANameLiteralOrParenthesizedIsAnError(String source) {
            assertThat(errors(source)).containsExactly(ErrorCode.E0105);
        }

        @Test
        void interpolatedStringIsAKey() {
            assertThat(parse("[\"${k}\": v]")).isEqualTo("[(str k): v]");
        }

        @ParameterizedTest
        @ValueSource(strings = {"[if: 1]", "[a: 1, else: 2]", "[enum: 1]"})
        void ifElseAndEnumAreNotKeys(String source) {
            assertThat(errors(source)).containsExactly(ErrorCode.E0105);
        }

        @Test
        void missingValueInMapIsAnError() {
            assertThat(errors("[a: 1, b]")).containsExactly(ErrorCode.E0100);
        }
    }

    @Nested
    class Closures {

        @ParameterizedTest(name = "{0}  =>  {1}")
        @CsvSource(delimiterString = "=>", textBlock = """
            { }                    => {}
            { x }                  => {x}
            { -> x }               => {x}
            { v -> v * 2 }         => {v -> (* v 2)}
            { a, b -> a + b }      => {a b -> (+ a b)}
            { a: Integer -> a }    => {a: Integer -> a}
            { a; b }               => {a; b}
            { x = 1 }              => {(= x 1)}
            """)
        void haveParametersOnlyBeforeAnArrow(String source, String parsed) {
            assertThat(parse(source)).isEqualTo(parsed);
        }

        @Test
        void bodyStatementsAreSeparatedByNewlines() {
            assertThat(parse("{ v ->\n    def x = v\n    x + 1\n}")).isEqualTo("{v -> VarDecl; (+ x 1)}");
        }
    }

    @Nested
    class Casts {

        @ParameterizedTest(name = "{0}  =>  {1}")
        @CsvSource(delimiterString = "=>", textBlock = """
            x as Integer                 => (as x Integer)
            x as List<Integer>           => (as x List<Integer>)
            x as Map<String,List<Path>>  => (as x Map<String, List<Path>>)
            x as Integer?                => (as x Integer?)
            x as Integer ? a : b         => (? (as x Integer) a b)
            x as Integer? ? a : b        => (? (as x Integer?) a b)
            a < b as Integer             => (< a (as b Integer))
            a in b as List               => (in a (as b List))
            """)
        void takeATypeOnTheRight(String source, String parsed) {
            assertThat(parse(source)).isEqualTo(parsed);
        }

        @ParameterizedTest
        @CsvSource(delimiterString = "=>", textBlock = """
            x as T < c                   => (< (as x T) c)
            x as T<U> < c                => (< (as x T<U>) c)
            x instanceof T < c           => (< (instanceof x T) c)
            a < b instanceof T           => (< a (instanceof b T))
            a instanceof T as U          => (as (instanceof a T) U)
            a as T instanceof U          => (instanceof (as a T) U)
            """)
        void lessThanOpensTypeArgumentsOnlyIfTheyAreClosed(String source, String parsed) {
            assertThat(parse(source)).isEqualTo(parsed);
        }

        @Test
        void missingTypeIsAnError() {
            assertThat(errors("x as 1")).containsExactly(ErrorCode.E0100);
        }
    }

    @Nested
    class Newlines {

        @ParameterizedTest(name = "{0}")
        @ValueSource(strings = {"a +\nb", "a ||\nb", "a ?\nb :\nc", "a ?:\nb", "a =~\nb", "a ==~\nb", "a in\nb", "x as\nT", "-\na", "!\na", "a.\nb", "a?.\nb"})
        void continueAfterATokenThatCannotEndAnExpression(String source) {
            assertThat(parseResult(source).diagnostics()).isEmpty();
        }

        @ParameterizedTest(name = "{0}")
        @ValueSource(strings = {"a\n.b", "a\n?.b", "a\n? b\n: c", "a\n?: b", "a\n* b", "a\n% b", "a\n== b",
            "a\n!= b", "a\n=~ b", "a\n==~ b", "a\n< b", "a\n<= b", "a\n> b", "a\n>= b", "a\n&& b", "a\n|| b", "a\n.. b", "a\nin b", "a\nas T",
            "a\n| b", "a\n& b", "a\n^ b", "a\n<=> b", "a\n<< b", "a\n>> b", "a\n..< b", "a\n!in b", "a\ninstanceof T", "a\n*.b"})
        void continueBeforeATokenThatCannotStartAStatement(String source) {
            assertThat(parseResult(source).diagnostics()).isEmpty();
        }

        @ParameterizedTest(name = "{0}")
        @ValueSource(strings = {"a\n+ b", "a\n- b", "a\n!b", "a\n~b", "a\n(b)", "a\n[0]", "f\n{ }"})
        void tokenThatCanStartAStatementEndsTheExpression(String source) {
            assertThat(errors(source)).containsExactly(ErrorCode.E0100);
        }

        @Test
        void slashAtTheStartOfALineStartsASlashyString() {
            assertThat(errors("a\n/ b/")).containsExactly(ErrorCode.E0100);
        }

        @Test
        void areIgnoredInsideParentheses() {
            assertThat(parse("f(a,\n  b\n)")).isEqualTo("(call f a b)");
        }
    }

    @Nested
    class New {

        @ParameterizedTest(name = "{0}  =>  {1}")
        @CsvSource(delimiterString = "=>", textBlock = """
            new Exception()                => (new Exception)
            new Exception('a', b)          => (new Exception 'a' b)
            new Exception('a').message     => (. (new Exception 'a') message)
            """)
        void takesATypeAndArguments(String source, String parsed) {
            assertThat(parse(source)).isEqualTo(parsed);
        }

        @Test
        void argumentsAreRequired() {
            assertThat(errors("new Exception")).containsExactly(ErrorCode.E0100);
        }
    }

    @Nested
    class Errors {

        @ParameterizedTest
        @CsvSource(delimiterString = "=>", textBlock = """
            a +                    => (+ a <error>)
            f(a,                   => (call f a)
            [1, 2                  => [1 2]
            a.                     => (. a )
            (                      => (() <error>)
            """)
        void incompleteExpressionHasErrorNodes(String source, String parsed) {
            assertThat(Sexpr.of(parseResult(source).root())).isEqualTo(parsed);
            assertThat(parseResult(source).diagnostics()).isNotEmpty();
        }

        @Test
        void unsignedRightShift() {
            assertThat(parse("a >>> b")).isEqualTo("(>>> a b)");
        }

        @Test
        void separatedGreaterThanSignsAreNotAShift() {
            assertThat(errors("a > > b")).containsExactly(ErrorCode.E0100);
        }
    }

    /**
     * Random operator expressions, printed with the fewest parentheses that
     * the precedence table needs, must parse back to the same tree.
     */
    @Nested
    class RandomExpressions {

        record Op(String text, int level, boolean nonAssociative) {}

        static final List<Op> BINARY = List.of(
            new Op("?:", 1, false), new Op("||", 2, false), new Op("&&", 3, false),
            new Op("|", 4, false), new Op("^", 5, false), new Op("&", 6, false),
            new Op("=~", 7, true), new Op("==~", 7, true),
            new Op("==", 8, true), new Op("!=", 8, true), new Op("<=>", 8, true),
            new Op("<", 9, true), new Op(">=", 9, true), new Op("in", 9, true), new Op("!in", 9, true),
            new Op("..", 11, true), new Op("..<", 11, true), new Op("<<", 11, false), new Op(">>", 11, false), new Op(">>>", 11, false),
            new Op("+", 12, false), new Op("-", 12, false),
            new Op("*", 13, false), new Op("/", 13, false), new Op("%", 13, false),
            new Op("**", 15, false));

        static final int PREFIX_LOOSE = 14;
        static final int PREFIX_TIGHT = 16;
        static final int ATOM = 17;

        /**
         * An expression as source text and as the expected S-expression, with
         * its level ({@link #ATOM} for an atom) and its operator.
         */
        record Gen(String source, String sexpr, int level, String op) {}

        static Gen generate(Random random, int depth) {
            var choice = depth == 0 ? 0 : random.nextInt(10);
            if (choice < 2) {
                var name = String.valueOf((char) ('a' + random.nextInt(5)));
                return new Gen(name, name, ATOM, null);
            }
            if (choice < 3) {
                // `!` and `~` take a postfix operand, `-` and `+` a power expression
                var op = "!~-+".charAt(random.nextInt(4));
                var level = op == '!' || op == '~' ? PREFIX_TIGHT : PREFIX_LOOSE;
                var operand = operand(generate(random, depth - 1), level, level == PREFIX_LOOSE);
                return new Gen(op + operand.source(), "(" + op + " " + operand.sexpr() + ")", level, null);
            }
            if (choice < 4) {
                var cond = operand(generate(random, depth - 1), 1, false);
                var then = generate(random, depth - 1);
                var orElse = operand(generate(random, depth - 1), 1, true);
                return new Gen(cond.source() + " ? " + then.source() + " : " + orElse.source(),
                    "(? " + cond.sexpr() + " " + then.sexpr() + " " + orElse.sexpr() + ")", 1, "?");
            }
            var op = BINARY.get(random.nextInt(BINARY.size()));
            var rightAssoc = op.level() == 1;
            var left = generate(random, depth - 1);
            // a range cannot be next to a shift or another range
            var leftAllowed = rightAssoc ? false : !op.nonAssociative() && !(op.level() == 11 && left.op() != null && left.op().startsWith(".."));
            left = operand(left, op.level(), leftAllowed);
            var right = operand(generate(random, depth - 1), op.level(), rightAssoc);
            return new Gen(left.source() + " " + op.text() + " " + right.source(),
                "(" + op.text() + " " + left.sexpr() + " " + right.sexpr() + ")", op.level(), op.text());
        }

        /**
         * Parenthesize an operand if it binds less tightly than its parent
         * allows.
         */
        static Gen operand(Gen e, int level, boolean sameLevelAllowed) {
            if (e.level() > level || (e.level() == level && sameLevelAllowed))
                return e;
            return new Gen("(" + e.source() + ")", "(() " + e.sexpr() + ")", ATOM, null);
        }

        @ParameterizedTest(name = "seed {0}")
        @ValueSource(longs = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10})
        void parseAsThePrecedenceTableSays(long seed) {
            var random = new Random(seed);
            for (int i = 0; i < 200; i++) {
                var gen = generate(random, 4);
                assertThat(parse(gen.source())).as(gen.source()).isEqualTo(gen.sexpr());
            }
        }
    }
}
