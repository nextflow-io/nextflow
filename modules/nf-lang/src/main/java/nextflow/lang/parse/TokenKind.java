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

/**
 * The kinds of tokens produced by the {@link Lexer}.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public enum TokenKind {

    EOF("end of file"),
    NL("newline"),
    /** Text the lexer could not tokenize. The lexer has already reported it. */
    ERROR("invalid token"),

    IDENT("identifier"),
    INTEGER("integer"),
    FLOAT("float"),
    /** A string without interpolation, including its quotes or slashes. */
    STRING("string"),

    // An interpolated string is STRING_START { STRING_TEXT | INTERP_PATH | INTERP_START ... INTERP_END } STRING_END.
    /** The opening quote of an interpolated string. */
    STRING_START("string"),
    /** Literal text in an interpolated string, with escapes not yet decoded. */
    STRING_TEXT("string text"),
    /** {@code $name} or {@code $a.b.c} in an interpolated string. */
    INTERP_PATH("'$name'"),
    INTERP_START("'${'"),
    INTERP_END("'}'"),
    /** The closing quote of an interpolated string. */
    STRING_END("end of string"),

    // keywords
    AS("'as'"),
    ASSERT("'assert'"),
    CATCH("'catch'"),
    DEF("'def'"),
    ELSE("'else'"),
    ENUM("'enum'"),
    FALSE("'false'"),
    FROM("'from'"),
    IF("'if'"),
    IN("'in'"),
    INCLUDE("'include'"),
    INSTANCEOF("'instanceof'"),
    NEW("'new'"),
    NULL("'null'"),
    PROCESS("'process'"),
    RETURN("'return'"),
    THROW("'throw'"),
    TRUE("'true'"),
    TRY("'try'"),

    // punctuation
    LPAREN("'('"),
    RPAREN("')'"),
    LBRACKET("'['"),
    RBRACKET("']'"),
    LBRACE("'{'"),
    RBRACE("'}'"),
    COMMA("','"),
    SEMI("';'"),
    COLON("':'"),
    DOT("'.'"),
    SAFE_DOT("'?.'"),
    SPREAD_DOT("'*.'"),
    RANGE("'..'"),
    RANGE_EXCLUSIVE("'..<'"),
    ARROW("'->'"),
    QUESTION("'?'"),
    ELVIS("'?:'"),

    ASSIGN("'='"),
    PLUS_ASSIGN("'+='"),
    MINUS_ASSIGN("'-='"),
    STAR_ASSIGN("'*='"),
    SLASH_ASSIGN("'/='"),
    PERCENT_ASSIGN("'%='"),
    POWER_ASSIGN("'**='"),
    AMP_ASSIGN("'&='"),
    PIPE_ASSIGN("'|='"),
    CARET_ASSIGN("'^='"),
    SHL_ASSIGN("'<<='"),
    ELVIS_ASSIGN("'?='"),

    EQ("'=='"),
    REGEX_FIND("'=~'"),
    REGEX_MATCH("'==~'"),
    NE("'!='"),
    SPACESHIP("'<=>'"),
    LT("'<'"),
    LE("'<='"),
    GT("'>'"),
    GE("'>='"),
    AND("'&&'"),
    OR("'||'"),
    NOT("'!'"),
    /** {@code !in}, only before whitespace or an opening bracket. */
    NOT_IN("'!in'"),
    /** {@code !instanceof}, only before whitespace. */
    NOT_INSTANCEOF("'!instanceof'"),
    /** {@code |}: bitwise or, and the separator of the types of a {@code catch}. */
    PIPE("'|'"),
    AMP("'&'"),
    CARET("'^'"),
    TILDE("'~'"),
    /**
     * {@code <<}. There is no {@code >>} token: the parser reads two adjacent
     * {@code >}, so that {@code List<List<T>>} closes two type arguments.
     */
    SHL("'<<'"),
    PLUS("'+'"),
    MINUS("'-'"),
    STAR("'*'"),
    POWER("'**'"),
    SLASH("'/'"),
    PERCENT("'%'");

    private final String display;

    TokenKind(String display) {
        this.display = display;
    }

    /**
     * How the token is named in diagnostics, e.g. {@code ')'} or
     * {@code identifier}.
     */
    public String display() {
        return display;
    }

    public boolean isKeyword() {
        return compareTo(AS) >= 0 && compareTo(TRY) <= 0;
    }

    /**
     * True for an identifier, or a keyword that Nextflow also accepts as the
     * name of a variable, parameter, or declaration: {@code in}, {@code from},
     * and {@code process}.
     */
    public boolean isName() {
        return this == IDENT || this == IN || this == FROM || this == PROCESS;
    }

    /**
     * True for an identifier, or a keyword that Nextflow also accepts as a
     * member name, named-argument key, or map key: all but {@code assert},
     * {@code catch}, {@code else}, {@code enum}, {@code if}, {@code new},
     * {@code throw}, and {@code try}.
     */
    public boolean isMemberName() {
        return switch (this) {
            case IDENT, AS, DEF, FALSE, FROM, IN, INCLUDE, INSTANCEOF, NULL, PROCESS, RETURN, TRUE -> true;
            default -> false;
        };
    }

    /**
     * True for an identifier, or a keyword that Nextflow also accepts as a
     * config name: {@code enum}, {@code from}, {@code in}, {@code include},
     * and {@code process}.
     */
    public boolean isConfigName() {
        return switch (this) {
            case IDENT, ENUM, FROM, IN, INCLUDE, PROCESS -> true;
            default -> false;
        };
    }
}
