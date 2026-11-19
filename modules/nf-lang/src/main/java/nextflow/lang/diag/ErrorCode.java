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
package nextflow.lang.diag;

/**
 * The stable codes of all diagnostics. A code never changes meaning and is
 * never reused. Codes starting with {@code W} are warnings, and codes
 * starting with {@code H} are hints, which only an editor shows.
 *
 * @author Ben Sherman <ben.sherman@seqera.io>
 */
public enum ErrorCode {

    // lexical errors
    E0001("unexpected character"),
    E0002("unterminated string"),
    E0003("unterminated block comment"),
    E0004("invalid escape sequence"),
    E0005("bare '$' in a string"),
    E0006("malformed number literal"),
    E0007("integer literal out of range"),
    E0008("float literal out of range"),

    // syntax errors
    E0100("unexpected token"),
    E0101("unclosed delimiter"),
    E0102("opening brace on a new line"),
    E0103("chained non-associative operator"),
    E0104("only a name or member can be called"),
    E0105("invalid map key"),
    E0106("invalid assignment target"),
    E0107("missing type annotation"),
    E0108("unknown section label"),
    E0109("section out of order"),
    E0110("missing required section"),
    E0112("interpolated string where a plain string is required"),
    E0113("invalid feature flag"),
    E0114("reserved name"),
    E0115("duplicate named argument"),
    E0116("legacy syntax in a typed script"),
    E0117("typed syntax in an untyped script"),
    W0100("deprecated syntax"),
    W0101("missing type annotation"),
    W0102("ignored type annotation"),

    // includes and names
    E0200("invalid include source"),
    E0201("include source not found"),
    E0202("included module could not be parsed"),
    E0203("included name not defined"),
    E0204("including a pipeline requires static typing"),
    E0205("included pipeline must enable static typing"),
    E0206("included pipeline must be aliased"),
    E0207("included type cannot be aliased"),
    E0208("name already included"),
    E0210("name already declared"),
    E0211("parameter already declared"),
    E0212("output already declared"),
    E0213("unrecognized feature flag"),
    E0220("name not defined"),
    E0221("variable assigned but not declared"),
    E0222("undeclared variable in a closure"),
    E0223("built-in constant re-assigned"),
    E0224("unrecognized directive"),
    E0225("invalid output directive"),
    E0226("return in a workflow body"),
    E0227("dataflow call outside a workflow"),
    E0228("dataflow call in a closure"),
    E0229("dataflow definition used as a variable"),
    E0230("type used as an assignment target"),
    E0231("abstract type constructed"),
    E0232("agent output without a type"),
    E0233("unsupported agent output type"),
    E0240("incorrect number of call arguments"),
    W0200("unused parameter"),
    W0201("unused variable"),
    W0202("implicit closure parameter"),
    W0203("external variable mutated in an operator closure"),
    W0204("params assigned in a workflow"),
    W0205("deprecated `Channel` namespace"),
    W0206("global directory in a process"),
    H0200("deprecated name"),
    H0201("legacy parameter declaration"),
    H0202("params or args outside the entry workflow"),

    // structural errors
    E0406("agent with several outputs"),
    W0400("process with several outputs");

    private final String description;

    ErrorCode(String description) {
        this.description = description;
    }

    public Severity severity() {
        return switch( name().charAt(0) ) {
            case 'W' -> Severity.WARNING;
            case 'H' -> Severity.HINT;
            default -> Severity.ERROR;
        };
    }

    /** A one-line description of what the code means. */
    public String description() {
        return description;
    }
}
