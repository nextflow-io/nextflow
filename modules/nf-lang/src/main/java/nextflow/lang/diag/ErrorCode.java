/*
 * Copyright 2026, Seqera Labs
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
 * never reused. Codes starting with {@code W} are warnings.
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
    E0009("unsupported operator"),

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
    E0111("section label not on its own line"),
    E0112("interpolated string where a plain string is required"),
    E0113("invalid feature flag"),
    E0114("reserved name"),
    E0115("duplicate named argument"),
    E0116("legacy syntax in a typed script"),
    E0117("typed syntax in an untyped script"),
    W0100("deprecated syntax"),

    // structural errors
    E0406("agent with several outputs"),
    W0400("process with several outputs");

    private final String description;

    ErrorCode(String description) {
        this.description = description;
    }

    public Severity severity() {
        return name().charAt(0) == 'W' ? Severity.WARNING : Severity.ERROR;
    }

    /** A one-line description of what the code means. */
    public String description() {
        return description;
    }
}
