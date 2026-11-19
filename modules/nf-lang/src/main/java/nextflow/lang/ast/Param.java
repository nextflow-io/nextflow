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
package nextflow.lang.ast;

import nextflow.lang.source.Span;

/**
 * A declared name with an optional type and value: a parameter, take input,
 * named emit or process output, record field, or local variable. Each of {@code type} and
 * {@code value} is null if absent.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public record Param(int id, Span span, Name name, TypeRef type, Expr value) implements Node, Section.InputDecl {

    /**
     * True for a Groovy-style type written before the name, as in the closure
     * param {@code String s} or the declaration {@code String s = v}, which
     * Nextflow treats as no type.
     */
    public boolean legacyType() {
        return type != null && type.span().start() < name.span().start();
    }
}
