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
 * A name written in the source, such as a declared name, a member name, or a
 * named argument. Not a node: semantic info about a name is keyed by the node
 * that contains it. A name missing because of a syntax error has empty text.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public record Name(Span span, String text) {

    /** A name that is missing at an offset, because of a syntax error. */
    public static Name missing(int offset) {
        return new Name(Span.at(offset), "");
    }

    public boolean isMissing() {
        return text.isEmpty();
    }
}
