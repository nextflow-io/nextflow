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

import java.util.List;
import nextflow.lang.source.Span;

/**
 * A statement of a config file.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public sealed interface ConfigStmt extends Node {

    /** {@code includeConfig path} */
    record Include(int id, Span span, Expr path) implements ConfigStmt {}

    /** {@code a.b.c = value} */
    record Assign(int id, Span span, List<Name> path, Expr value) implements ConfigStmt {
        public Assign { path = List.copyOf(path); }
    }

    /** {@code name { body }} */
    record Scope(int id, Span span, Name name, List<ConfigStmt> body) implements ConfigStmt {
        public Scope { body = List.copyOf(body); }
    }

    /** {@code plugins { id 'nf-schema@2.5.1' }}: a block of commands. */
    record Plugins(int id, Span span, Name name, List<Directive> body) implements ConfigStmt {
        public Plugins { body = List.copyOf(body); }
    }

    /**
     * {@code withName: pattern { body }} or {@code withLabel: name { body }}.
     * The kind is any name, as in Nextflow's config grammar, so that
     * {@code withlabel:} is a selector too.
     */
    record Selector(int id, Span span, Name kind, Name pattern, List<ConfigStmt> body) implements ConfigStmt {
        public Selector { body = List.copyOf(body); }
    }

    record Error(int id, Span span) implements ConfigStmt {}
}
