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
 * A directive of a process or agent, or a plugin of a config file. {@code cpus 4} and {@code cpus(4)} are the same node.
 * In {@code foo(x) { ... }} the trailing closure is the last argument.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public record Directive(int id, Span span, Name name, List<Arg> args) implements Node {
    public Directive { args = List.copyOf(args); }

    /**
     * This directive as a call, {@code name(args)}, with the same id, so that
     * both have the same entries in the side tables.
     */
    public Expr.Call asCall() {
        return new Expr.Call(id, span, null, Expr.Access.DOT, name, args, null);
    }
}
