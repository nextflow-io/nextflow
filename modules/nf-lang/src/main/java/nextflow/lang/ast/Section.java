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
 * A labeled section of a workflow or process body. The span starts at the
 * label, so comments above a label belong to its section.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public sealed interface Section extends Node {

    /**
     * {@code take:} inputs. Each is a {@link Param} with a type and no value.
     */
    record Take(int id, Span span, List<Param> params) implements Section {
        public Take { params = List.copyOf(params); }
    }

    record Main(int id, Span span, Block body) implements Section {}

    /**
     * {@code emit:} either one expression (or bare name), or named outputs.
     */
    sealed interface Emit extends Section {}

    record EmitValue(int id, Span span, Expr value) implements Emit {}

    /**
     * Each output is a {@link Param} with a value and an optional type:
     * {@code name: Type = value}, {@code name = value}, {@code name: Type},
     * or a bare {@code name} among several outputs. Without {@code = value},
     * the value is an {@link Expr.Ident} of the name, with the name's span.
     */
    record EmitNamed(int id, Span span, List<Param> outputs) implements Emit {
        public EmitNamed { outputs = List.copyOf(outputs); }
    }

    /**
     * {@code publish:} of the entry workflow. Each output is a {@link Param}
     * with a value and no type: {@code name = value}.
     */
    record Publish(int id, Span span, List<Param> outputs) implements Section {
        public Publish { outputs = List.copyOf(outputs); }
    }

    /**
     * {@code input:} of a process: typed declarations, or the qualifiers of
     * an untyped process.
     */
    sealed interface Inputs extends Section {}

    /** {@code input:} declarations of a typed process. */
    record Input(int id, Span span, List<InputDecl> inputs) implements Inputs {
        public Input { inputs = List.copyOf(inputs); }
    }

    /**
     * A process input: {@code name: Type}, or {@code record(...)} /
     * {@code tuple(...)}.
     */
    sealed interface InputDecl extends Node permits Param, Destructure {}

    record Destructure(int id, Span span, DestructureKind kind, List<Param> fields) implements InputDecl {
        public Destructure { fields = List.copyOf(fields); }
    }

    enum DestructureKind { RECORD, TUPLE }

    /**
     * {@code stage:} calls of {@code stageAs}, {@code env}, and
     * {@code stdin}, written as commands or calls, before {@code output:}.
     */
    record Stage(int id, Span span, List<Expr.Call> calls) implements Section {
        public Stage { calls = List.copyOf(calls); }
    }

    /**
     * {@code output:} of a process, like {@code emit:}: either one expression
     * (or bare name), or named outputs.
     */
    sealed interface Output extends Section {}

    record OutputValue(int id, Span span, Expr value) implements Output {}

    /** Each output is a {@link Param}, as in {@link EmitNamed}. */
    record OutputNamed(int id, Span span, List<Param> outputs) implements Output {
        public OutputNamed { outputs = List.copyOf(outputs); }
    }

    /**
     * {@code input:} of an untyped process: one qualifier per line, a command
     * such as {@code tuple val(meta), path(reads)} or {@code stdin}, with the
     * qualifier as the directive name and its options as named arguments.
     */
    record LegacyInput(int id, Span span, List<Directive> inputs) implements Inputs {
        public LegacyInput { inputs = List.copyOf(inputs); }
    }

    /**
     * {@code output:} of an untyped process, as {@link LegacyInput}:
     * {@code path '*.txt', emit: txt}.
     */
    record OutputLegacy(int id, Span span, List<Directive> outputs) implements Output {
        public OutputLegacy { outputs = List.copyOf(outputs); }
    }

    /**
     * {@code topic:} statements {@code value >> 'name'}, each a
     * {@code RIGHT_SHIFT} binary expression.
     */
    record Topic(int id, Span span, List<Expr.Binary> topics) implements Section {
        public Topic { topics = List.copyOf(topics); }
    }

    /** {@code when:} the deprecated condition of a process, one expression. */
    record When(int id, Span span, Expr condition) implements Section {}

    /** {@code script:}, {@code exec:}, or the deprecated {@code shell:}. */
    sealed interface Body extends Section {
        Block body();
    }

    record Script(int id, Span span, Block body) implements Body {}

    record Exec(int id, Span span, Block body) implements Body {}

    /**
     * {@code shell:} a script whose {@code !{x}} placeholders are text to
     * the language.
     */
    record Shell(int id, Span span, Block body) implements Body {}

    /** {@code stub:} the script that replaces the body in a stub run. */
    record Stub(int id, Span span, Block body) implements Section {}

    /** {@code onComplete:} of the entry workflow. */
    record OnComplete(int id, Span span, Block body) implements Section {}

    /** {@code onError:} of the entry workflow. */
    record OnError(int id, Span span, Block body) implements Section {}

    /** The {@code prompt:} of an agent: statements whose last value is the prompt. */
    record Prompt(int id, Span span, Block body) implements Section {}
}
