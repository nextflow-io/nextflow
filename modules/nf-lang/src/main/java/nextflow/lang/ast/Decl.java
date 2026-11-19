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
 * A top-level declaration of a script.
 *
 * @author Ben Sherman <ben.sherman@seqera.io>
 */
public sealed interface Decl extends Node {

    /**
     * {@code nextflow.enable.types = true}. {@code name} is the dotted name as
     * written, without whitespace.
     */
    record FeatureFlag(int id, Span span, Name name, Expr value) implements Decl {}

    /** {@code include { A ; B as C } from './x'} */
    record Include(int id, Span span, List<IncludeName> names, Expr.StrLit source) implements Decl {
        public Include { names = List.copyOf(names); }
    }

    /**
     * {@code B as C} in an include. {@code alias} is null if there is no
     * {@code as}.
     */
    record IncludeName(int id, Span span, Name name, Name alias) implements Node {}

    /**
     * {@code def name(params) -> returnType { body }}, or the Groovy-style
     * {@code [def] ReturnType name(params) { body }} of an untyped script.
     * {@code returnType} is null if omitted.
     */
    record Function(int id, Span span, Name name, List<Param> params, TypeRef returnType, Block body) implements Decl {
        public Function { params = List.copyOf(params); }

        /**
         * True for a Groovy-style return type, written before the name, which
         * Nextflow treats as no return type.
         */
        public boolean legacyReturnType() {
            return returnType != null && returnType.span().start() < name.span().start();
        }
    }

    /**
     * {@code params.a.b = value}: a legacy param of an untyped script.
     * {@code target} is the {@code params.a.b} property chain.
     */
    record LegacyParam(int id, Span span, Expr target, Expr value) implements Decl {}

    /**
     * A code snippet: an untyped script of only statements, which is its
     * entry workflow. It is the only declaration of its script.
     */
    record Snippet(int id, Span span, Block body) implements Decl {}

    /**
     * {@code input}, {@code stage}, {@code output}, {@code topic},
     * {@code when}, and {@code stub} are null if the section is omitted.
     */
    record Process(int id, Span span, Name name, List<Directive> directives, Section.Inputs input, Section.Stage stage,
                   Section.Output output, Section.Topic topic, Section.When when, Section.Body body, Section.Stub stub) implements Decl {
        public Process { directives = List.copyOf(directives); }
    }

    /**
     * {@code agent name { ... }}: directives, typed inputs, one output, and a
     * prompt, which a language model answers (lint-only). {@code input} and
     * {@code output} are null if the section is omitted; {@code prompt} is
     * empty if it is missing (an error).
     */
    record Agent(int id, Span span, Name name, List<Directive> directives, Section.Input input, Section.Output output,
                 Section.Prompt prompt) implements Decl {
        public Agent { directives = List.copyOf(directives); }
    }

    /** {@code take} and {@code emit} are null if the section is omitted. */
    record Workflow(int id, Span span, Name name, Section.Take take, Section.Main main, Section.Emit emit) implements Decl {}

    /**
     * {@code params { name: Type = default }}: the params of the entry
     * workflow. Each is a {@link Param} with a type and an optional value.
     */
    record Params(int id, Span span, List<Param> params) implements Decl {
        public Params { params = List.copyOf(params); }
    }

    /**
     * The unnamed workflow of Nextflow, {@code workflow { main: ... publish: ... }}.
     * {@code publish}, {@code onComplete}, and {@code onError} are null if
     * the section is omitted.
     */
    record UnnamedWorkflow(int id, Span span, Section.Main main, Section.Publish publish, Section.OnComplete onComplete,
                           Section.OnError onError) implements Decl {}

    /** {@code output { name: Type { directives } }}: the workflow outputs. */
    record Output(int id, Span span, List<WorkflowOutput> outputs) implements Decl {
        public Output { outputs = List.copyOf(outputs); }
    }

    /** A workflow output of the output block. {@code type} is null if omitted. */
    record WorkflowOutput(int id, Span span, Name name, TypeRef type, List<OutputDirective> directives) implements Node {
        public WorkflowOutput { directives = List.copyOf(directives); }
    }

    /** A directive of a workflow output: a {@link Directive}, or {@code index { ... }}. */
    sealed interface OutputDirective extends Node permits Directive, OutputIndex {}

    /** {@code index { directives }} in a workflow output. */
    record OutputIndex(int id, Span span, List<Directive> directives) implements OutputDirective {
        public OutputIndex { directives = List.copyOf(directives); }
    }

    /**
     * {@code record Name { fields }}. Each field is a {@link Param} with a type
     * and no value.
     */
    record RecordType(int id, Span span, Name name, List<Param> fields) implements Decl {
        public RecordType { fields = List.copyOf(fields); }
    }

    record EnumType(int id, Span span, Name name, List<EnumConstant> constants) implements Decl {
        public EnumType { constants = List.copyOf(constants); }
    }

    record EnumConstant(int id, Span span, Name name) implements Node {}

    /**
     * A declaration that could not be parsed. The skipped text is
     * {@code source.text(span)}.
     */
    record Error(int id, Span span) implements Decl {}
}
