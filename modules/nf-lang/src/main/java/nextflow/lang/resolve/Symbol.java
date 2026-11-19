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
package nextflow.lang.resolve;

import java.util.List;

import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Node;
import nextflow.lang.types.MethodDecl;
import nextflow.lang.types.PropertyDecl;
import nextflow.lang.types.TypeDecl;

/**
 * What a name refers to.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public sealed interface Symbol {

    String name();

    enum LocalKind {
        VARIABLE, PARAM, CLOSURE_PARAM, IMPLICIT_IT, TAKE, INPUT, CATCH_PARAM;

        /** True for a parameter, as opposed to a variable declared in a body. */
        public boolean isParameter() {
            return this != VARIABLE && this != IMPLICIT_IT;
        }
    }

    /**
     * A local variable or parameter. The binder is the node that declares
     * it: a {@link nextflow.lang.ast.Param}, the {@link nextflow.lang.ast.Expr.Ident}
     * of an implicit declaration ({@code x = 1} in a workflow or process,
     * the input of an untyped process, the target of {@code set}), or
     * the {@link nextflow.lang.ast.Expr.Closure} of an implicit {@code it}.
     * Compared by identity.
     */
    final class Local implements Symbol {
        private final String name;
        private final LocalKind kind;
        private final Node binder;

        public Local(String name, LocalKind kind, Node binder) {
            this.name = name;
            this.kind = kind;
            this.binder = binder;
        }

        @Override
        public String name() {
            return name;
        }

        public LocalKind kind() {
            return kind;
        }

        public Node binder() {
            return binder;
        }

        @Override
        public String toString() {
            return "Local[" + kind + " " + name + "]";
        }
    }

    /**
     * A declaration of a script: a function, process, workflow, agent, record
     * or enum. A record or enum also has its type.
     */
    record TopLevel(String name, Module module, Decl decl, TypeDecl type) implements Symbol {

        public boolean isProcess() {
            return decl instanceof Decl.Process;
        }

        public boolean isWorkflow() {
            return decl instanceof Decl.Workflow;
        }

        public boolean isAgent() {
            return decl instanceof Decl.Agent;
        }

        public boolean isFunction() {
            return decl instanceof Decl.Function;
        }

        public boolean isType() {
            return type != null;
        }

        @Override
        public String toString() {
            return "TopLevel[" + name + " in " + module + "]";
        }
    }

    /**
     * A part of an included pipeline: its entry workflow (a
     * {@link Decl.UnnamedWorkflow} or {@link Decl.Snippet}), or its
     * {@link Decl.Params} block, which is also a record type.
     */
    record PipelinePart(String name, Module module, Decl decl, TypeDecl type) implements Symbol {

        public boolean isWorkflow() {
            return !(decl instanceof Decl.Params);
        }

        @Override
        public String toString() {
            return "PipelinePart[" + name + " in " + module + "]";
        }
    }

    /** A constant of an enum type declared in a script. */
    record EnumConstant(String name, TopLevel owner, Decl.EnumConstant node) implements Symbol {}

    /**
     * A name of the standard library: a constant or namespace (property),
     * the overloads of a function, operator or directive (methods), or a
     * type. A function included from a plugin is a built-in function, if
     * its overloads are known (see {@link PluginFunctions}).
     */
    record Builtin(String name, PropertyDecl property, List<MethodDecl> methods, TypeDecl type) implements Symbol {

        public Builtin {
            methods = methods != null ? List.copyOf(methods) : List.of();
        }

        public static Builtin property(PropertyDecl property) {
            return new Builtin(property.name(), property, null, null);
        }

        public static Builtin methods(String name, List<MethodDecl> methods) {
            return new Builtin(name, null, methods, null);
        }

        public static Builtin type(TypeDecl type) {
            return new Builtin(type.name(), null, null, type);
        }

        /** True for a dataflow operator, such as {@code map} in an untyped workflow. */
        public boolean isOperator() {
            return methods.size() == 1 && methods.get(0).operator();
        }

        public boolean isConstant() {
            return property != null;
        }
    }

    /**
     * A name whose meaning is not known: a function included from a plugin
     * whose overloads are not known (see {@link PluginFunctions}).
     */
    record Unknown(String name) implements Symbol {}
}
