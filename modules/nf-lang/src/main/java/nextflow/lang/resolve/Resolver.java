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

import java.util.ArrayList;
import java.util.IdentityHashMap;
import java.util.List;
import java.util.Map;
import java.util.function.Predicate;

import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Section;
import nextflow.lang.ast.TypeRef;
import nextflow.lang.types.PropertyDecl;
import nextflow.lang.types.Stdlib;
import nextflow.lang.types.Type;
import nextflow.lang.types.TypeDecl;

/**
 * Name resolution across the modules of a program: what each module
 * exports, and the resolver of each module.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class Resolver {

    private final Stdlib stdlib;

    private final ModuleGraph graph;

    private final Predicate<String> libClasses;

    private final Predicate<String> runtimeClasses;

    private final PluginFunctions plugins;

    private final Map<Module,Exports> exports = new IdentityHashMap<>();

    private final Map<Module,ScriptResolver> resolvers = new IdentityHashMap<>();

    public Resolver(Stdlib stdlib, ModuleGraph graph, LibIndex lib) {
        this(stdlib, graph, lib::mayDeclareSimple, null);
    }

    /**
     * @param stdlib
     * @param graph
     * @param libClasses whether a simple name that is not otherwise defined
     *     is a class of {@code lib/}
     * @param runtimeClasses whether a qualified name that is not in the JDK is
     *     a class of the runtime, or null if the runtime classes are not known
     */
    public Resolver(Stdlib stdlib, ModuleGraph graph, Predicate<String> libClasses, Predicate<String> runtimeClasses) {
        this(stdlib, graph, libClasses, runtimeClasses, PluginFunctions.NONE);
    }

    /**
     * @param stdlib
     * @param graph
     * @param libClasses
     * @param runtimeClasses
     * @param plugins the functions of the plugins that scripts include
     */
    public Resolver(Stdlib stdlib, ModuleGraph graph, Predicate<String> libClasses, Predicate<String> runtimeClasses, PluginFunctions plugins) {
        this.stdlib = stdlib;
        this.graph = graph;
        this.libClasses = libClasses;
        this.runtimeClasses = runtimeClasses;
        this.plugins = plugins;
    }

    public Stdlib stdlib() {
        return stdlib;
    }

    public ModuleGraph graph() {
        return graph;
    }

    boolean isLibClass(String name) {
        return libClasses.test(name);
    }

    Predicate<String> runtimeClasses() {
        return runtimeClasses;
    }

    PluginFunctions plugins() {
        return plugins;
    }

    /**
     * The resolver of a module, created on first use.
     *
     * @param module
     */
    public ScriptResolver resolver(Module module) {
        return resolvers.computeIfAbsent(module, m -> new ScriptResolver(this, m));
    }

    /**
     * The declarations of a module, created on first use.
     *
     * @param module a well-formed module
     */
    public Exports exports(Module module) {
        return exports.computeIfAbsent(module, m -> new Exports(m));
    }

    /**
     * The resolved type of a type annotation of a module, or
     * {@link Type#UNKNOWN} if it is not resolved.
     *
     * @param module
     * @param type
     */
    Type typeOf(Module module, TypeRef type) {
        if( type == null )
            return Type.UNKNOWN;
        var resolver = resolvers.get(module);
        var result = resolver != null ? resolver.typeRefs().get(type) : null;
        return result != null ? result : Type.UNKNOWN;
    }

    /**
     * The declarations of a module that can be included.
     */
    public final class Exports {

        private final Module module;

        /** The processes, workflows, agents and functions, in declaration order. */
        private final List<Symbol.TopLevel> methods = new ArrayList<>();

        /** The records and enums, in declaration order. */
        private final List<Symbol.TopLevel> types = new ArrayList<>();

        /** The entry workflow, or null. */
        private final Decl entry;

        private final Decl.Params params;

        /** Whether static typing is enabled at each process. */
        private final Map<Decl.Process,Boolean> typedProcesses = new IdentityHashMap<>();

        private final Map<Decl,Symbol.TopLevel> symbols = new IdentityHashMap<>();

        Exports(Module module) {
            this.module = module;
            Decl entry = null;
            Decl snippet = null;
            Decl.Params params = null;
            var workflows = new ArrayList<Symbol.TopLevel>();
            var processes = new ArrayList<Symbol.TopLevel>();
            var agents = new ArrayList<Symbol.TopLevel>();
            var functions = new ArrayList<Symbol.TopLevel>();
            var typing = false;
            for( var decl : module.root().decls() ) {
                // TODO(java21): pattern switch
                if( decl instanceof Decl.FeatureFlag d ) {
                    if( "nextflow.enable.types".equals(d.name().text()) && d.value() instanceof Expr.BoolLit b && b.value() )
                        typing = true;
                }
                else if( decl instanceof Decl.Workflow d )
                    workflows.add(topLevel(d.name().text(), d, null));
                else if( decl instanceof Decl.UnnamedWorkflow d )
                    entry = d;
                else if( decl instanceof Decl.Snippet d )
                    snippet = d;
                else if( decl instanceof Decl.Process d ) {
                    // a process without a body has no name
                    processes.add(topLevel(d.body() != null ? d.name().text() : "", d, null));
                    typedProcesses.put(d, typing);
                }
                else if( decl instanceof Decl.Agent d )
                    agents.add(topLevel(d.prompt() != null ? d.name().text() : "", d, null));
                else if( decl instanceof Decl.Function d )
                    functions.add(topLevel(d.name().text(), d, null));
                else if( decl instanceof Decl.RecordType d )
                    types.add(topLevel(d.name().text(), d, recordType(d)));
                else if( decl instanceof Decl.EnumType d )
                    types.add(topLevel(d.name().text(), d, enumType(d)));
                else if( decl instanceof Decl.Params d )
                    params = d;
            }
            // the statements of a script without an entry workflow are its entry workflow
            this.entry = entry != null ? entry : snippet;
            this.params = params;
            methods.addAll(workflows);
            methods.addAll(processes);
            methods.addAll(agents);
            methods.addAll(functions);
        }

        private Symbol.TopLevel topLevel(String name, Decl decl, TypeDecl type) {
            var result = new Symbol.TopLevel(name, module, decl, type);
            symbols.put(decl, result);
            return result;
        }

        private TypeDecl recordType(Decl.RecordType d) {
            return TypeDecl.ofSource(d.name().text(), TypeDecl.Kind.RECORD, d, null, decl -> {
                var properties = new ArrayList<PropertyDecl>();
                for( var field : d.fields() )
                    properties.add(new PropertyDecl(decl, field.name().text(), typeOf(module, field.type()), null, false));
                return new TypeDecl.Members(List.of(), List.of(), properties, List.of(), null);
            });
        }

        private TypeDecl enumType(Decl.EnumType d) {
            return TypeDecl.ofSource(d.name().text(), TypeDecl.Kind.ENUM, d, null, decl -> {
                var properties = new ArrayList<PropertyDecl>();
                for( var constant : d.constants() )
                    properties.add(new PropertyDecl(decl, constant.name().text(), decl.asType(), null, false));
                // an enum type inherits the methods of java.lang.Enum (e.g. `name()`)
                var supertypes = List.<Type>of(stdlib.decl(Enum.class).asType());
                return new TypeDecl.Members(supertypes, List.of(), properties, List.of(), null);
            });
        }

        public Module module() {
            return module;
        }

        public List<Symbol.TopLevel> methods() {
            return methods;
        }

        public List<Symbol.TopLevel> types() {
            return types;
        }

        /** The symbol of a declaration of this module, or null. */
        public Symbol.TopLevel symbol(Decl decl) {
            return symbols.get(decl);
        }

        /** Whether static typing is enabled at a process of this module. */
        public boolean isTyped(Decl.Process process) {
            return typedProcesses.getOrDefault(process, false);
        }

        /**
         * The definition that an include of this module refers to by name, or
         * null. An entire pipeline can be included: {@code workflow} is the entry
         * workflow, and {@code params} the params block, unless the module
         * defines something with that name.
         *
         * @param name the included name
         * @param alias the name in the including script
         */
        public Symbol lookup(String name, String alias) {
            for( var symbol : methods ) {
                if( symbol.isWorkflow() && symbol.name().equals(name) )
                    return symbol;
            }
            if( "workflow".equals(name) && entry != null )
                return new Symbol.PipelinePart(alias != null ? alias : name, module, entry, null);
            for( var symbol : methods ) {
                if( !symbol.isWorkflow() && symbol.name().equals(name) )
                    return symbol;
            }
            for( var symbol : types ) {
                if( symbol.name().equals(name) )
                    return symbol;
            }
            if( "params".equals(name) && params != null )
                return paramsPart(alias != null ? alias : name);
            return null;
        }

        /**
         * The params block of an included pipeline, as a record type named
         * by the include.
         */
        private Symbol.PipelinePart paramsPart(String name) {
            var type = TypeDecl.ofSource(name, TypeDecl.Kind.RECORD, params, null, decl -> {
                var properties = new ArrayList<PropertyDecl>();
                // the params of an included pipeline are partial, so each is nullable
                for( var param : params.params() )
                    properties.add(new PropertyDecl(decl, param.name().text(), typeOf(module, param.type()).withNullable(true), null, false));
                return new TypeDecl.Members(List.of(), List.of(), properties, List.of(), null);
            });
            return new Symbol.PipelinePart(name, module, params, type);
        }

        /**
         * The number of inputs of a process, workflow or agent, which is the
         * number of arguments that a call must have.
         *
         * @param decl
         */
        public int inputCount(Decl decl) {
            // TODO(java21): pattern switch
            if( decl instanceof Decl.Process d ) {
                if( d.body() == null )
                    return 0;
                if( isTyped(d) )
                    return d.input() instanceof Section.Input s ? s.inputs().size() : 0;
                return d.input() instanceof Section.LegacyInput s ? s.inputs().size() : 0;
            }
            if( decl instanceof Decl.Workflow d )
                return d.take() != null ? d.take().params().size() : 0;
            if( decl instanceof Decl.Agent d )
                return d.prompt() != null && d.input() != null ? d.input().inputs().size() : 0;
            return 0;
        }
    }
}
