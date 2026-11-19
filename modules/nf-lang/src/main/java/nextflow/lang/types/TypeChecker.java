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
package nextflow.lang.types;

import java.util.IdentityHashMap;
import java.util.Map;

import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.TypeRef;
import nextflow.lang.resolve.Module;
import nextflow.lang.resolve.Resolver;
import nextflow.lang.resolve.Symbol;

/**
 * The type checker of a program: checks typed modules, which must be
 * checked after the modules they include, since a module reads the inferred
 * types of the definitions that it includes (e.g. the outputs of a process).
 *
 * <p>The definitions of a module that is not checked (an untyped module, or
 * one with errors) have the types that can be computed without checking it,
 * as before.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class TypeChecker {

    private final Stdlib stdlib;
    private final Resolver resolver;
    private final Map<Module,ModuleChecker> checkers = new IdentityHashMap<>();
    private final Map<Module,Typing> typings = new IdentityHashMap<>();
    private final Map<Module,TypeDecl> scriptDecls = new IdentityHashMap<>();
    private final Map<Module,Type> declaredParams = new IdentityHashMap<>();
    private boolean frozen;

    /**
     * @param resolver the name resolution of the program, which must be finished
     */
    public TypeChecker(Resolver resolver) {
        this.stdlib = resolver.stdlib();
        this.resolver = resolver;
    }

    Stdlib stdlib() {
        return stdlib;
    }

    Resolver resolver() {
        return resolver;
    }

    /**
     * Declare the type of {@code params} in the entry workflow of a module
     * without a params block, before the module is checked.
     *
     * @param module
     * @param type
     */
    public void declareParams(Module module, Type type) {
        declaredParams.put(module, type);
    }

    /** The declared type of {@code params} of a module without a params block, or null. */
    Type declaredParams(Module module) {
        return declaredParams.get(module);
    }

    /**
     * Check the types of a well-formed module, after the modules it
     * includes.
     *
     * @param module
     */
    public Typing check(Module module) {
        var result = typings.get(module);
        if( result == null ) {
            result = checkerOf(module).check();
            typings.put(module, result);
        }
        return result;
    }

    /**
     * The types of a module that was checked, or null.
     *
     * @param module
     */
    public Typing typing(Module module) {
        return typings.get(module);
    }

    /**
     * The type of an expression of a module, computed if it was not computed
     * when the module was checked (e.g. a name, whose type is the type of its
     * variable).
     *
     * @param module a module that was checked
     * @param expr
     */
    public Type typeOf(Module module, Expr expr) {
        return checkerOf(module).typeOf(expr);
    }

    /**
     * The type of a local variable or param of a module: its inferred type,
     * or else its declared type.
     *
     * @param module
     * @param local
     */
    public Type typeOf(Module module, Symbol.Local local) {
        return checkerOf(module).typeOf(local);
    }

    /**
     * The method that a call ({@code Expr.Call}, {@code Expr.Invoke}) or
     * directive of a module resolves to, computed if it was not computed when
     * the module was checked, or null.
     *
     * @param module
     * @param node
     */
    public MethodDecl methodTarget(Module module, Node node) {
        return checkerOf(module).methodTarget(node);
    }

    /**
     * The property that a property access of a module resolves to, computed
     * if it was not computed when the module was checked, or null.
     *
     * @param module
     * @param node
     */
    public PropertyDecl propertyTarget(Module module, Expr.Property node) {
        return checkerOf(module).propertyTarget(node);
    }

    /**
     * The named param that a named argument of a module resolves to,
     * computed if it was not computed when the module was checked, or null.
     *
     * @param module
     * @param node
     */
    public ParamDecl.NamedParam namedParam(Module module, Expr.NamedArg node) {
        return checkerOf(module).namedParam(node);
    }

    /**
     * End the analysis: the results of on-demand queries from now on are
     * kept apart from the {@link Typing} of each module, which no longer
     * changes.
     */
    public void freeze() {
        frozen = true;
        for( var c : checkers.values() )
            c.freeze();
    }

    ModuleChecker checkerOf(Module module) {
        return checkers.computeIfAbsent(module, m -> {
            var result = new ModuleChecker(this, m, resolver.resolver(m).resolution());
            if( frozen )
                result.freeze();
            return result;
        });
    }

    /** The owner of the functions of a module. */
    TypeDecl scriptDecl(Module module) {
        return scriptDecls.computeIfAbsent(module, m -> TypeDecl.ofScript(m.path().toString()));
    }

    /**
     * The resolved type of a type annotation of a module, or the unknown
     * type.
     *
     * @param module
     * @param type
     */
    Type typeRef(Module module, TypeRef type) {
        if( type == null )
            return Type.UNKNOWN;
        var resolution = resolver.resolver(module).resolution();
        var result = resolution != null ? resolution.typeRefs().get(type) : null;
        return result != null ? result : Type.UNKNOWN;
    }
}
