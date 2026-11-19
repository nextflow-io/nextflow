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

import java.util.Collections;
import java.util.IdentityHashMap;
import java.util.Set;
import java.util.function.Function;

import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Nodes;
import nextflow.lang.resolve.ConfigModule;
import nextflow.lang.resolve.Resolution;

/**
 * The types of the expressions of a config file, inferred on demand with
 * the expression rules of the script type checker, e.g. to check the value
 * of a config setting against the type of the config option. The errors of
 * the checker are not reported.
 *
 * <p>Not thread-safe; the types are inferred lazily and cached.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class ConfigTypes {

    private final ModuleChecker checker;

    private final Set<Expr> visited = Collections.newSetFromMap(new IdentityHashMap<>());

    /**
     * @param stdlib
     * @param config
     * @param resolution the resolution of the config file (see
     *     {@link nextflow.lang.resolve.ConfigResolver})
     * @param params the type of each reference to {@code params}, or null
     *     (in the function or as its result) for the default type, e.g.
     *     a {@link Type.RecordType} of the params declared before it; it
     *     is called once per reference, when the type of the reference is
     *     first needed
     */
    public ConfigTypes(Stdlib stdlib, ConfigModule config, Resolution resolution, Function<Expr.Ident,Type> params) {
        this.checker = new ModuleChecker(stdlib, config, resolution, params);
    }

    /**
     * The type of an expression. The expression is visited first, unless
     * an enclosing expression was, so that the types of its operations,
     * calls and closure params are inferred.
     *
     * @param expr
     */
    public Type typeOf(Expr expr) {
        visit(expr);
        return checker.typeOf(expr);
    }

    /**
     * The type of the values that a closure returns (e.g. a dynamic process
     * setting), or the unknown type.
     *
     * @param closure
     */
    public Type returnType(Expr.Closure closure) {
        visit(closure);
        return checker.inferReturnType(closure);
    }

    private void visit(Expr expr) {
        if( visited.contains(expr) )
            return;
        checker.visit(expr);
        Nodes.walk(expr, node -> {
            if( node instanceof Expr e )
                visited.add(e);
            return true;
        });
    }
}
