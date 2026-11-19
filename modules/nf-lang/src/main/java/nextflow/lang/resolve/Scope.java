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

import java.util.Collection;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import nextflow.lang.types.MethodDecl;
import nextflow.lang.types.TypeDecl;

/**
 * A lexical scope: the variables declared in it, and the DSL scope (if any)
 * whose constants and functions it adds, such as {@code ProcessDsl} for a
 * process body.
 *
 * <p>The scopes of a file are kept in its {@link Resolution} as a read-only
 * view, e.g. for completion. The variables of a scope are all those declared
 * in it, also after a given position. The script declarations and includes
 * that the root scope of a script adds are in {@link Resolution#topLevel()}.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class Scope {

    final Scope parent;

    /** The DSL scope, or null. */
    final TypeDecl dsl;

    /**
     * Methods added to the DSL scope itself (its first level): the operators
     * of an untyped workflow.
     */
    final List<MethodDecl> extraMethods;

    final Map<String,Symbol.Local> variables = new LinkedHashMap<>();

    Scope(Scope parent, TypeDecl dsl, List<MethodDecl> extraMethods) {
        this.parent = parent;
        this.dsl = dsl;
        this.extraMethods = extraMethods;
    }

    Scope(Scope parent, TypeDecl dsl) {
        this(parent, dsl, List.of());
    }

    /** The enclosing scope, or null for the root scope of the file. */
    public Scope parent() {
        return parent;
    }

    /** The DSL scope, or null. */
    public TypeDecl dsl() {
        return dsl;
    }

    /** The operators of an untyped workflow, which it can call as functions. */
    public List<MethodDecl> extraMethods() {
        return extraMethods;
    }

    /**
     * The variables declared in this scope, in declaration order. The
     * variables of a workflow main body are also in the workflow scope (for
     * the emits), so the same variable can be in a scope and its parent.
     */
    public Collection<Symbol.Local> variables() {
        return Collections.unmodifiableCollection(variables.values());
    }

    boolean isRoot() {
        return parent == null;
    }

    /** True if this scope is the given scope or is nested in it. */
    boolean isWithin(Scope other) {
        for( var scope = this; scope != null; scope = scope.parent ) {
            if( scope == other )
                return true;
        }
        return false;
    }
}
