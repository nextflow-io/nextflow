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

import java.util.HashMap;
import java.util.List;
import java.util.Map;

import nextflow.lang.types.MethodDecl;
import nextflow.lang.types.TypeDecl;

/**
 * A lexical scope: the variables declared in it, and the DSL scope (if any)
 * whose constants and functions it adds, such as {@code ProcessDsl} for a
 * process body.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
final class Scope {

    final Scope parent;

    /** The DSL scope, or null. */
    final TypeDecl dsl;

    /**
     * Methods added to the DSL scope itself (its first level): the operators
     * of an untyped workflow.
     */
    final List<MethodDecl> extraMethods;

    final Map<String,Symbol.Local> variables = new HashMap<>();

    Scope(Scope parent, TypeDecl dsl, List<MethodDecl> extraMethods) {
        this.parent = parent;
        this.dsl = dsl;
        this.extraMethods = extraMethods;
    }

    Scope(Scope parent, TypeDecl dsl) {
        this(parent, dsl, List.of());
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
