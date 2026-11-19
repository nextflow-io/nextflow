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
import java.util.Map;

import nextflow.lang.ast.Node;
import nextflow.lang.ast.NodeMap;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.types.Type;
import nextflow.lang.types.TypeDecl;

/**
 * The names of one module, resolved.
 *
 * @param refs the symbol that each reference means: each {@code Expr.Ident}
 *     (including an implicit {@code it}), the callee of each {@code Expr.Call}
 *     on a plain name, a {@code Expr.Property} that names a class or an enum
 *     constant, each {@code Directive} and each {@code Decl.IncludeName}
 * @param decls the symbol that each binder declares: each {@code Param},
 *     top-level {@code Decl}, {@code Decl.EnumConstant} and
 *     {@code Decl.IncludeName}, the {@code Stmt.Assign} and target
 *     {@code Expr.Ident} of an implicit declaration, and the {@code Expr.Closure}
 *     of an implicit {@code it}
 * @param typeRefs the resolved type of each {@code TypeRef} that names a type
 * @param typeDecls the declaration of the class that each {@code TypeRef}
 *     names, as written: e.g. {@code Long} for {@code Long}, whose type in
 *     {@code typeRefs} is the standard type {@code Integer}
 * @param topLevel the declarations of the module by name (functions may be
 *     overloaded), and its includes
 * @param scopes the scope that each node opens: the root ({@code ScriptFile}
 *     or {@code ConfigFile}), a definition ({@code Decl}), a {@code Block}
 *     with a scope of its own, an {@code Expr.Closure} (its params), a
 *     {@code Stmt.Catch}, and the parts of a definition with a DSL scope of
 *     their own (a {@code Directive}, the stage, input, output and topic
 *     sections, a config setting whose value is a closure, a config
 *     {@code plugins} block); see {@link #scopeAt}
 * @param diagnostics in the order of the checks, see {@code ScriptAnalysis}
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public record Resolution(
    NodeMap<Symbol> refs,
    NodeMap<Symbol> decls,
    NodeMap<Type> typeRefs,
    NodeMap<TypeDecl> typeDecls,
    Map<String,List<Symbol>> topLevel,
    NodeMap<Scope> scopes,
    List<Diagnostic> diagnostics
) {
    public Resolution {
        topLevel = Map.copyOf(topLevel);
        diagnostics = List.copyOf(diagnostics);
    }

    /**
     * The innermost scope that contains a node: the scope that the node or
     * its nearest ancestor opens.
     *
     * @param parents the parent of each node of the file, see
     *     {@link nextflow.lang.ast.Nodes#parents}
     * @param node
     */
    public Scope scopeAt(NodeMap<Node> parents, Node node) {
        for( var n = node; n != null; n = parents.get(n) ) {
            var scope = scopes.get(n);
            if( scope != null )
                return scope;
        }
        return null;
    }
}
