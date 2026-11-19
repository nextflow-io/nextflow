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

import java.util.List;

import nextflow.lang.ast.NodeMap;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.resolve.Symbol;

/**
 * The types of one module, inferred by the type checker.
 *
 * <p>The tables are shared with the checker: {@link TypeChecker#typeOf}
 * adds the type of an expression that was not computed during the check, so
 * they are not safe to read while another thread calls it.
 *
 * @param types the type of each expression whose type was computed, of each
 *     binder whose type was inferred from its value (a {@code Param} of a
 *     variable declaration, the target {@code Expr.Ident} of an implicit
 *     declaration, an untyped closure param), and of each untyped named
 *     output ({@code Param})
 * @param targets the method that each call, directive or operator call
 *     resolved to, with its type parameters bound by the call (a script
 *     function is a method of {@link TypeDecl.Kind#SCRIPT})
 * @param properties the property that each property access resolved to
 * @param callees the script function (the overload) that each call to a
 *     script function resolved to
 * @param returnTypes the inferred return type of each untyped function
 *     ({@code Decl.Function}), and the inferred (or else expected) return type
 *     of each closure passed to a function param
 * @param namedParams the named param that each named argument ({@code Expr.NamedArg})
 *     resolved to
 * @param diagnostics in the order of the checks
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public record Typing(
    NodeMap<Type> types,
    NodeMap<MethodDecl> targets,
    NodeMap<PropertyDecl> properties,
    NodeMap<Symbol.TopLevel> callees,
    NodeMap<Type> returnTypes,
    NodeMap<ParamDecl.NamedParam> namedParams,
    List<Diagnostic> diagnostics
) {
    public Typing {
        diagnostics = List.copyOf(diagnostics);
    }
}
