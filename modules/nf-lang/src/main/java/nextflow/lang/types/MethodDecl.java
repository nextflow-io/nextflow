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
import java.util.stream.Collectors;

/**
 * A method of a type, namespace or DSL scope: a function, an operator, or a
 * directive. The types of the params and the result are in terms of the type
 * parameters of the owner and the method; see
 * {@link Types#instantiate(Type, MethodDecl)}.
 *
 * @param owner the declaration that declares the method
 * @param name
 * @param typeParams the type parameters of the method (e.g. {@code R} in {@code <R> map(...)})
 * @param params
 * @param returnType the result type, {@link Type#VOID} if none
 * @param description the {@code @Description}, or null
 * @param operator true for a dataflow operator ({@code @Operator})
 * @param deprecated
 * @param isStatic
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public record MethodDecl(
    TypeDecl owner,
    String name,
    List<Type.TypeVar> typeParams,
    List<ParamDecl> params,
    Type returnType,
    String description,
    boolean operator,
    boolean deprecated,
    boolean isStatic
) {
    public MethodDecl {
        typeParams = List.copyOf(typeParams);
        params = List.copyOf(params);
    }

    /** True if the last param is a vararg. */
    public boolean isVarargs() {
        return !params.isEmpty() && params.get(params.size() - 1).vararg();
    }

    /** The number of params without a default value. */
    public int requiredParamCount() {
        return (int) params.stream().filter(p -> !p.optional()).count();
    }

    /**
     * True if this method has the same name and erased param types as
     * another, so that this method hides the other in a subtype.
     *
     * @param other
     */
    public boolean overrides(MethodDecl other) {
        if( !name.equals(other.name) || params.size() != other.params.size() )
            return false;
        for( int i = 0; i < params.size(); i++ ) {
            var a = params.get(i);
            var b = other.params.get(i);
            if( a.vararg() != b.vararg() || !Types.erasure(a.type()).equals(Types.erasure(b.type())) )
                return false;
        }
        return true;
    }

    /** {@code name(a: A, b: B) -> R}, for debugging. */
    @Override
    public String toString() {
        var ps = params.stream().map(ParamDecl::toString).collect(Collectors.joining(", ", "(", ")"));
        return owner.name() + "." + name + ps + " -> " + returnType.display();
    }
}
