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

/**
 * A parameter of a method.
 *
 * @param name
 * @param type the type of the param, or of each argument of a vararg
 * @param vararg true if the param takes any number of arguments: a trailing array param, as in Groovy ({@code E... values})
 * @param optional true if the param has a default value (only functions declared in scripts)
 * @param namedParams the named arguments accepted by a map param, empty if not declared
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public record ParamDecl(String name, Type type, boolean vararg, boolean optional, List<NamedParam> namedParams) {

    public ParamDecl {
        namedParams = List.copyOf(namedParams);
    }

    public ParamDecl(String name, Type type) {
        this(name, type, false, false, List.of());
    }

    /**
     * A named argument accepted by a map param, declared with
     * {@code @NamedParams}.
     *
     * @param name
     * @param type the type of the argument, {@link Type#UNKNOWN} if not declared
     * @param required
     */
    public record NamedParam(String name, Type type, boolean required) {}

    @Override
    public String toString() {
        return name + ": " + type.display() + (vararg ? "..." : "");
    }
}
