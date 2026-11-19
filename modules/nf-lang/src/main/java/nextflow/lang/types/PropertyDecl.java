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

/**
 * A property of a type, namespace or DSL scope: a built-in constant or
 * namespace ({@code @Constant} method), a public field, a record field, or an
 * enum constant.
 *
 * @param owner the declaration that declares the property
 * @param name the name used in scripts (e.g. {@code projectDir})
 * @param type
 * @param description the {@code @Description} or doc comment, or null
 * @param deprecated
 * @author Ben Sherman <ben.sherman@seqera.io>
 */
public record PropertyDecl(TypeDecl owner, String name, Type type, String description, boolean deprecated) {

    @Override
    public String toString() {
        return owner.name() + "." + name + ": " + type.display();
    }
}
