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

import nextflow.lang.types.MethodDecl;

/**
 * The functions of plugins, which a script includes with
 * {@code include { name } from 'plugin/<id>'}. A name with overloads is a
 * built-in function ({@link Symbol.Builtin}), so that its calls are
 * type-checked; any other name is {@link Symbol.Unknown}. Whether a plugin
 * or a name exists is not checked.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
@FunctionalInterface
public interface PluginFunctions {

    /** No plugin functions are known. */
    PluginFunctions NONE = (includer, pluginId, name) -> List.of();

    /**
     * The overloads of a function of a plugin, or an empty list if it is
     * not known.
     *
     * @param includer the module that includes the function
     * @param pluginId the plugin id, e.g. {@code nf-schema}
     * @param name the included name
     */
    List<MethodDecl> lookup(Module includer, String pluginId, String name);
}
