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

import java.net.URL;
import java.util.ArrayList;
import java.util.List;

/**
 * Describes the model of a declaration as text, so that models built in
 * different class loaders can be compared. Must not reference test classes
 * other than itself.
 *
 * @author Ben Sherman <ben.sherman@seqera.io>
 */
public class Probe {

    static URL location() throws Exception {
        return Probe.class.getProtectionDomain().getCodeSource().getLocation();
    }

    public static String describe(Object stdlib, Class<?> c) {
        var decl = ((Stdlib) stdlib).decl(c);
        var lines = new ArrayList<String>();
        lines.add(decl.kind() + " " + decl.qualifiedName() + decl.typeParams() + " " + decl.description());
        decl.supertypes().forEach(t -> lines.add("super " + t.display()));
        decl.allMethods().forEach(m -> lines.add(m + " " + m.params().stream().map(p -> p.namedParams().toString()).toList() + " " + m.description()));
        decl.allProperties().forEach(p -> lines.add(p + " " + p.description()));
        if( decl.ops() != null )
            decl.ops().methods().forEach(m -> lines.add("ops " + m));
        return String.join("\n", lines);
    }
}
