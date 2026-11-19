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

import java.util.ArrayList;
import java.util.List;

import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;

/**
 * Check the number of arguments of each call to a process, workflow or
 * agent of an untyped script (the type checker checks typed scripts).
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class CallArity {

    private CallArity() {}

    /**
     * Check the calls of a resolved module.
     *
     * @param resolver
     * @param module
     */
    public static List<Diagnostic> check(Resolver resolver, Module module) {
        var result = new ArrayList<Diagnostic>();
        for( var site : resolver.resolver(module).callSites() ) {
            // a pipeline call is checked by the type checker
            if( !(site.target() instanceof Symbol.TopLevel target) )
                continue;
            if( !target.isProcess() && !target.isWorkflow() && !target.isAgent() )
                continue;
            var expected = resolver.exports(target.module()).inputCount(target.decl());
            if( site.argCount() != expected ) {
                var message = String.format("Incorrect number of call arguments, expected %d but received %d", expected, site.argCount());
                result.add(Diagnostic.of(ErrorCode.E0240, message, module.source(), site.span(), null));
            }
        }
        return result;
    }
}
