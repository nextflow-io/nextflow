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
package nextflow.script.parser.v2;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedList;
import java.util.List;
import java.util.Map;
import java.util.Set;

import nextflow.lang.analysis.ScriptAnalysis;
import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.Nodes;
import nextflow.lang.resolve.Module;
import nextflow.lang.resolve.Symbol;

/**
 * Resolve all fully-qualified process and agent names invoked
 * (directly or indirectly) by the entry workflow of a script.
 *
 * <p>The two kinds are kept apart because they are configured by separate scopes:
 * a {@code process} selector never applies to an agent, and vice versa.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class ProcessNameResolver {

    private final ScriptAnalysis analysis;

    public ProcessNameResolver(ScriptAnalysis analysis) {
        this.analysis = analysis;
    }

    /**
     * Resolve the names invoked by the entry workflow of a script, if it
     * has one (or by its statements, if it has no declarations).
     *
     * @param main
     */
    public Names resolve(Module main) {
        var processNames = new HashSet<String>();
        var agentNames = new HashSet<String>();
        var queue = new LinkedList<CallScope>();

        var entry = entryWorkflow(main);
        if( entry != null )
            queue.add(new CallScope("", main, entry));

        while( !queue.isEmpty() ) {
            var scope = queue.remove();
            calls(scope.module(), scope.workflow()).forEach((name, symbol) -> {
                var qualifiedName = fullyQualifiedName(scope.name(), name);
                if( symbol instanceof Symbol.TopLevel t && t.isWorkflow() )
                    queue.add(new CallScope(qualifiedName, t.module(), t.decl()));
                else if( symbol instanceof Symbol.PipelinePart p && p.isWorkflow() )
                    queue.add(new CallScope(qualifiedName, p.module(), p.decl()));
                else if( symbol instanceof Symbol.TopLevel t && t.isProcess() )
                    processNames.add(qualifiedName);
                else if( symbol instanceof Symbol.TopLevel t && t.isAgent() )
                    agentNames.add(qualifiedName);
            });
        }

        return new Names(processNames, agentNames);
    }

    /**
     * The fully-qualified names invoked by the entry workflow, split by kind.
     */
    public record Names(
        Set<String> processes,
        Set<String> agents
    ) {}

    private static Decl entryWorkflow(Module module) {
        var decls = module.root().decls();
        var hasDeclarations = decls.stream().anyMatch(d -> !(d instanceof Decl.Snippet || d instanceof Decl.Error));
        for( var decl : decls ) {
            if( decl instanceof Decl.UnnamedWorkflow )
                return decl;
            if( decl instanceof Decl.Snippet && !hasDeclarations )
                return decl;
        }
        return null;
    }

    /**
     * The workflows, processes and agents that a workflow calls by name, in
     * its main, emit and publish sections.
     */
    private Map<String,Symbol> calls(Module module, Decl workflow) {
        var resolution = analysis.resolution(module);
        var result = new HashMap<String,Symbol>();
        for( var section : sections(workflow) ) {
            Nodes.walk(section, node -> {
                if( node instanceof Expr.Call call && call.receiver() == null ) {
                    var symbol = resolution.refs().get(call);
                    if( isDataflowCall(symbol) )
                        result.put(call.name().text(), symbol);
                }
                return true;
            });
        }
        return result;
    }

    private static List<Node> sections(Decl workflow) {
        var result = new ArrayList<Node>();
        // TODO(java21): pattern switch
        if( workflow instanceof Decl.Workflow d ) {
            result.add(d.main());
            if( d.emit() != null )
                result.add(d.emit());
        }
        else if( workflow instanceof Decl.UnnamedWorkflow d ) {
            result.add(d.main());
            if( d.publish() != null )
                result.add(d.publish());
        }
        else if( workflow instanceof Decl.Snippet d ) {
            result.add(d.body());
        }
        return result;
    }

    private static boolean isDataflowCall(Symbol symbol) {
        if( symbol instanceof Symbol.TopLevel t )
            return t.isWorkflow() || t.isProcess() || t.isAgent();
        return symbol instanceof Symbol.PipelinePart p && p.isWorkflow();
    }

    private static String fullyQualifiedName(String scope, String name) {
        return scope.isEmpty()
            ? name
            : scope + ":" + name;
    }

    private static record CallScope(
        String name,
        Module module,
        Decl workflow
    ) {}
}
