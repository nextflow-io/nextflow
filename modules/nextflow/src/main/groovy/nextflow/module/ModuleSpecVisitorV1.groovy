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

package nextflow.module

import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import nextflow.lang.ast.Arg
import nextflow.lang.ast.Decl
import nextflow.lang.ast.Directive
import nextflow.lang.ast.Expr
import nextflow.lang.ast.Section

import static nextflow.module.ModuleSpec.ModuleParam

/**
 * Extract the inputs/outputs of a legacy process.
 *
 * @author Jorge Ejarque <jorge.ejarque@seqera.io>
 * @author Ben Sherman <bentshermann@gmail.com>
 */
@Slf4j
@CompileStatic
class ModuleSpecVisitorV1 {

    private ModuleSpec oldSpec

    ModuleSpecVisitorV1(ModuleSpec oldSpec) {
        this.oldSpec = oldSpec
    }

    List<ModuleParam> visitInputs(Decl.Process node) {
        final inputs = node.input() instanceof Section.LegacyInput ? ((Section.LegacyInput) node.input()).inputs() : List.<Directive>of()
        return moduleInputs(inputs, oldSpec.inputs)
    }

    List<ModuleParam> visitOutputs(Decl.Process node) {
        return moduleOutputs(outputs(node), oldSpec.outputs)
    }

    List<ModuleParam> visitTopics(Decl.Process node) {
        return moduleTopics(outputs(node), oldSpec.topics)
    }

    private static List<Directive> outputs(Decl.Process node) {
        return node.output() instanceof Section.OutputLegacy ? ((Section.OutputLegacy) node.output()).outputs() : List.<Directive>of()
    }

    private static List<ModuleParam> moduleInputs(List<Directive> directives, List<ModuleParam> oldParams) {
        final result = new ArrayList<ModuleParam>(directives.size())
        for( int i = 0; i < directives.size(); i++ ) {
            final directive = directives[i]
            final oldParam = oldParams && i < oldParams.size() ? oldParams[i] : null
            result << moduleParam(directive.name().text(), directive.args(), null, oldParam)
        }
        return result
    }

    private static List<ModuleParam> moduleOutputs(List<Directive> directives, List<ModuleParam> oldParams) {
        final result = new ArrayList<ModuleParam>(directives.size())
        for( final directive : directives ) {
            final emitName = outputName(directive.args(), 'emit')
            final topicName = outputName(directive.args(), 'topic')
            if( !emitName && topicName )
                continue
            final j = result.size()
            final oldParam = oldParams && j < oldParams.size() ? oldParams[j] : null
            result << moduleParam(directive.name().text(), directive.args(), emitName, oldParam)
        }
        return result
    }

    private static List<ModuleParam> moduleTopics(List<Directive> directives, List<ModuleParam> oldTopics) {
        final result = new ArrayList<ModuleParam>(directives.size())
        for( final directive : directives ) {
            final topicName = outputName(directive.args(), 'topic')
            if( !topicName )
                continue
            final j = result.size()
            final oldParam = oldTopics && j < oldTopics.size() ? oldTopics[j] : null
            result << moduleParam(directive.name().text(), directive.args(), null, oldParam)
        }
        return result
    }

    /**
     * The name of an output channel (e.g. {@code emit: bam}) or topic.
     */
    private static String outputName(List<Arg> args, String type) {
        for( final arg : args ) {
            if( arg instanceof Expr.NamedArg && ((Expr.NamedArg) arg).name().text() == type ) {
                final value = ((Expr.NamedArg) arg).value()
                return value instanceof Expr.Ident ? ((Expr.Ident) value).name() : null
            }
        }
        return null
    }

    private static ModuleParam moduleParam(String qualifier, List<Arg> args, String emitName, ModuleParam oldParam) {
        final arguments = positionalArgs(args)
        if( qualifier == 'tuple' )
            return moduleTupleParam(arguments, oldParam)
        final paramName = paramName(arguments) ?: emitName
        final paramType = paramType(qualifier, arguments)
        return new ModuleParam(
            name: paramName ?: oldParam?.name,
            type: paramType ?: oldParam?.type,
            description: oldParam?.description,
            _passthrough: oldParam?._passthrough
        )
    }

    private static List<Expr> positionalArgs(List<Arg> args) {
        final result = new ArrayList<Expr>(args.size())
        for( final arg : args ) {
            if( arg instanceof Expr )
                result << (Expr) arg
        }
        return result
    }

    /**
     * A component of a tuple is a qualifier call (e.g. {@code val(id)}), or
     * a bare qualifier (e.g. {@code stdin}).
     */
    private static ModuleParam moduleTupleParam(List<Expr> arguments, ModuleParam oldParam) {
        final components = new ArrayList<ModuleParam>(arguments.size())
        for( int i = 0; i < arguments.size(); i++ ) {
            final arg = arguments[i]
            final oldComponent = oldParam?.isTuple() && i < oldParam.components.size() ? oldParam.components[i] : null
            final component = arg instanceof Expr.Call
                ? moduleParam(((Expr.Call) arg).name().text(), callArgs((Expr.Call) arg), null, oldComponent)
                : moduleParam(arg instanceof Expr.Ident ? ((Expr.Ident) arg).name() : null, List.<Arg>of(), null, oldComponent)
            components << component
        }
        return new ModuleParam(
            name: null,
            type: null,
            components: components
        )
    }

    private static List<Arg> callArgs(Expr.Call call) {
        if( call.trailing() == null )
            return call.args()
        final result = new ArrayList<Arg>(call.args())
        result << (Arg) call.trailing()
        return result
    }

    private static String paramName(List<Expr> arguments) {
        if( arguments.isEmpty() )
            return null
        final lastArg = arguments.last()
        return lastArg instanceof Expr.Ident
            ? ((Expr.Ident) lastArg).name()
            : null
    }

    private static String paramType(String qualifier, List<Expr> arguments) {
        switch( qualifier ) {
            case 'val':
                return arguments ? valType(arguments.last()) : null
            case 'file':
            case 'path':
                return 'file'
            case 'env':
            case 'eval':
            case 'stdin':
            case 'stdout':
                return 'string'
            default:
                return null
        }
    }

    /**
     * The type of a value input or output, from its literal value. A number
     * literal has no type here (it was a primitive constant).
     */
    private static String valType(Expr arg) {
        while( arg instanceof Expr.Paren )
            arg = ((Expr.Paren) arg).expr()
        if( arg instanceof Expr.Ident && ((Expr.Ident) arg).name() == 'meta' )
            return 'map'
        if( arg instanceof Expr.BoolLit )
            return 'boolean'
        if( arg instanceof Expr.ListLit )
            return 'list'
        if( arg instanceof Expr.MapLit )
            return 'map'
        if( arg instanceof Expr.StrLit || arg instanceof Expr.InterpStr )
            return 'string'
        return null
    }

}
