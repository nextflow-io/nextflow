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

import java.nio.file.Path

import groovy.transform.CompileStatic
import groovy.util.logging.Slf4j
import nextflow.lang.analysis.ScriptAnalysis
import nextflow.lang.ast.Decl
import nextflow.lang.ast.Expr
import nextflow.lang.ast.Param
import nextflow.lang.ast.Section
import nextflow.lang.ast.TypeRef
import nextflow.lang.resolve.Module
import nextflow.lang.types.Stdlib
import nextflow.lang.types.Type
import nextflow.lang.types.TypeDecl
import nextflow.script.types.Channel
import nextflow.script.types.Record
import nextflow.script.types.Value

import static nextflow.module.ModuleSpec.ModuleParam

/**
 * Extract the inputs/outputs of a typed process, or the takes/emits of a
 * workflow, with the types of the analysis: the declared type, or else the
 * inferred type.
 *
 * @author Jorge Ejarque <jorge.ejarque@seqera.io>
 * @author Ben Sherman <bentshermann@gmail.com>
 */
@Slf4j
@CompileStatic
class ModuleSpecVisitorV2 {

    private ModuleSpec oldSpec

    private ScriptAnalysis analysis

    private Module module

    ModuleSpecVisitorV2(ModuleSpec oldSpec, ScriptAnalysis analysis, Module module) {
        this.oldSpec = oldSpec
        this.analysis = analysis
        this.module = module
    }

    List<ModuleParam> visitInputs(Decl.Process node) {
        final inputs = node.input() instanceof Section.Input ? ((Section.Input) node.input()).inputs() : List.<Section.InputDecl>of()
        return moduleInputs(inputs, oldSpec.inputs)
    }

    List<ModuleParam> visitOutputs(Decl.Process node) {
        return moduleOutputs(outputs(node.output()), oldSpec.outputs)
    }

    List<ModuleParam> visitTopics(Decl.Process node) {
        final topics = node.topic() != null ? node.topic().topics() : List.<Expr.Binary>of()
        final result = new ArrayList<ModuleParam>(topics.size())
        for( int i = 0; i < topics.size(); i++ ) {
            final oldParam = oldSpec.topics && i < oldSpec.topics.size() ? oldSpec.topics[i] : null
            result << moduleOutput(new Output(null, null, topics[i].left()), oldParam)
        }
        return result
    }

    /**
     * Extract the module inputs from a workflow's {@code take:} parameters. An untyped take
     * yields a null type, which is rendered as a {@code TODO: Add type} placeholder.
     */
    List<ModuleParam> visitTakes(Decl.Workflow node) {
        final takes = node.take() != null ? node.take().params() : List.<Param>of()
        return moduleInputs(new ArrayList<Section.InputDecl>(takes), oldSpec.inputs)
    }

    /**
     * Extract the module outputs from a workflow's {@code emit:} statements. An untyped emit
     * yields a null type, which is rendered as a {@code TODO: Add type} placeholder.
     */
    List<ModuleParam> visitEmits(Decl.Workflow node) {
        final emit = node.emit()
        final outputs = new ArrayList<Output>()
        if( emit instanceof Section.EmitValue )
            outputs << outputValue(((Section.EmitValue) emit).value())
        else if( emit instanceof Section.EmitNamed )
            ((Section.EmitNamed) emit).outputs().each { Param p -> outputs << namedOutput(p) }
        return moduleOutputs(outputs, oldSpec.outputs)
    }

    /**
     * An output: a name (or null) with a declared type (or null), and a
     * value.
     */
    private static class Output {
        final String name
        final TypeRef type
        final Expr value

        Output(String name, TypeRef type, Expr value) {
            this.name = name
            this.type = type
            this.value = value
        }
    }

    private static List<Output> outputs(Section.Output output) {
        final result = new ArrayList<Output>()
        if( output instanceof Section.OutputValue )
            result << outputValue(((Section.OutputValue) output).value())
        else if( output instanceof Section.OutputNamed )
            ((Section.OutputNamed) output).outputs().each { Param p -> result << namedOutput(p) }
        return result
    }

    private static Output outputValue(Expr value) {
        return value instanceof Expr.Ident
            ? new Output(((Expr.Ident) value).name(), null, value)
            : new Output(null, null, value)
    }

    private static Output namedOutput(Param p) {
        return new Output(p.name().text(), p.type(), p.value())
    }

    private List<ModuleParam> moduleInputs(List<Section.InputDecl> inputs, List<ModuleParam> oldParams) {
        final result = new ArrayList<ModuleParam>(inputs.size())
        for( int i = 0; i < inputs.size(); i++ ) {
            final input = inputs[i]
            final oldParam = oldParams && i < oldParams.size() ? oldParams[i] : null
            if( input instanceof Section.Destructure )
                result << moduleTupleInput((Section.Destructure) input, oldParam)
            else
                result << moduleInput((Param) input, oldParam)
        }
        return result
    }

    private ModuleParam moduleTupleInput(Section.Destructure input, ModuleParam oldParam) {
        final fields = input.fields()
        final components = new ArrayList<ModuleParam>(fields.size())
        for( int i = 0; i < fields.size(); i++ ) {
            final oldComponent = oldParam?.isTuple() && i < oldParam.components.size() ? oldParam.components[i] : null
            components << moduleInput(fields[i], oldComponent)
        }
        return new ModuleParam(
            name: null,
            type: null,
            components: components
        )
    }

    private ModuleParam moduleInput(Param param, ModuleParam oldParam) {
        return new ModuleParam(
            name: param.name().text(),
            type: declaredType(param.type()) ?: oldParam?.type,
            description: oldParam?.description,
            _passthrough: oldParam?._passthrough
        )
    }

    private List<ModuleParam> moduleOutputs(List<Output> outputs, List<ModuleParam> oldParams) {
        final result = new ArrayList<ModuleParam>(outputs.size())
        for( int i = 0; i < outputs.size(); i++ ) {
            final oldParam = oldParams && i < oldParams.size() ? oldParams[i] : null
            result << moduleOutput(outputs[i], oldParam)
        }
        return result
    }

    /**
     * An output without a name that is a {@code record(...)} or
     * {@code tuple(...)} call has a component per argument.
     */
    private ModuleParam moduleOutput(Output output, ModuleParam oldParam) {
        if( output.name == null && isCall(output.value, 'record') )
            return moduleRecordOutput((Expr.Call) output.value, oldParam)
        if( output.name == null && isCall(output.value, 'tuple') )
            return moduleTupleOutput((Expr.Call) output.value, oldParam)
        final type = output.type != null ? declaredType(output.type) : inferredType(output.value)
        return new ModuleParam(
            name: output.name ?: oldParam?.name,
            type: type ?: oldParam?.type,
            description: oldParam?.description,
            _passthrough: oldParam?._passthrough
        )
    }

    private static boolean isCall(Expr expr, String name) {
        return expr instanceof Expr.Call && ((Expr.Call) expr).receiver() == null && ((Expr.Call) expr).name().text() == name
    }

    private ModuleParam moduleRecordOutput(Expr.Call output, ModuleParam oldParam) {
        final namedArgs = output.args().findAll { it instanceof Expr.NamedArg } as List<Expr.NamedArg>
        final components = new ArrayList<ModuleParam>(namedArgs.size())
        for( int i = 0; i < namedArgs.size(); i++ ) {
            final entry = namedArgs[i]
            final type = inferredType(entry.value())
            components << new ModuleParam(
                name: entry.name().text() ?: oldParam?.name,
                type: type ?: oldParam?.type,
                description: oldParam?.description,
                _passthrough: oldParam?._passthrough
            )
        }
        return new ModuleParam(
            name: null,
            type: null,
            components: components
        )
    }

    private ModuleParam moduleTupleOutput(Expr.Call output, ModuleParam oldParam) {
        final arguments = output.args()
        final components = new ArrayList<ModuleParam>(arguments.size())
        for( int i = 0; i < arguments.size(); i++ ) {
            final oldComponent = oldParam?.isTuple() && i < oldParam.components.size() ? oldParam.components[i] : null
            final arg = arguments[i]
            final value = arg instanceof Expr.NamedArg ? ((Expr.NamedArg) arg).value() : (Expr) arg
            components << moduleOutput(outputValue(value), oldComponent)
        }
        return new ModuleParam(
            name: null,
            type: null,
            components: components
        )
    }

    /**
     * The spec type of a type annotation: the class as written, with the
     * element type of a collection.
     */
    private String declaredType(TypeRef ref) {
        if( ref == null )
            return null
        final resolution = analysis.resolution(module)
        final decl = resolution.typeDecls().get(ref)
        if( decl == null )
            return null
        return paramType(decl, resolution.typeRefs().get(ref))
    }

    /**
     * The spec type of an expression, from the type checker. Typed scripts are
     * type checked before the spec is extracted, so an output without a type
     * annotation still has an inferred type.
     */
    private String inferredType(Expr expr) {
        final type = analysis.typeOf(module, expr)
        if( type instanceof Type.RecordType )
            return 'record'
        if( type instanceof Type.ClassType )
            return paramType(((Type.ClassType) type).decl(), type)
        return null
    }

    private static String paramType(TypeDecl decl, Type type) {
        // a record type of the script, or a record
        if( decl.kind() == TypeDecl.Kind.RECORD )
            return 'record'
        final c = decl.javaClass() != null ? Stdlib.canonicalClass(decl.javaClass()) : null
        if( c == null )
            return null
        if( Record.isAssignableFrom(c) )
            return 'record'

        if( Iterable.isAssignableFrom(c) && c != Path ) {
            final args = type instanceof Type.ClassType ? ((Type.ClassType) type).args() : List.<Type>of()
            final elementType = args ? args[0] : null
            return isPath(elementType) ? 'file' : 'list'
        }

        if( c == Boolean )
            return 'boolean'
        if( c == Path )
            return 'file'
        if( c == Float )
            return 'float'
        if( c == Integer )
            return 'integer'
        if( c == Map )
            return 'map'
        if( c == String )
            return 'string'
        if( c == Channel )
            return 'channel'
        if( c == Value )
            return 'value'
        return null
    }

    private static boolean isPath(Type type) {
        if( !(type instanceof Type.ClassType) )
            return false
        final c = ((Type.ClassType) type).decl().javaClass()
        return c != null && Stdlib.canonicalClass(c) == Path
    }

}
