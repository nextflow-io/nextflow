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
package nextflow.lang.format;

import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;

import nextflow.lang.ast.Arg;
import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Directive;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.ScriptFile;
import nextflow.lang.ast.Section;
import nextflow.lang.ast.Stmt;
import nextflow.lang.resolve.Resolution;

import static nextflow.lang.format.CommentAttacher.emitItems;
import static nextflow.lang.format.CommentAttacher.isBareOutput;
import static nextflow.lang.format.CommentAttacher.outputItems;
import static nextflow.lang.format.Layout.unparen;

/**
 * Format a script.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
final class ScriptFormatter {

    private final ScriptFile file;

    private final FormattingOptions options;

    private final Printer fmt;

    private int maxIncludeWidth = 0;

    private int maxParamWidth = 0;

    ScriptFormatter(ScriptFile file, Resolution resolution, FormattingOptions options) {
        this.file = file;
        this.options = options;
        var comments = Comments.of(file.source(), true);
        var layout = new Layout(file.source(), file, comments);
        this.fmt = new Printer(options, layout, CommentAttacher.of(file, layout), resolution, false);
    }

    Printer printer() {
        return fmt;
    }

    void visit() {
        var shebang = fmt.layout.comments.shebang();
        if( shebang != null ) {
            fmt.append(shebang);
            fmt.appendNewLine();
        }

        // format code snippet if applicable
        var decls = file.decls();
        if( CommentAttacher.isSnippet(file) ) {
            for( var decl : decls ) {
                if( decl instanceof Decl.Snippet s )
                    fmt.visitBlock(s.body());
            }
            fmt.appendDanglingComments(file);
            return;
        }

        // declarations are canonically sorted by default
        // revert to original order if sorting is disabled
        var declarations = canonicalOrder(decls);
        if( !options.sortDeclarations() )
            declarations.sort(Comparator.comparing(node -> fmt.layout.line(node.span().start())));

        // prepare alignment widths if needed
        if( options.harshilAlignment() ) {
            maxIncludeWidth = decls.stream()
                .filter(d -> d instanceof Decl.Include)
                .flatMap(d -> ((Decl.Include) d).names().stream())
                .map(ScriptFormatter::includeWidth)
                .max(Integer::compare).orElse(0);

            maxParamWidth = decls.stream()
                .filter(d -> d instanceof Decl.LegacyParam)
                .map(d -> parameterWidth((Decl.LegacyParam) d))
                .max(Integer::compare).orElse(0);
        }

        for( var decl : declarations ) {
            // TODO(java21): pattern switch
            if( decl instanceof Decl.Agent d )
                visitAgent(d);
            else if( decl instanceof Decl.EnumType d )
                visitEnum(d);
            else if( decl instanceof Decl.FeatureFlag d )
                visitFeatureFlag(d);
            else if( decl instanceof Decl.Function d )
                visitFunction(d);
            else if( decl instanceof Decl.Include d )
                visitInclude(d);
            else if( decl instanceof Decl.Output d )
                visitOutputs(d);
            else if( decl instanceof Decl.Params d )
                visitParams(d);
            else if( decl instanceof Decl.LegacyParam d )
                visitParamV1(d);
            else if( decl instanceof Decl.Process d )
                visitProcess(d);
            else if( decl instanceof Decl.RecordType d )
                visitRecord(d);
            else if( decl instanceof Decl.Workflow d )
                visitWorkflow(d);
            else if( decl instanceof Decl.UnnamedWorkflow d )
                visitEntryWorkflow(d);
        }

        fmt.appendDanglingComments(file);
    }

    /**
     * The declarations in canonical order: feature flags, includes, params,
     * the entry workflow, the output block, workflows, processes, agents,
     * functions, then types.
     */
    private static List<Decl> canonicalOrder(List<Decl> decls) {
        var result = new ArrayList<Decl>();
        addAll(result, decls, Decl.FeatureFlag.class);
        addAll(result, decls, Decl.Include.class);
        addAll(result, decls, Decl.Params.class);
        addAll(result, decls, Decl.LegacyParam.class);
        addAll(result, decls, Decl.UnnamedWorkflow.class);
        addAll(result, decls, Decl.Output.class);
        addAll(result, decls, Decl.Workflow.class);
        addAll(result, decls, Decl.Process.class);
        addAll(result, decls, Decl.Agent.class);
        addAll(result, decls, Decl.Function.class);
        for( var decl : decls ) {
            if( decl instanceof Decl.RecordType || decl instanceof Decl.EnumType )
                result.add(decl);
        }
        return result;
    }

    private static void addAll(List<Decl> result, List<Decl> decls, Class<? extends Decl> kind) {
        for( var decl : decls ) {
            if( kind.isInstance(decl) )
                result.add(decl);
        }
    }

    // script declarations

    private void visitFeatureFlag(Decl.FeatureFlag node) {
        fmt.appendLeadingComments(node);
        fmt.append(node.name().text());
        fmt.append(" = ");
        fmt.visit(node.value());
        fmt.appendTrailingComment(node);
        fmt.appendNewLine();
    }

    private void visitInclude(Decl.Include node) {
        var wrap = fmt.layout.isMultiLine(node.span());
        fmt.appendLeadingComments(node);
        fmt.append("include {");
        if( wrap )
            fmt.incIndent();
        var names = node.names();
        for( int i = 0; i < names.size(); i++ ) {
            if( wrap ) {
                fmt.appendNewLine();
                fmt.appendIndent();
            }
            else {
                fmt.append(' ');
            }
            var entry = names.get(i);
            fmt.append(entry.name().text());
            if( entry.alias() != null ) {
                fmt.append(" as ");
                fmt.append(entry.alias().text());
            }
            if( !wrap && names.size() == 1 && options.harshilAlignment() ) {
                var padding = maxIncludeWidth - includeWidth(entry);
                fmt.append(" ".repeat(padding));
            }
            if( i + 1 < names.size() )
                fmt.append(" ;");
        }
        if( wrap ) {
            fmt.appendNewLine();
            fmt.decIndent();
        }
        else {
            fmt.append(' ');
        }
        fmt.append("} from ");
        fmt.visit(node.source());
        fmt.appendTrailingComment(node);
        fmt.appendNewLine();
    }

    private static int includeWidth(Decl.IncludeName entry) {
        return entry.alias() != null
            ? entry.name().text().length() + 4 + entry.alias().text().length()
            : entry.name().text().length();
    }

    private void visitParams(Decl.Params node) {
        fmt.appendLeadingComments(node);
        fmt.append("params {\n");
        fmt.incIndent();
        var aligner = fmt.commentAligner();
        for( var param : node.params() ) {
            fmt.appendLeadingComments(param);
            aligner.begin();
            fmt.appendIndent();
            fmt.append(param.name().text());
            if( fmt.hasType(param.type()) ) {
                fmt.append(": ");
                fmt.visitType(param.type());
            }
            if( param.value() != null ) {
                fmt.append(" = ");
                fmt.visit(param.value());
            }
            aligner.end(param);
            fmt.appendTrailingComment(param);
            fmt.appendNewLine();
        }
        aligner.apply();
        fmt.appendDanglingComments(node);
        fmt.decIndent();
        fmt.append("}");
        fmt.appendTrailingComment(node);
        fmt.appendNewLine();
    }

    private void visitParamV1(Decl.LegacyParam node) {
        fmt.appendLeadingComments(node);
        fmt.appendIndent();
        fmt.visit(node.target());
        if( maxParamWidth > 0 ) {
            var padding = maxParamWidth - parameterWidth(node);
            fmt.append(" ".repeat(padding));
        }
        fmt.append(" = ");
        fmt.visit(node.value());
        fmt.appendTrailingComment(node);
        fmt.appendNewLine();
    }

    /**
     * The width of the last name of a legacy param.
     */
    private static int parameterWidth(Decl.LegacyParam node) {
        return unparen(node.target()) instanceof Expr.Property p ? p.name().text().length() : 0;
    }

    private void visitWorkflow(Decl.Workflow node) {
        fmt.appendLeadingComments(node);
        fmt.append("workflow ");
        fmt.append(node.name().text());
        fmt.append(" {\n");
        fmt.incIndent();
        var takes = node.take() != null ? node.take().params() : List.<Param>of();
        var emits = node.emit() != null ? emitItems(node.emit()) : List.<Node>of();
        if( !takes.isEmpty() ) {
            fmt.appendIndent();
            fmt.append("take:\n");
            visitTypedInputs(takes);
        }
        var main = node.main().body();
        if( !main.stmts().isEmpty() ) {
            if( !takes.isEmpty() || !emits.isEmpty() ) {
                if( !takes.isEmpty() )
                    fmt.appendNewLine();
                fmt.appendIndent();
                fmt.append("main:\n");
            }
            fmt.visitBlock(main);
        }
        if( !emits.isEmpty() ) {
            fmt.appendNewLine();
            fmt.appendIndent();
            fmt.append("emit:\n");
            visitTypedOutputs(emits);
        }
        fmt.appendDanglingComments(node);
        fmt.decIndent();
        fmt.append("}");
        fmt.appendTrailingComment(node);
        fmt.appendNewLine();
    }

    private void visitEntryWorkflow(Decl.UnnamedWorkflow node) {
        fmt.appendLeadingComments(node);
        fmt.append("workflow");
        fmt.append(" {\n");
        fmt.incIndent();
        var publishers = node.publish() != null ? node.publish().outputs() : List.<Param>of();
        var onComplete = node.onComplete() != null ? node.onComplete().body() : null;
        var onError = node.onError() != null ? node.onError().body() : null;
        var hasOnComplete = onComplete != null && !onComplete.stmts().isEmpty();
        var hasOnError = onError != null && !onError.stmts().isEmpty();
        var main = node.main().body();
        if( !main.stmts().isEmpty() ) {
            if( !publishers.isEmpty() || hasOnComplete || hasOnError ) {
                fmt.appendIndent();
                fmt.append("main:\n");
            }
            fmt.visitBlock(main);
        }
        if( !publishers.isEmpty() ) {
            fmt.appendNewLine();
            fmt.appendIndent();
            fmt.append("publish:\n");
            visitWorkflowPublishers(publishers);
        }
        if( hasOnComplete ) {
            fmt.appendNewLine();
            fmt.appendIndent();
            fmt.append("onComplete:\n");
            fmt.visitBlock(onComplete);
        }
        if( hasOnError ) {
            fmt.appendNewLine();
            fmt.appendIndent();
            fmt.append("onError:\n");
            fmt.visitBlock(onError);
        }
        fmt.appendDanglingComments(node);
        fmt.decIndent();
        fmt.append("}");
        fmt.appendTrailingComment(node);
        fmt.appendNewLine();
    }

    private void visitTypedInputs(List<? extends Node> inputs) {
        var aligner = fmt.commentAligner();
        for( var input : inputs ) {
            fmt.appendLeadingComments(input);
            aligner.begin();
            fmt.appendIndent();
            if( input instanceof Section.Destructure d )
                visitStructuredInput(d);
            else
                visitTypedInput((Param) input);
            aligner.end(input);
            fmt.appendTrailingComment(input);
            fmt.appendNewLine();
        }
        aligner.apply();
    }

    private void visitStructuredInput(Section.Destructure node) {
        var isRecord = node.kind() == Section.DestructureKind.RECORD;
        var wrap = isRecord;

        fmt.append(isRecord ? "record" : "tuple");
        fmt.append('(');
        if( wrap )
            fmt.incIndent();
        var fields = node.fields();
        for( int i = 0; i < fields.size(); i++ ) {
            var p = fields.get(i);
            if( wrap ) {
                fmt.appendNewLine();
                fmt.appendIndent();
            }
            visitTypedInput(p);
            if( i < fields.size() - 1 )
                fmt.append(wrap ? "," : ", ");
        }
        if( wrap ) {
            fmt.appendNewLine();
            fmt.decIndent();
            fmt.appendIndent();
        }
        fmt.append(')');
    }

    private void visitTypedInput(Param node) {
        fmt.append(node.name().text());
        if( fmt.hasType(node.type()) ) {
            fmt.append(": ");
            fmt.visitType(node.type());
        }
    }

    /**
     * Print typed outputs (or emits): named outputs ({@link Param}) or a
     * single value ({@link Section.EmitValue}, {@link Section.OutputValue}).
     */
    private void visitTypedOutputs(List<? extends Node> outputs) {
        var alignmentWidth = options.harshilAlignment()
            ? maxParameterWidth(outputs)
            : 0;

        var aligner = fmt.commentAligner();
        for( var output : outputs ) {
            if( output instanceof Param p ) {
                fmt.appendLeadingComments(p);
                aligner.begin();
                fmt.appendIndent();
                visitOutputAssignment(p, isBareOutput(p) ? null : p.value(), alignmentWidth);
                aligner.end(p);
                fmt.appendTrailingComment(p);
                fmt.appendNewLine();
                continue;
            }
            var value = outputValue(output);
            if( value instanceof Expr.Ident i ) {
                fmt.appendLeadingComments(output, i.span().start());
                aligner.begin();
                fmt.appendIndent();
                fmt.append(i.name());
                aligner.end(output);
                fmt.appendTrailingComment(output);
                fmt.appendNewLine();
            }
            else {
                fmt.visitExpressionStatement(output, value);
            }
        }
        aligner.apply();
    }

    private static Expr outputValue(Node output) {
        if( output instanceof Section.EmitValue s )
            return s.value();
        return ((Section.OutputValue) output).value();
    }

    private void visitWorkflowPublishers(List<Param> publishers) {
        var alignmentWidth = options.harshilAlignment() && publishers.size() > 1
            ? publishers.stream()
                .map(p -> p.name().text().length())
                .max(Integer::compare).orElse(0)
            : 0;

        var aligner = fmt.commentAligner();
        for( var p : publishers ) {
            var name = p.name().text();
            fmt.appendLeadingComments(p);
            aligner.begin();
            fmt.appendIndent();
            fmt.append(name);
            if( alignmentWidth > 0 )
                fmt.append(" ".repeat(alignmentWidth - name.length()));
            fmt.append(" = ");
            fmt.visit(p.value());
            aligner.end(p);
            fmt.appendTrailingComment(p);
            fmt.appendNewLine();
        }
        aligner.apply();
    }

    private int maxParameterWidth(List<? extends Node> outputs) {
        if( outputs.size() == 1 )
            return 0;

        return outputs.stream()
            .map(output -> {
                if( output instanceof Param p )
                    return fmt.hasType(p.type()) ? 0 : p.name().text().length();
                if( outputValue(output) instanceof Expr.Ident i )
                    return i.name().length();
                return 0;
            })
            .max(Integer::compare).orElse(0);
    }

    private void visitOutputAssignment(Param target, Expr source, int alignmentWidth) {
        var name = target.name().text();
        var hasType = fmt.hasType(target.type());
        fmt.append(name);
        if( !hasType && source != null && alignmentWidth > 0 ) {
            var padding = alignmentWidth - name.length();
            fmt.append(" ".repeat(padding));
        }
        if( hasType ) {
            fmt.append(": ");
            fmt.visitType(target.type());
        }
        if( source != null ) {
            fmt.append(" = ");
            fmt.visit(source);
        }
    }

    private void visitAgent(Decl.Agent node) {
        fmt.appendLeadingComments(node);
        fmt.append("agent ");
        fmt.append(node.name().text());
        fmt.append(" {\n");
        fmt.incIndent();
        if( !node.directives().isEmpty() ) {
            visitDirectives(node.directives());
            fmt.appendNewLine();
        }
        if( node.input() != null && !node.input().inputs().isEmpty() ) {
            fmt.appendIndent();
            fmt.append("input:\n");
            visitTypedInputs(node.input().inputs());
            fmt.appendNewLine();
        }
        if( node.output() != null && !outputItems(node.output()).isEmpty() ) {
            visitProcessOutputs(node.output());
            fmt.appendNewLine();
        }
        fmt.appendIndent();
        fmt.append("prompt:\n");
        if( node.prompt() != null )
            fmt.visitBlock(node.prompt().body());
        fmt.appendDanglingComments(node);
        fmt.decIndent();
        fmt.append("}");
        fmt.appendTrailingComment(node);
        fmt.appendNewLine();
    }

    private void visitProcess(Decl.Process node) {
        fmt.appendLeadingComments(node);
        fmt.append("process ");
        fmt.append(node.name().text());
        fmt.append(" {\n");
        fmt.incIndent();
        if( !node.directives().isEmpty() ) {
            visitDirectives(node.directives());
            fmt.appendNewLine();
        }
        if( node.input() instanceof Section.Input s && !s.inputs().isEmpty() ) {
            fmt.appendIndent();
            fmt.append("input:\n");
            visitTypedInputs(s.inputs());
            fmt.appendNewLine();
        }
        if( node.input() instanceof Section.LegacyInput s && !s.inputs().isEmpty() ) {
            fmt.appendIndent();
            fmt.append("input:\n");
            visitDirectives(s.inputs());
            fmt.appendNewLine();
        }
        if( node.stage() != null && !node.stage().calls().isEmpty() ) {
            fmt.appendIndent();
            fmt.append("stage:\n");
            visitStageCalls(node.stage().calls());
            fmt.appendNewLine();
        }
        var hasOutputs = node.output() != null && !outputItems(node.output()).isEmpty();
        var hasTopics = node.topic() != null && !node.topic().topics().isEmpty();
        if( !options.maheshForm() ) {
            if( hasOutputs ) {
                visitProcessOutputs(node.output());
                fmt.appendNewLine();
            }
            if( hasTopics ) {
                visitProcessTopics(node.topic());
                fmt.appendNewLine();
            }
        }
        if( node.when() != null ) {
            fmt.appendIndent();
            fmt.append("when:\n");
            var condition = node.when().condition();
            fmt.appendLeadingComments(node.when(), fmt.layout.span(condition).start());
            fmt.appendIndent();
            fmt.visit(condition);
            fmt.appendTrailingComment(node.when());
            fmt.appendNewLine();
            fmt.appendNewLine();
        }
        var body = node.body();
        fmt.appendIndent();
        fmt.append(body instanceof Section.Exec ? "exec" : body instanceof Section.Shell ? "shell" : "script");
        fmt.append(":\n");
        if( body != null )
            fmt.visitBlock(body.body());
        if( node.stub() != null && !node.stub().body().stmts().isEmpty() ) {
            fmt.appendNewLine();
            fmt.appendIndent();
            fmt.append("stub:\n");
            fmt.visitBlock(node.stub().body());
        }
        if( options.maheshForm() ) {
            if( hasOutputs ) {
                fmt.appendNewLine();
                visitProcessOutputs(node.output());
            }
            if( hasTopics ) {
                fmt.appendNewLine();
                visitProcessTopics(node.topic());
            }
        }
        fmt.appendDanglingComments(node);
        fmt.decIndent();
        fmt.append("}");
        fmt.appendTrailingComment(node);
        fmt.appendNewLine();
    }

    private void visitProcessOutputs(Section.Output output) {
        fmt.appendIndent();
        fmt.append("output:\n");
        if( output instanceof Section.OutputLegacy s )
            visitDirectives(s.outputs());
        else
            visitTypedOutputs(outputItems(output));
    }

    private void visitProcessTopics(Section.Topic topic) {
        fmt.appendIndent();
        fmt.append("topic:\n");
        for( var t : topic.topics() )
            fmt.visitExpressionStatement(t, t);
    }

    private void visitFunction(Decl.Function node) {
        fmt.appendLeadingComments(node);
        fmt.append("def ");
        fmt.append(node.name().text());
        fmt.append('(');
        fmt.visitParameters(node.params());
        fmt.append(')');
        if( fmt.hasType(node.returnType()) ) {
            fmt.append(" -> ");
            fmt.visitType(node.returnType());
        }
        fmt.append(" {\n");
        fmt.incIndent();
        fmt.visitBlock(node.body());
        fmt.appendDanglingComments(node);
        fmt.decIndent();
        fmt.append("}");
        fmt.appendTrailingComment(node);
        fmt.appendNewLine();
    }

    private void visitRecord(Decl.RecordType node) {
        fmt.appendLeadingComments(node);
        fmt.append("record ");
        fmt.append(node.name().text());
        fmt.append(" {\n");
        fmt.incIndent();
        var aligner = fmt.commentAligner();
        for( var field : node.fields() ) {
            fmt.appendLeadingComments(field);
            aligner.begin();
            fmt.appendIndent();
            fmt.append(field.name().text());
            if( fmt.hasType(field.type()) ) {
                fmt.append(": ");
                fmt.visitType(field.type());
            }
            aligner.end(field);
            fmt.appendTrailingComment(field);
            fmt.appendNewLine();
        }
        aligner.apply();
        fmt.appendDanglingComments(node);
        fmt.decIndent();
        fmt.appendIndent();
        fmt.append("}");
        fmt.appendTrailingComment(node);
        fmt.appendNewLine();
    }

    private void visitEnum(Decl.EnumType node) {
        fmt.appendLeadingComments(node);
        fmt.append("enum ");
        fmt.append(node.name().text());
        fmt.append(" {\n");
        fmt.incIndent();
        for( var constant : node.constants() ) {
            fmt.appendLeadingComments(constant);
            fmt.appendIndent();
            fmt.append(constant.name().text());
            fmt.append(',');
            fmt.appendTrailingComment(constant);
            fmt.appendNewLine();
        }
        fmt.appendDanglingComments(node);
        fmt.decIndent();
        fmt.append("}");
        fmt.appendTrailingComment(node);
        fmt.appendNewLine();
    }

    private void visitOutputs(Decl.Output node) {
        fmt.appendLeadingComments(node);
        fmt.append("output {\n");
        fmt.incIndent();
        for( var output : node.outputs() )
            visitOutput(output);
        fmt.appendDanglingComments(node);
        fmt.decIndent();
        fmt.append("}");
        fmt.appendTrailingComment(node);
        fmt.appendNewLine();
    }

    private void visitOutput(Decl.WorkflowOutput node) {
        fmt.appendLeadingComments(node);
        fmt.appendIndent();
        fmt.append(node.name().text());
        if( fmt.hasType(node.type()) ) {
            fmt.append(": ");
            fmt.visitType(node.type());
        }
        fmt.append(" {\n");
        fmt.incIndent();
        visitOutputBody(node.body().stmts());
        fmt.appendDanglingComments(node);
        fmt.decIndent();
        fmt.appendIndent();
        fmt.append("}");
        fmt.appendTrailingComment(node);
        fmt.appendNewLine();
    }

    /**
     * Print the directives of a workflow output. Only calls are printed.
     */
    private void visitOutputBody(List<Stmt> stmts) {
        for( var stmt : stmts ) {
            var call = asCall(stmt);
            if( call == null )
                continue;

            // treat as index definition
            var args = callArgs(call);
            var name = call.name().text();
            if( "index".equals(name) && args.size() == 1 && unparen((Expr) args.get(0)) instanceof Expr.Closure closure ) {
                fmt.appendLeadingComments(stmt);
                fmt.appendIndent();
                fmt.append(name);
                fmt.append(" {\n");
                fmt.incIndent();
                for( var s : closure.body().stmts() ) {
                    var c = asCall(s);
                    if( c != null ) {
                        fmt.appendLeadingComments(s);
                        fmt.visitDirective(s, c, s.span().start(), c.name().text(), callArgs(c));
                    }
                }
                fmt.appendDanglingComments(closure);
                fmt.decIndent();
                fmt.appendIndent();
                fmt.append("}");
                fmt.appendTrailingComment(stmt);
                fmt.appendNewLine();
                continue;
            }

            // treat as regular directive
            fmt.appendLeadingComments(stmt);
            fmt.visitDirective(stmt, call, stmt.span().start(), name, args);
        }
    }

    private static Expr.Call asCall(Stmt stmt) {
        return stmt instanceof Stmt.ExprStmt es && unparen(es.expr()) instanceof Expr.Call c ? c : null;
    }

    /**
     * The arguments of a call, including its trailing closure.
     */
    private static List<Arg> callArgs(Expr.Call call) {
        if( call.trailing() == null )
            return call.args();
        var result = new ArrayList<Arg>(call.args());
        result.add(call.trailing());
        return result;
    }

    private void visitDirectives(List<Directive> directives) {
        for( var d : directives ) {
            fmt.appendLeadingComments(d);
            fmt.visitDirective(d, fmt.comments.callKey(d), d.span().start(), d.name().text(), d.args());
        }
    }

    private void visitStageCalls(List<Expr.Call> calls) {
        for( var c : calls ) {
            fmt.appendLeadingComments(c);
            fmt.visitDirective(c, fmt.comments.callKey(c), c.span().start(), c.name().text(), callArgs(c));
        }
    }

}
