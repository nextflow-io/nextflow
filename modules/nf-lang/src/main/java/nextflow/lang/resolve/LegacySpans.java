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

import nextflow.lang.ast.ConfigFile;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.NodeMap;
import nextflow.lang.ast.Nodes;
import nextflow.lang.ast.ScriptFile;
import nextflow.lang.ast.Section;
import nextflow.lang.ast.Stmt;
import nextflow.lang.source.Span;

/**
 * The spans that expressions had in the Groovy AST of the former parser,
 * where they differ from their own span, so that diagnostics keep their
 * ranges: an expression in parentheses spans the (outermost) parentheses,
 * the condition of an {@code if} spans its parentheses, an index spans its
 * brackets, a {@code $name} interpolation spans the {@code $}, and the
 * condition of {@code when:} spans the section.
 *
 * <p>Used by name resolution and type checking. These are artifacts of the
 * ANTLR rule spans. They are kept because they decide the ranges (and so the
 * positions) that lint reports; dropping them changes lint output.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public final class LegacySpans {

    private final String text;

    private final NodeMap<Span> spans;

    public LegacySpans(ScriptFile root) {
        this(root, root.source().text(), root.nodeCount());
    }

    public LegacySpans(ConfigFile root) {
        this(root, root.source().text(), root.nodeCount());
    }

    private LegacySpans(Node root, String text, int nodeCount) {
        this.text = text;
        this.spans = new NodeMap<>(nodeCount);
        visit(root);
    }

    /** The span of a node in the Groovy AST. */
    public Span of(Node node) {
        if( node.id() < 0 )
            return node.span();
        var result = spans.get(node);
        return result != null ? result : node.span();
    }

    private void visit(Node node) {
        // TODO(java21): pattern switch
        if( node instanceof Expr.Paren p )
            put(p.expr(), p.span());
        else if( node instanceof Stmt.If s )
            put(s.cond(), conditionSpan(s));
        else if( node instanceof Expr.Index e )
            put(e.index(), new Span(skipTrivia(e.receiver().span().end(), false), e.span().end()));
        else if( node instanceof Section.When w )
            put(w.condition(), w.span());
        else if( node instanceof Expr.InterpStr e ) {
            for( var part : e.parts() ) {
                if( part instanceof Expr.Interp i && !text.startsWith("${", i.span().start()) )
                    put(i.expr(), i.span());
            }
        }
        Nodes.forEachChild(node, this::visit);
    }

    /**
     * Set the span of an expression, unless an enclosing node set it, since
     * the outermost one wins.
     */
    private void put(Expr expr, Span span) {
        while( expr instanceof Expr.Paren p )
            expr = p.expr();
        if( expr.id() >= 0 && spans.get(expr) == null )
            spans.put(expr, span);
    }

    private Span conditionSpan(Stmt.If s) {
        var start = skipTrivia(s.span().start() + 2, true);
        var end = skipTrivia(s.cond().span().end(), true);
        end = end < text.length() && text.charAt(end) == ')' ? end + 1 : s.cond().span().end();
        // the condition may be missing because of a syntax error
        return new Span(start, Math.max(start, end));
    }

    private int skipTrivia(int offset, boolean newlines) {
        var i = offset;
        var n = text.length();
        while( i < n ) {
            var c = text.charAt(i);
            if( c == ' ' || c == '\t' || (newlines && (c == '\n' || c == '\r')) ) {
                i++;
            }
            else if( c == '\\' && i + 1 < n && (text.charAt(i + 1) == '\n' || text.charAt(i + 1) == '\r') ) {
                i += text.startsWith("\r\n", i + 1) ? 3 : 2;
            }
            else if( text.startsWith("//", i) && newlines ) {
                while( i < n && text.charAt(i) != '\n' )
                    i++;
            }
            else if( text.startsWith("/*", i) ) {
                var end = text.indexOf("*/", i + 2);
                i = end < 0 ? n : end + 2;
            }
            else {
                break;
            }
        }
        return i;
    }
}
