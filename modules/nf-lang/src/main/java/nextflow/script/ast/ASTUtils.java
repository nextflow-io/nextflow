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

package nextflow.script.ast;

import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Optional;
import java.util.stream.Stream;

import groovy.transform.NamedParams;
import org.codehaus.groovy.ast.AnnotatedNode;
import org.codehaus.groovy.ast.AnnotationNode;
import org.codehaus.groovy.ast.ClassHelper;
import org.codehaus.groovy.ast.Parameter;
import org.codehaus.groovy.ast.expr.AnnotationConstantExpression;
import org.codehaus.groovy.ast.expr.ClassExpression;
import org.codehaus.groovy.ast.expr.Expression;
import org.codehaus.groovy.ast.expr.ListExpression;
import org.codehaus.groovy.ast.expr.MethodCall;
import org.codehaus.groovy.ast.expr.TupleExpression;

/**
 * Utility functions for common AST operations.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public class ASTUtils {

    public static List<Expression> asMethodCallArguments(MethodCall call) {
        return ((TupleExpression) call.getArguments()).getExpressions();
    }

    /**
     * Given a parameter with a @NamedParams annotation,
     * return the map of named params.
     *
     * @param parameter
     */
    public static Map<String, AnnotationNode> asNamedParams(Parameter parameter) {
        var namedParams = new LinkedHashMap<String, AnnotationNode>();
        parameter.getAnnotations().stream()
            .filter(an -> an.getClassNode().getName().equals(NamedParams.class.getName()))
            .flatMap(an -> {
                var value = an.getMember("value");
                return value instanceof ListExpression le
                    ? le.getExpressions().stream()
                    : Stream.empty();
            })
            .forEach((value) -> {
                if( !(value instanceof AnnotationConstantExpression) )
                    return;
                var ace = (AnnotationConstantExpression) value;
                var namedParam = (AnnotationNode) ace.getValue();
                var name = namedParam.getMember("value").getText();
                namedParams.put(name, namedParam);
            });
        return namedParams;
    }

    public static Parameter asNamedParam(AnnotationNode node) {
        var name = node.getMember("value").getText();
        var typeX = (ClassExpression) node.getMember("type");
        var type = typeX != null ? typeX.getType() : ClassHelper.dynamicType();
        return new Parameter(type, name);
    }

    /**
     * Given an annotated node (e.g. class, field, method), Find the first
     * annotation of the given type in the node's list of annotations.
     *
     * @param node
     * @param type
     */
    public static Optional<AnnotationNode> findAnnotation(AnnotatedNode node, Class type) {
        return node.getAnnotations().stream()
            .filter(an -> an.getClassNode().getName().equals(type.getName()))
            .findFirst();
    }
}
