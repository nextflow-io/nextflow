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

import java.nio.file.Path;
import java.util.Collection;

import org.codehaus.groovy.ast.ClassHelper;
import org.codehaus.groovy.ast.ClassNode;
import org.codehaus.groovy.ast.expr.BinaryExpression;
import org.codehaus.groovy.ast.expr.BooleanExpression;
import org.codehaus.groovy.ast.expr.Expression;
import org.codehaus.groovy.ast.stmt.BlockStatement;

import static org.codehaus.groovy.ast.tools.GeneralUtils.*;

/**
 * Inference of the implicit staging directives that a typed input declaration
 * carries: which declarations mean "stage this into the task directory".
 *
 * Shared by {@link ProcessToGroovyVisitorV2} and {@link AgentToGroovyVisitor} so
 * that the same declaration means the same thing in a process and in an agent —
 * the element type of a {@code Collection<Path>} and the fields of a record type
 * are only visible at compile time, so this cannot be re-derived at runtime.
 */
class ImplicitStagers {

    /**
     * Add the implicit staging directives inferred from the declared input type:
     *
     * - Inputs with type Path or a Path collection (e.g. Set&lt;Path&gt;)
     *   are staged as input files.
     *
     * - Inputs with a record type are recursively inspected for nested
     *   file inputs based on the record type definition.
     *
     * - Inputs with a record collection type (e.g. List&lt;Sample&gt;) are
     *   inspected in the same way, staging the files of every element.
     *
     * @param type the declared type of the input
     * @param target
     * @param stagers
     */
    static void visitInputType(ClassNode type, Expression target, BlockStatement stagers) {
        visitInputType(type, target, false, stagers);
    }

    private static void visitInputType(ClassNode cn, Expression target, boolean spread, BlockStatement stagers) {
        if( isPathType(cn) ) {
            var value =
                !spread ? target :
                isCollection(cn) ? flattenOneLevel(target) :
                filterNonNull(target);
            var stager = stmt(callThisX("stageAs", args(closureX(stmt(value)))));
            stagers.addStatement(stager);
        }
        else if( isRecordType(cn) ) {
            for( var fn : cn.getFields() ) {
                // use safe navigation to allow nullable records
                var property = propX(target, constX(fn.getName()), !spread);
                property.setSpreadSafe(spread);
                visitInputType(fn.getType(), property, spread, stagers);
            }
        }
        else if( isRecordCollectionType(cn) ) {
            var elements = spread ? flattenOneLevel(target) : target;
            visitInputType(cn.getGenericsTypes()[0].getType(), elements, true, stagers);
        }
    }

    /**
     * Flatten a collection of collections by one level,
     * skipping null values (i.e. from nullable fields).
     *
     * @param target
     */
    private static Expression flattenOneLevel(Expression target) {
        var e = param(ClassHelper.dynamicType(), "e");
        return safeCallX(target, "collectMany", args(closureX(params(e), stmt(varX(e)))));
    }

    /**
     * Discard null values (i.e. from nullable fields).
     *
     * @param target
     */
    private static Expression filterNonNull(Expression target) {
        var p = param(ClassHelper.dynamicType(), "p");
        // the comparison is delegated to LangHelpers, as any comparison in a script
        var ne = (BinaryExpression) ((BooleanExpression) notNullX(varX(p))).getExpression();
        var compare = callX(classX(ClassHelper.makeWithoutCaching("nextflow.util.LangHelpers")), "compareEqual", args(ne.getLeftExpression(), ne.getRightExpression()));
        var notNull = closureX(params(p), stmt(new BooleanExpression(notX(compare))));
        return safeCallX(target, "findAll", args(notNull));
    }

    private static Expression safeCallX(Expression target, String name, Expression args) {
        var call = callX(target, name, args);
        call.setSafe(true);
        return call;
    }

    private static boolean isPathType(ClassNode cn) {
        if( !cn.isResolved() )
            return false;
        var clazz = cn.getTypeClass();
        if( Path.class.isAssignableFrom(clazz) ) {
            return true;
        }
        if( Collection.class.isAssignableFrom(clazz) && cn.isUsingGenerics() ) {
            var elementType = cn.getGenericsTypes()[0].getType();
            return Path.class.isAssignableFrom(elementType.getTypeClass());
        }
        return false;
    }

    private static boolean isCollection(ClassNode cn) {
        return Collection.class.isAssignableFrom(cn.getTypeClass());
    }

    private static boolean isRecordType(ClassNode cn) {
        return cn.redirect() instanceof RecordNode;
    }

    private static boolean isRecordCollectionType(ClassNode cn) {
        if( !cn.isResolved() || !cn.isUsingGenerics() )
            return false;
        if( !Collection.class.isAssignableFrom(cn.getTypeClass()) )
            return false;
        return isRecordType(cn.getGenericsTypes()[0].getType());
    }

}
