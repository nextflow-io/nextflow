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
package nextflow.lang.ast;

import nextflow.lang.source.Span;

/**
 * An immutable AST node, with an id that is unique within its file and below
 * the node count of the file. Ids are mostly dense: a few are unused where the
 * parser rewrites a statement, e.g. into a directive.
 * Semantic info lives in side tables keyed by id ({@link NodeMap}), not in
 * nodes; do not use nodes as hash keys, since record equality is deep. Optional
 * children are null; lists are never null.
 *
 * @author Ben Sherman <bentshermann@gmail.com>
 */
public sealed interface Node
    permits ScriptFile, ConfigFile,
            Decl, Decl.IncludeName, Decl.EnumConstant, Decl.WorkflowOutput,
            Section, Section.InputDecl, Directive, Param, Block, Stmt.ElseBranch,
            Stmt, Stmt.Catch, Arg, Expr.MapEntry, TypeRef, ConfigStmt {

    int id();

    Span span();
}
