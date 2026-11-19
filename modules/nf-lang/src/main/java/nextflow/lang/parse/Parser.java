/*
 * Copyright 2026, Seqera Labs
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
package nextflow.lang.parse;

import static nextflow.lang.parse.TokenKind.*;

import java.math.BigInteger;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import nextflow.lang.ast.Arg;
import nextflow.lang.ast.AstDump;
import nextflow.lang.ast.Block;
import nextflow.lang.ast.ConfigFile;
import nextflow.lang.ast.ConfigStmt;
import nextflow.lang.ast.Decl;
import nextflow.lang.ast.Directive;
import nextflow.lang.ast.Expr;
import nextflow.lang.ast.Name;
import nextflow.lang.ast.Node;
import nextflow.lang.ast.Param;
import nextflow.lang.ast.ScriptFile;
import nextflow.lang.ast.Section;
import nextflow.lang.ast.Stmt;
import nextflow.lang.ast.TypeRef;
import nextflow.lang.diag.Diagnostic;
import nextflow.lang.diag.ErrorCode;
import nextflow.lang.diag.Label;
import nextflow.lang.source.SourceFile;
import nextflow.lang.source.Span;

/**
 * A recursive descent parser for scripts and config files, with Pratt parsing
 * for expressions, following {@code docs/reference/syntax.mdx}. Never throws on bad
 * input: it reports a diagnostic, puts an Error node where something could not
 * be parsed, and resynchronizes at the next statement or declaration.
 *
 * @author Ben Sherman <ben.sherman@seqera.io>
 */
public final class Parser {

    private static final String[] PROCESS_LABELS = {"input", "stage", "output", "topic", "when", "script", "exec", "shell", "stub"};
    private static final String[] WORKFLOW_LABELS = {"take", "main", "emit", "publish", "onComplete", "onError"};
    private static final String[] AGENT_LABELS = {"input", "output", "prompt"};
    private static final String TYPES_FLAG = "nextflow.enable.types";
    private static final String ENABLE_TYPES_HINT = "enable static typing with 'nextflow.enable.types = true' at the top of the script";
    private static final String UNTYPED_HINT = "remove 'nextflow.enable.types = true' to make the script untyped";
    private static final String ENTRY_SECTIONS = "'main:', 'publish:', 'onComplete:', and 'onError:'";

    private final SourceFile source;
    private final String text;
    private final Tokens tokens;
    private final TokenKind[] kinds;
    private final int[] starts;
    private final int[] ends;
    private final int last;

    private int pos;
    private int prevEnd;
    private int nextId;
    private int lastErrorOffset = -1;
    /**
     * Whether the script is typed ({@code nextflow.enable.types = true}),
     * fixed before its first declaration other than a feature flag. False in
     * config files, whose closures have only the Groovy-style forms.
     */
    private boolean typed = true;
    /** True in a config file, whose closures have only the Groovy-style types of Nextflow's config grammar. */
    private boolean config;
    /**
     * True in the output block and a {@code topic:} section, where {@code >>}
     * is the operator of a publish or topic statement.
     */
    private final List<Diagnostic> diagnostics = new ArrayList<>();

    private Parser(Tokens tokens) {
        this.source = tokens.source();
        this.text = source.text();
        this.tokens = tokens;
        this.kinds = tokens.kinds;
        this.starts = tokens.starts;
        this.ends = tokens.ends;
        this.last = tokens.count() - 1;
    }

    public static ParseResult<ScriptFile> parseScript(SourceFile source) {
        var parser = new Parser(Lexer.lex(source, true));
        var root = parser.script();
        return new ParseResult<>(root, parser.allDiagnostics());
    }

    public static ParseResult<ConfigFile> parseConfig(SourceFile source) {
        return parseConfig(Lexer.lex(source, false));
    }

    /** Parse a config file from its tokens, as produced by {@link Lexer#lex}. */
    public static ParseResult<ConfigFile> parseConfig(Tokens tokens) {
        var parser = new Parser(tokens);
        var root = parser.configFile();
        return new ParseResult<>(root, parser.allDiagnostics());
    }

    /** Parse a single expression that makes up the whole source. */
    static ParseResult<Expr> parseExpression(SourceFile source) {
        var parser = new Parser(Lexer.lex(source, false));
        parser.skipNls();
        var expr = parser.expr();
        parser.skipSeps();
        if (parser.cur() != EOF)
            parser.unexpected("end of expression", null);
        return new ParseResult<>(expr, parser.allDiagnostics());
    }

    private List<Diagnostic> allDiagnostics() {
        var all = new ArrayList<Diagnostic>(tokens.diagnostics());
        all.addAll(diagnostics);
        all.sort(Comparator.comparingInt(d -> d.span().start()));
        return all;
    }

    // ======================================================================
    // Scripts
    // ======================================================================

    private ScriptFile script() {
        var items = new ArrayList<Node>();
        skipNls();
        // the mode is fixed by the feature flags before the first other declaration or statement
        var modeFixed = false;
        var typesFlag = false;
        // flags are checked as they come; the other checks below run only if needed
        List<String> flags = null;
        var afterDecl = false;
        var hasStmts = false;
        var hasLegacyParams = false;
        while (cur() != EOF) {
            Node item;
            if (atWord("nextflow") && peek(1) == DOT) {
                var flag = featureFlag();
                if (flags == null)
                    flags = new ArrayList<>(2);
                checkFeatureFlag(flag, flags, afterDecl);
                typesFlag |= !modeFixed && enablesTypes(flag);
                item = flag;
            }
            else {
                if (!modeFixed) {
                    typed = typesFlag;
                    modeFixed = true;
                }
                if (atTopLevelStatement()) {
                    item = topLevelStatement();
                    if (item instanceof Decl.LegacyParam)
                        hasLegacyParams = afterDecl = true;
                    else
                        hasStmts = true;
                }
                else {
                    item = declaration();
                    afterDecl |= !(item instanceof Decl.Error);
                }
            }
            items.add(item);
            if (cur() == EOF)
                break;
            // an Error declaration already ends at the next declaration
            if (!atSep() && !(item instanceof Decl.Error)) {
                expectedSep("declaration");
                if (!atDeclStart())
                    items.add(syncDecl(start()));
            }
            skipSeps();
        }
        if (!modeFixed)
            typed = typesFlag;
        var decls = hasStmts ? topLevel(items) : asDecls(items);
        var hasParamsBlock = checkEntryDecls(decls);
        if (hasLegacyParams)
            checkLegacyParams(decls, hasParamsBlock);
        var id = id();
        return new ScriptFile(id, new Span(0, text.length()), source, tokens.shebang(), decls, tokens.comments(), nextId, typed);
    }

    /**
     * Whether a feature flag enables static typing: a
     * {@code nextflow.enable.types} flag whose value is not {@code false}
     * (a malformed value counts as enabled, to avoid a cascade).
     */
    private static boolean enablesTypes(Decl.FeatureFlag flag) {
        return flag.name().text().equals(TYPES_FLAG) && !(flag.value() instanceof Expr.BoolLit b && !b.value());
    }

    /**
     * Whether a statement starts here, at the top level: a token that can
     * start a statement and does not start a declaration.
     */
    private boolean atTopLevelStatement() {
        return switch (cur()) {
            case INCLUDE, PROCESS, ENUM, LBRACE -> false;
            // `def f(...)` and `def T f(...)` are functions, `def x = 1` and `def T x = 1` statements
            case DEF -> peek(1) == LPAREN || peek(1).isName() && switch (peek(2)) {
                case ASSIGN, COLON, NL, SEMI, EOF -> true;
                case IDENT, DOT, LT, LBRACKET -> !atLegacyFunction(pos + 1);
                default -> false;
            };
            case IDENT -> {
                if (atWord("nextflow") && peek(1) == DOT)
                    yield false;
                if (atWord("workflow") || atWord("record"))
                    yield peek(1) == DOT;
                if (atWord("params") || atWord("output"))
                    yield peek(1) != LBRACE;
                if (atWord("agent") && peek(1).isName())
                    yield false;
                yield !(atWord("import") && atLineStart()) && !atLegacyFunction(pos);
            }
            case IF, RETURN, ASSERT, TRY, THROW -> true;
            default -> canStartExpr(cur());
        };
    }

    /**
     * A statement at the top level, or a legacy param, {@code params.a.b = value},
     * which reuses the id of the assignment.
     */
    private Node topLevelStatement() {
        var stmt = statement();
        if (stmt instanceof Stmt.Assign a && a.op() == Stmt.AssignOp.ASSIGN && isParamsPath(a.target()))
            return new Decl.LegacyParam(a.id(), a.span(), a.target(), a.value());
        return stmt;
    }

    private static boolean isParamsPath(Expr e) {
        return e instanceof Expr.Property p && p.access() == Expr.Access.DOT && !p.name().isMissing()
            && (p.receiver() instanceof Expr.Ident i && i.name().equals("params") || isParamsPath(p.receiver()));
    }

    /**
     * The declarations of a script. A script of only statements is a code
     * snippet; statements mixed with declarations (a feature flag included)
     * are errors, as in Nextflow.
     */
    @SuppressWarnings("unchecked")
    private static List<Decl> asDecls(List<Node> items) {
        // without statements, every item is a declaration
        return (List<Decl>) (List<?>) items;
    }

    private List<Decl> topLevel(List<Node> items) {
        var hasDecls = false;
        var stmts = new ArrayList<Stmt>();
        for (var item : items) {
            if (item instanceof Stmt stmt)
                stmts.add(stmt);
            else
                hasDecls |= !(item instanceof Decl.Error);
        }
        var decls = new ArrayList<Decl>();
        if (!hasDecls) {
            var span = new Span(stmts.get(0).span().start(), stmts.get(stmts.size() - 1).span().end());
            var snippet = new Decl.Snippet(id(), span, new Block(id(), span, stmts));
            for (var item : items) {
                if (item == stmts.get(0))
                    decls.add(snippet);
                else if (item instanceof Decl decl)
                    decls.add(decl);
            }
            return decls;
        }
        var hint = typed
            ? "move it into the 'main:' section of a workflow, a process, or a function"
            : "move it into a workflow, a process, or a function; only a script without declarations can be a code snippet";
        for (var item : items) {
            if (item instanceof Stmt stmt) {
                if (!misspelledDeclaration(stmt))
                    error(ErrorCode.E0100, stmt.span(), "statements cannot be mixed with script declarations", "statement", hint);
                decls.add(new Decl.Error(id(), stmt.span()));
            }
            else {
                decls.add((Decl) item);
            }
        }
        return decls;
    }

    private static final List<String> DECLARATION_KEYWORDS =
        List.of("include", "process", "workflow", "agent", "record", "enum", "params", "output");

    /**
     * Reports a statement that is a call of a misspelled declaration keyword,
     * such as {@code proces FOO { ... }}, as a declaration with a typo.
     */
    private boolean misspelledDeclaration(Stmt stmt) {
        if (!(stmt instanceof Stmt.ExprStmt s && s.expr() instanceof Expr.Call c && c.receiver() == null))
            return false;
        var keyword = Suggestions.closest(c.name().text(), DECLARATION_KEYWORDS);
        if (keyword == null)
            return false;
        error(ErrorCode.E0100, c.name().span(), "expected a declaration, found identifier '" + c.name().text() + "'",
            "expected a declaration", Suggestions.hint(keyword));
        return true;
    }

    /**
     * Legacy params belong to untyped scripts, and cannot be mixed with the
     * params block.
     */
    private void checkLegacyParams(List<Decl> decls, boolean hasParamsBlock) {
        for (var decl : decls) {
            if (!(decl instanceof Decl.LegacyParam param))
                continue;
            if (typed)
                error(ErrorCode.E0116, param.span(), "legacy param declaration in a typed script", "legacy param",
                    "declare the param in the 'params' block, e.g. 'params { input: String }'; or " + UNTYPED_HINT);
            else if (hasParamsBlock)
                error(ErrorCode.E0110, param.span(), "legacy params cannot be mixed with the 'params' block", null,
                    "declare every param in the 'params' block");
        }
    }

    private Decl declaration() {
        switch (cur()) {
            case INCLUDE:
                return include();
            case DEF:
                return function();
            case PROCESS:
                return process();
            case ENUM:
                return enumType();
            case IDENT:
                if (atWord("nextflow") && peek(1) == DOT)
                    return featureFlag();
                if (atLegacyFunction(pos))
                    return function();
                if (atWord("workflow"))
                    return workflow();
                if (atWord("record"))
                    return recordType();
                if (atWord("params") && peek(1) == LBRACE)
                    return paramsBlock();
                if (atWord("output") && peek(1) == LBRACE)
                    return outputBlock();
                if (atWord("agent") && peek(1).isName())
                    return agent();
                break;
            default:
                break;
        }
        var start = start();
        if (atWord("import") && atLineStart()) {
            errorAtCur(ErrorCode.E0100, "'import' declarations are not supported", "import",
                "Groovy imports are not supported; use the fully qualified class name instead");
            return syncDecl(start);
        }
        var hint = "a declaration starts with 'include', 'def', 'process', 'workflow', 'agent', 'record', 'enum', 'params', or 'output'";
        errorAtCur(ErrorCode.E0100, "expected a declaration, found " + describeCur(), "expected a declaration", hint);
        return syncDecl(start);
    }

    /** Skip to the next declaration keyword at the start of a line. */
    private Decl.Error syncDecl(int start) {
        var depth = 0;
        if (cur() != EOF)
            depth = skipOne(depth);
        while (cur() != EOF) {
            if (depth == 0 && atLineStart() && atDeclStart())
                break;
            depth = skipOne(depth);
        }
        return new Decl.Error(id(), spanFrom(start));
    }

    private boolean atDeclStart() {
        return switch (cur()) {
            case INCLUDE, DEF, PROCESS, ENUM -> true;
            case IDENT -> (atWord("workflow") || atWord("record") || atWord("agent")) && peek(1) == IDENT
                || (atWord("workflow") || atWord("params") || atWord("output")) && peek(1) == LBRACE
                || atWord("nextflow") && peek(1) == DOT
                || atLegacyFunction(pos);
            default -> false;
        };
    }

    private boolean atLineStart() {
        return pos == 0 || kinds[pos - 1] == NL || kinds[pos - 1] == SEMI;
    }

    /**
     * {@code nextflow.enable.types = true}. The name and value are checked by
     * {@link #checkFeatureFlags}.
     */
    private Decl.FeatureFlag featureFlag() {
        var start = start();
        var first = pos;
        // the name is the source text, unless there is whitespace around a dot
        var contiguous = true;
        advance();
        var valid = true;
        while (cur() == DOT) {
            contiguous &= starts[pos] == prevEnd && ends[pos] == starts[pos + 1];
            advance();
            if (cur() != IDENT && !cur().isKeyword()) {
                unexpected("a feature flag name", null);
                valid = false;
                break;
            }
            advance();
        }
        Name name;
        if (!valid)
            name = Name.missing(start);
        else if (contiguous)
            name = new Name(spanFrom(start), text.substring(start, prevEnd));
        else {
            var path = new StringBuilder();
            for (var i = first; i < pos; i++)
                path.append(text, starts[i], ends[i]);
            name = new Name(spanFrom(start), path.toString());
        }
        Expr value;
        if (expect(ASSIGN)) {
            skipNls();
            value = expr();
        }
        else {
            value = new Expr.Error(id(), Span.at(errorOffset()));
        }
        return new Decl.FeatureFlag(id(), spanFrom(start), name, value);
    }

    /**
     * The feature flags of Nextflow: {@code dsl}, which must be {@code 2},
     * static typing, which makes the script typed, and Boolean flags that nf
     * accepts and ignores (or rejects at run time, see {@code Unsupported}).
     */
    private static final List<String> BOOLEAN_FLAGS = List.of("nextflow.enable.configProcessNamesValidation",
        "nextflow.enable.moduleBinaries", "nextflow.enable.strict", "nextflow.preview.recursion");
    private static final String DSL_FLAG = "nextflow.enable.dsl";

    /**
     * Feature flags come before any other declaration, each at most once.
     * Without {@code nextflow.enable.types = true}, the script is untyped.
     */
    private void checkFeatureFlag(Decl.FeatureFlag flag, List<String> seen, boolean afterDecl) {
        if (flag.name().isMissing() || flag.value() instanceof Expr.Error)
            return;
        var name = flag.name().text();
        var value = flag.value();
        if (name.equals(DSL_FLAG)) {
            if (!(value instanceof Expr.IntLit n && n.value() == 2)) {
                error(ErrorCode.E0113, value.span(), "unsupported value for feature flag '" + DSL_FLAG + "'",
                    "expected '2'", "remove the flag: DSL2 is the only syntax");
                return;
            }
        }
        else if (name.equals(TYPES_FLAG) || BOOLEAN_FLAGS.contains(name)) {
            if (!(value instanceof Expr.BoolLit)) {
                error(ErrorCode.E0113, value.span(), "feature flag '" + name + "' takes 'true' or 'false'",
                    "expected 'true' or 'false'", null);
                return;
            }
        }
        else {
            error(ErrorCode.E0113, flag.name().span(), "unknown feature flag '" + name + "'", null,
                "the feature flags are '" + TYPES_FLAG + "', '" + DSL_FLAG + "', '" + String.join("', '", BOOLEAN_FLAGS) + "'");
            return;
        }
        if (seen.contains(name)) {
            error(ErrorCode.E0113, flag.span(), "duplicate feature flag '" + name + "'", null, "remove it");
        }
        else if (afterDecl) {
            error(ErrorCode.E0113, flag.span(), "feature flag after a declaration", null,
                "move it to the top of the script, before any other declaration");
        }
        seen.add(name);
    }

    /**
     * The params block, entry workflow, and output block go together: the
     * params block and the output block need an entry workflow, the output
     * block needs a {@code publish:} section, and the reverse. Returns
     * whether there is a params block.
     */
    private boolean checkEntryDecls(List<Decl> decls) {
        Decl.Params params = null;
        Decl.UnnamedWorkflow entry = null;
        Decl.Output output = null;
        for (var decl : decls) {
            if (decl instanceof Decl.Params d && params == null)
                params = d;
            else if (decl instanceof Decl.UnnamedWorkflow d && entry == null)
                entry = d;
            else if (decl instanceof Decl.Output d && output == null)
                output = d;
        }
        var hint = "the entry workflow is the unnamed 'workflow { ... }'";
        if (params != null && entry == null)
            error(ErrorCode.E0110, params.span().prefix("params"), "'params' block without an entry workflow", null, hint);
        if (output != null && entry == null)
            error(ErrorCode.E0110, output.span().prefix("output"), "output block without an entry workflow", null, hint);
        if (entry == null)
            return params != null;
        if (output != null && entry.publish() == null)
            error(ErrorCode.E0110, output.span().prefix("output"), "output block without a 'publish:' section", null,
                "assign the workflow outputs in the 'publish:' section of the entry workflow");
        if (output == null && entry.publish() != null)
            error(ErrorCode.E0110, entry.publish().span().prefix("publish:"), "'publish:' section without an output block", null,
                "declare each workflow output in an 'output { ... }' block");
        return params != null;
    }

    private Decl.Include include() {
        var start = start();
        advance();
        var names = new ArrayList<Decl.IncludeName>();
        var open = pos;
        if (expectOpenBrace()) {
            skipNls();
            if (cur() == RBRACE)
                unexpected("a name to include", null);
            while (cur() != RBRACE && cur() != EOF) {
                var nameStart = start();
                var name = expectName("a name to include");
                Name alias = null;
                if (accept(AS))
                    alias = expectName("an alias");
                names.add(new Decl.IncludeName(id(), spanFrom(nameStart), name, alias));
                if (!endOfItem())
                    break;
            }
            expectClose(RBRACE, open);
        }
        Expr.StrLit from;
        if (expect(FROM))
            from = plainString("an include source");
        else
            from = new Expr.StrLit(id(), Span.at(prevEnd), "");
        return new Decl.Include(id(), spanFrom(start), names, from);
    }

    /**
     * {@code def name(params) -> Type { body }}, or the Groovy-style
     * {@code [def] Type name(params) { body }}, whose return type is kept
     * before the name ({@link Decl.Function#legacyReturnType()}).
     */
    private Decl.Function function() {
        var start = start();
        var def = accept(DEF);
        TypeRef returnType = null;
        if (!def || atLegacyTypeAfterDef()) {
            returnType = legacyType();
            legacyTypeInTypedScript(returnType, "write the return type after the parameters, e.g. 'def f(x: Integer) -> String'");
        }
        var name = expectName("a function name");
        var params = new ArrayList<Param>();
        var open = pos;
        if (expect(LPAREN)) {
            while (cur() != RPAREN && cur() != EOF && cur() != RBRACE) {
                params.add(functionParam());
                if (!accept(COMMA) || noTrailingComma("a parameter name"))
                    break;
            }
            expectClose(RPAREN, open);
        }
        if (returnType == null && accept(ARROW))
            returnType = type(TypeUse.ANNOTATION);
        var body = block();
        return new Decl.Function(id(), spanFrom(start), name, params, returnType, body);
    }

    /**
     * A function parameter: {@code name [: Type] [= value]}, or the
     * Groovy-style {@code [def] [Type] name [= value]}. {@code def} is
     * dropped. The params of an untyped script may omit their types.
     */
    private Param functionParam() {
        var start = start();
        var def = accept(DEF);
        TypeRef type = null;
        if (atLegacyTypeAfterDef()) {
            type = legacyType();
            legacyTypeInTypedScript(type, "write the type after the name, e.g. 'x: String'");
        }
        else if (!def) {
            return param(typed, true, "parameter");
        }
        var name = expectName("a parameter name");
        if (type == null && typed && !name.isMissing()) {
            error(ErrorCode.E0107, name.span(), "missing type for parameter '" + name.text() + "'",
                "expected ': Type'", "write '" + name.text() + ": Type'");
        }
        Expr value = null;
        if (accept(ASSIGN)) {
            skipNls();
            value = expr();
        }
        return new Param(id(), spanFrom(start), name, type, value);
    }

    private Decl.RecordType recordType() {
        var start = start();
        advance();
        var name = expectName("a record name");
        var fields = new ArrayList<Param>();
        var open = pos;
        if (expectOpenBrace()) {
            skipNls();
            if (cur() == RBRACE)
                unexpected("a record field", "a record has at least one field");
            while (cur() != RBRACE && cur() != EOF) {
                fields.add(param(true, false, "field"));
                if (!endOfItem())
                    break;
            }
            expectClose(RBRACE, open);
        }
        return new Decl.RecordType(id(), spanFrom(start), name, fields);
    }

    private Decl.EnumType enumType() {
        var start = start();
        advance();
        var name = expectName("an enum name");
        var constants = new ArrayList<Decl.EnumConstant>();
        var open = pos;
        if (expectOpenBrace()) {
            skipNls();
            if (cur() != IDENT)
                unexpected("an enum constant", null);
            while (cur() == IDENT) {
                var span = curSpan();
                advance();
                constants.add(new Decl.EnumConstant(id(), span, new Name(span, text(span))));
                if (accept(COMMA)) {
                    skipNls();
                    continue;
                }
                skipNls();
                if (cur() == IDENT)
                    unexpected("',' or '}'", "separate enum constants with ','");
                else
                    break;
            }
            expectClose(RBRACE, open);
        }
        return new Decl.EnumType(id(), spanFrom(start), name, constants);
    }

    // ---- workflow ---------------------------------------------------------

    /**
     * A named workflow, or the unnamed entry workflow, which has
     * {@code main:}, {@code publish:}, {@code onComplete:}, and
     * {@code onError:} sections instead of {@code take:}, {@code main:}, and
     * {@code emit:}.
     */
    private Decl workflow() {
        var start = start();
        advance();
        var entry = cur() == LBRACE;
        var name = entry ? null : expectName("a workflow name");
        Section.Take take = null;
        Section.Main main = null;
        Section.Emit emit = null;
        Section.Publish publish = null;
        Section.OnComplete onComplete = null;
        Section.OnError onError = null;
        var open = pos;
        if (expectOpenBrace()) {
            skipNls();
            // A body of only statements is an implicit 'main:' section.
            var implicitMain = false;
            if (cur() != RBRACE && cur() != EOF && !atLabelLike()) {
                var body = sectionBody(WORKFLOW_LABELS);
                main = new Section.Main(id(), body.span(), body);
                implicitMain = true;
            }
            var rank = 0;
            while (cur() != RBRACE && cur() != EOF) {
                if (implicitMain && atLabelLike()) {
                    var stmts = main.body().stmts();
                    var span = stmts.isEmpty() ? main.span() : stmts.get(0).span();
                    error(ErrorCode.E0110, span, "statements before the first section must be in a 'main:' section",
                        "expected 'main:' before this statement",
                        "'main:' may be omitted only when it is the only section of a workflow");
                    implicitMain = false;
                }
                if (!atLabelLike()) {
                    unexpected("a section label or '}'", null);
                    syncStmt();
                    skipSeps();
                    continue;
                }
                var labelStart = start();
                var label = word();
                var labelRank = switch (label) {
                    case "take" -> 1;
                    case "main" -> 2;
                    case "emit" -> 3;
                    case "publish" -> 4;
                    case "onComplete" -> 5;
                    case "onError" -> 6;
                    default -> 0;
                };
                if (labelRank == 0) {
                    unknownSection(label, WORKFLOW_LABELS, entry ? ENTRY_SECTIONS.replace(" and ", " or ") : "'take:', 'main:', or 'emit:'");
                    continue;
                }
                var misplaced = entry ? label.equals("take") || label.equals("emit") : labelRank >= 4;
                if (misplaced)
                    misplacedSection(label, entry);
                else
                    checkSectionOrder(label, labelRank, rank, labelStart, entry
                        ? "entry workflow sections are " + ENTRY_SECTIONS + ", in that order"
                        : "workflow sections are 'take:', 'main:', and 'emit:', in that order");
                var duplicate = labelRank == rank;
                rank = Math.max(rank, labelRank);
                sectionLabel();
                Section section = switch (label) {
                    case "take" -> takeSection(labelStart);
                    case "main" -> new Section.Main(id(), Span.at(labelStart), nonEmptySectionBody(WORKFLOW_LABELS, label));
                    case "emit" -> emitSection(labelStart);
                    case "publish" -> publishSection(labelStart);
                    case "onComplete" -> new Section.OnComplete(id(), Span.at(labelStart), nonEmptySectionBody(WORKFLOW_LABELS, label));
                    default -> new Section.OnError(id(), Span.at(labelStart), nonEmptySectionBody(WORKFLOW_LABELS, label));
                };
                section = withSpan(section, spanFrom(labelStart));
                if (duplicate || misplaced)
                    continue;
                // TODO(java21): pattern switch
                if (section instanceof Section.Take s)
                    take = take == null ? s : take;
                else if (section instanceof Section.Main s)
                    main = main == null ? s : main;
                else if (section instanceof Section.Emit s)
                    emit = emit == null ? s : emit;
                else if (section instanceof Section.Publish s)
                    publish = publish == null ? s : publish;
                else if (section instanceof Section.OnComplete s)
                    onComplete = onComplete == null ? s : onComplete;
                else if (section instanceof Section.OnError s)
                    onError = onError == null ? s : onError;
            }
            expectClose(RBRACE, open);
        }
        if (main == null && emit != null) {
            // `emit:` without `main:`, as in Nextflow
            var at = Span.at(emit.span().start());
            main = new Section.Main(id(), at, new Block(id(), at, List.of()));
        }
        else if (main == null) {
            error(ErrorCode.E0110, name == null || name.isMissing() ? Span.at(start) : name.span(), "workflow is missing a 'main:' section",
                null, entry ? "the entry workflow has " + ENTRY_SECTIONS + " sections, in that order"
                    : "a workflow body has 'take:', 'main:', and 'emit:' sections, in that order");
            main = new Section.Main(id(), Span.at(prevEnd), new Block(id(), Span.at(prevEnd), List.of()));
        }
        if (entry)
            return new Decl.UnnamedWorkflow(id(), spanFrom(start), main, publish, onComplete, onError);
        return new Decl.Workflow(id(), spanFrom(start), name, take, main, emit);
    }

    /**
     * {@code take:} or {@code emit:} in the entry workflow, or
     * {@code publish:}, {@code onComplete:}, or {@code onError:} in a named
     * workflow.
     */
    private void misplacedSection(String label, boolean entry) {
        var span = new Span(start(), ends[pos + 1]);
        if (entry) {
            error(ErrorCode.E0108, span, "'" + label + ":' is not allowed in the entry workflow", "expected " + ENTRY_SECTIONS.replace(" and ", " or "),
                label.equals("take") ? "declare the params of the entry workflow in a 'params' block"
                    : "assign the outputs of the entry workflow in its 'publish:' section");
        }
        else {
            error(ErrorCode.E0108, span, "'" + label + ":' is not allowed in a named workflow", "expected 'take:', 'main:', or 'emit:'",
                label.equals("publish") ? "only the entry workflow, 'workflow { ... }', publishes outputs: use 'emit:' in a named workflow"
                    : "only the entry workflow, 'workflow { ... }', has 'onComplete:' and 'onError:' sections");
        }
    }

    /**
     * The assignments of a {@code publish:} section, {@code name = value} or
     * {@code name: Type = value}.
     */
    private Section.Publish publishSection(int labelStart) {
        var outputs = new ArrayList<Param>();
        if (cur() == RBRACE || cur() == EOF || atLabel())
            unexpected("a workflow output", null);
        while (cur() != RBRACE && cur() != EOF && !atLabel()) {
            var start = start();
            var name = expectName("a workflow output name");
            TypeRef type = null;
            if (!name.isMissing() && accept(COLON))
                type = type(TypeUse.ANNOTATION);
            Expr value;
            if (cur() == ASSIGN) {
                advance();
                skipNls();
                value = expr();
            }
            else {
                if (!name.isMissing())
                    unexpected("'='", "a publish statement assigns a workflow output: 'name = value'");
                value = new Expr.Error(id(), Span.at(errorOffset()));
            }
            outputs.add(new Param(id(), spanFrom(start), name, type, value));
            if (!endOfItem())
                break;
        }
        return new Section.Publish(id(), spanFrom(labelStart), outputs);
    }

    private Section.Take takeSection(int labelStart) {
        var params = new ArrayList<Param>();
        if (cur() == RBRACE || cur() == EOF || atLabel())
            unexpected("a workflow input", null);
        while (cur() != RBRACE && cur() != EOF && !atLabel()) {
            var take = param(typed, false, "input");
            if (!typed && take.type() != null)
                typedError(take.span(), "input", "workflow", "write the name alone");
            params.add(take);
            if (!endOfItem())
                break;
        }
        return new Section.Take(id(), spanFrom(labelStart), params);
    }

    private Section.Emit emitSection(int labelStart) {
        var outputs = outputs(false);
        if (!typed && outputs.named() != null) {
            for (var output : outputs.named())
                if (output.type() != null)
                    typedError(output.span(), "emit", "workflow", "write 'name = value'");
        }
        if (outputs.named() == null)
            return new Section.EmitValue(id(), spanFrom(labelStart), outputs.value());
        return new Section.EmitNamed(id(), spanFrom(labelStart), outputs.named());
    }

    /**
     * The items of {@code emit:} or {@code output:}: either one expression
     * ({@code value}), or named outputs ({@code named}, null otherwise).
     */
    private record Outputs(Expr value, List<Param> named) {}

    /**
     * The items of {@code emit:} or {@code output:}, one per line:
     * {@code name: Type = value}, {@code name = value}, {@code name: Type},
     * a bare name, or an expression, which must then be the only item. A name
     * without a value refers to the variable of the same name.
     */
    private Outputs outputs(boolean processOutput) {
        var what = processOutput ? "output" : "emit";
        var items = new ArrayList<Node>();
        if (cur() == RBRACE || cur() == EOF || atLabel())
            unexpected("a " + what, null);
        while (cur() != RBRACE && cur() != EOF && !atLabel()) {
            // `stdout()` and `tuple(a, b)` are output functions; `stdout emit: out` and `tuple val(a), path(b)` qualifiers
            // a process output is typed here (a typed process or an agent)
            if (processOutput && cur() == IDENT && commandArgAt(1) && isOutputQualifier(word())) {
                legacyLine("output", "a process output is an expression, or 'name: Type = value' lines");
                items.add(new Expr.Error(id(), Span.at(prevEnd)));
            }
            else if (cur() == IDENT && (peek(1) == COLON || peek(1) == ASSIGN)) {
                var start = start();
                var name = name();
                TypeRef type = null;
                if (accept(COLON))
                    type = type(TypeUse.ANNOTATION);
                Expr value;
                if (accept(ASSIGN)) {
                    skipNls();
                    value = expr();
                }
                else {
                    value = new Expr.Ident(id(), name.span(), name.text());
                }
                items.add(new Param(id(), spanFrom(start), name, type, value));
            }
            else {
                items.add(expr());
            }
            if (!endOfItem())
                break;
        }
        if (items.isEmpty())
            return new Outputs(new Expr.Error(id(), Span.at(errorOffset())), null);
        if (items.size() == 1 && items.get(0) instanceof Expr value)
            return new Outputs(value, null);
        var named = new ArrayList<Param>();
        for (var item : items) {
            // TODO(java21): pattern switch
            if (item instanceof Param p)
                named.add(p);
            else if (item instanceof Expr.Ident i)
                named.add(new Param(id(), i.span(), new Name(i.span(), i.name()), null, i));
            else if (!(item instanceof Expr.Error))
                error(ErrorCode.E0100, item.span(), "every " + what + " must be named when there are several",
                    "not named", "write 'name = value'");
        }
        return new Outputs(null, named);
    }

    // ---- params and output blocks -----------------------------------------

    /** {@code params { name: Type = default }} */
    private Decl.Params paramsBlock() {
        var start = start();
        advance();
        var params = new ArrayList<Param>();
        var open = pos;
        if (expectOpenBrace()) {
            skipNls();
            while (cur() != RBRACE && cur() != EOF) {
                params.add(param(true, true, "param"));
                if (!endOfItem())
                    break;
            }
            expectClose(RBRACE, open);
        }
        return new Decl.Params(id(), spanFrom(start), params);
    }

    /**
     * {@code output { name: Type { directives } }}. In the output block, a
     * {@code >>} is the operator of a publish statement.
     */
    private Decl.Output outputBlock() {
        var start = start();
        advance();
        var outputs = new ArrayList<Decl.WorkflowOutput>();
        var open = pos;
        if (expectOpenBrace()) {
            skipNls();
            while (cur() != RBRACE && cur() != EOF) {
                outputs.add(workflowOutput());
                if (!endOfItem())
                    break;
            }
            expectClose(RBRACE, open);
        }
        return new Decl.Output(id(), spanFrom(start), outputs);
    }

    private Decl.WorkflowOutput workflowOutput() {
        var start = start();
        var name = expectName("a workflow output name");
        TypeRef type = null;
        if (!name.isMissing() && accept(COLON))
            type = type(TypeUse.ANNOTATION);
        var directives = new ArrayList<Decl.OutputDirective>();
        var open = pos;
        if (!name.isMissing() && expectOpenBrace()) {
            directives.addAll(outputDirectives(true));
            expectClose(RBRACE, open);
        }
        return new Decl.WorkflowOutput(id(), spanFrom(start), name, type, directives);
    }

    /**
     * The directives of a workflow output, after its '{', up to '}'.
     * {@code index { ... }} holds directives of its own.
     */
    private List<Decl.OutputDirective> outputDirectives(boolean allowIndex) {
        var directives = new ArrayList<Decl.OutputDirective>();
        skipNls();
        while (cur() != RBRACE && cur() != EOF) {
            if (allowIndex && atWord("index") && peek(1) == LBRACE) {
                var start = start();
                advance();
                var open = pos;
                advance();
                var index = outputDirectives(false).stream().map(d -> (Directive) d).toList();
                expectClose(RBRACE, open);
                directives.add(new Decl.OutputIndex(id(), spanFrom(start), index));
            }
            else {
                var directive = command(allowIndex ? "an output directive" : "an index directive", false);
                if (directive != null)
                    directives.add(directive);
            }
            if (!endOfItem())
                break;
        }
        return directives;
    }

    // ---- process ----------------------------------------------------------

    private Decl.Process process() {
        var start = start();
        advance();
        var name = expectName("a process name");
        var directives = new ArrayList<Directive>();
        Section.Inputs input = null;
        Section.Stage stage = null;
        Section.Output output = null;
        Section.Topic topic = null;
        Section.When when = null;
        Section.Body body = null;
        Section.Stub stub = null;
        var open = pos;
        if (expectOpenBrace()) {
            skipNls();
            while (cur() != RBRACE && cur() != EOF && !atSectionEnd(PROCESS_LABELS)) {
                if (cur() != IDENT || peek(1) == ASSIGN) {
                    body = implicitScript(!directives.isEmpty());
                    break;
                }
                var directive = directive();
                if (directive != null)
                    directives.add(directive);
                if (!endOfItem())
                    break;
            }
            var rank = 0;
            // `output:` and `topic:` may also follow the script and stub, if they are not before it
            var outputsFirst = false;
            while (cur() != RBRACE && cur() != EOF) {
                if (!atLabelLike()) {
                    unexpected("a section label or '}'", null);
                    syncStmt();
                    skipSeps();
                    continue;
                }
                var labelStart = start();
                var label = word();
                var labelRank = switch (label) {
                    case "input" -> 1;
                    case "stage" -> 2;
                    case "output" -> 3;
                    case "topic" -> 4;
                    case "when" -> 5;
                    case "script", "exec", "shell" -> 6;
                    case "stub" -> 7;
                    default -> 0;
                };
                if (labelRank == 0) {
                    unknownSection(label, PROCESS_LABELS, "'input:', 'stage:', 'output:', 'topic:', 'script:', 'exec:', or 'stub:'");
                    continue;
                }
                if (labelRank == 3 || labelRank == 4) {
                    if (rank >= 6 && !outputsFirst)
                        labelRank += 5;
                    else
                        outputsFirst = true;
                }
                checkSectionOrder(label, labelRank, rank, labelStart,
                    "process sections are 'input:', 'stage:', 'output:', 'topic:', 'when:', 'script:' or 'exec:', and 'stub:', in that order;"
                        + " 'output:' and 'topic:' may instead follow the script and stub");
                var duplicate = labelRank == rank;
                rank = Math.max(rank, labelRank);
                if (label.equals("when"))
                    warning(ErrorCode.W0100, new Span(labelStart, ends[pos + 1]), "the 'when:' section is deprecated", "deprecated",
                        "check the condition in the calling workflow, e.g. with 'filter'");
                else if (label.equals("shell"))
                    warning(ErrorCode.W0100, new Span(labelStart, ends[pos + 1]), "the 'shell:' section is deprecated", "deprecated",
                        "use 'script:', with '${...}' for the values of the process");
                else if (!typed && (label.equals("stage") || label.equals("topic")))
                    error(ErrorCode.E0117, new Span(labelStart, ends[pos + 1]), "the '" + label + ":' section is not supported in an untyped process",
                        "typed syntax", ENABLE_TYPES_HINT + (label.equals("stage")
                            ? ", or stage the inputs with qualifier options such as 'stageAs:'"
                            : ", or send the outputs to a topic with the 'topic:' option of an output"));
                sectionLabel();
                Section section = switch (label) {
                    case "input" -> typed ? inputSection(labelStart) : legacyInputSection(labelStart);
                    case "stage" -> stageSection(labelStart);
                    case "output" -> typed ? outputSection(labelStart, false) : legacyOutputSection(labelStart);
                    case "topic" -> topicSection(labelStart);
                    case "when" -> {
                        var condition = expr();
                        endOfItem();
                        yield new Section.When(id(), spanFrom(labelStart), condition);
                    }
                    case "script" -> new Section.Script(id(), Span.at(labelStart), nonEmptySectionBody(PROCESS_LABELS, label));
                    case "shell" -> new Section.Shell(id(), Span.at(labelStart), nonEmptySectionBody(PROCESS_LABELS, label));
                    case "stub" -> new Section.Stub(id(), Span.at(labelStart), nonEmptySectionBody(PROCESS_LABELS, label));
                    default -> new Section.Exec(id(), Span.at(labelStart), nonEmptySectionBody(PROCESS_LABELS, label));
                };
                section = withSpan(section, spanFrom(labelStart));
                if (duplicate)
                    continue;
                // TODO(java21): pattern switch
                if (section instanceof Section.Inputs s)
                    input = input == null ? s : input;
                else if (section instanceof Section.Stage s)
                    stage = stage == null ? s : stage;
                else if (section instanceof Section.Output s)
                    output = output == null ? s : output;
                else if (section instanceof Section.Topic s)
                    topic = topic == null ? s : topic;
                else if (section instanceof Section.When s)
                    when = when == null ? s : when;
                else if (section instanceof Section.Body s)
                    body = body == null ? s : body;
                else if (section instanceof Section.Stub s)
                    stub = stub == null ? s : stub;
            }
            expectClose(RBRACE, open);
        }
        if (body == null) {
            error(ErrorCode.E0110, name.isMissing() ? Span.at(start) : name.span(), "process is missing a 'script:' or 'exec:' section",
                null, "a process body has directives, then 'input:', 'stage:', 'output:', 'topic:', 'script:' or 'exec:', and 'stub:' sections");
            body = new Section.Script(id(), Span.at(prevEnd), new Block(id(), Span.at(prevEnd), List.of()));
        }
        return new Decl.Process(id(), spanFrom(start), name, directives, input, stage, output, topic, when, body, stub);
    }

    /**
     * {@code agent name { ... }}: directives, then {@code input:},
     * {@code output:}, and {@code prompt:} sections, in that order. The
     * inputs and outputs are typed in any script, as in Nextflow.
     */
    private Decl.Agent agent() {
        var start = start();
        advance();
        var name = expectName("an agent name");
        var directives = new ArrayList<Directive>();
        Section.Input input = null;
        Section.Output output = null;
        Section.Prompt prompt = null;
        var open = pos;
        if (expectOpenBrace()) {
            skipNls();
            while (cur() != RBRACE && cur() != EOF && !atSectionEnd(AGENT_LABELS)) {
                var directive = directive();
                if (directive != null)
                    directives.add(directive);
                if (!endOfItem())
                    break;
            }
            var rank = 0;
            while (cur() != RBRACE && cur() != EOF) {
                if (!atLabelLike()) {
                    unexpected("a section label or '}'", null);
                    syncStmt();
                    skipSeps();
                    continue;
                }
                var labelStart = start();
                var label = word();
                var labelRank = switch (label) {
                    case "input" -> 1;
                    case "output" -> 2;
                    case "prompt" -> 3;
                    default -> 0;
                };
                if (labelRank == 0) {
                    unknownSection(label, AGENT_LABELS, "'input:', 'output:', or 'prompt:'");
                    continue;
                }
                checkSectionOrder(label, labelRank, rank, labelStart, "agent sections are 'input:', 'output:', and 'prompt:', in that order");
                var duplicate = labelRank == rank;
                rank = Math.max(rank, labelRank);
                sectionLabel();
                // the inputs and outputs of an agent are typed, also in an untyped script
                Section section = switch (label) {
                    case "input" -> inputSection(labelStart);
                    case "output" -> outputSection(labelStart, true);
                    default -> new Section.Prompt(id(), Span.at(labelStart), nonEmptySectionBody(AGENT_LABELS, label));
                };
                section = withSpan(section, spanFrom(labelStart));
                if (duplicate)
                    continue;
                // TODO(java21): pattern switch
                if (section instanceof Section.Input s)
                    input = input == null ? s : input;
                else if (section instanceof Section.Output s)
                    output = output == null ? s : output;
                else if (section instanceof Section.Prompt s)
                    prompt = prompt == null ? s : prompt;
            }
            expectClose(RBRACE, open);
        }
        if (prompt == null) {
            error(ErrorCode.E0110, name.isMissing() ? Span.at(start) : name.span(), "agent is missing a 'prompt:' section",
                null, "an agent body has directives, then 'input:', 'output:', and 'prompt:' sections");
            prompt = new Section.Prompt(id(), Span.at(prevEnd), new Block(id(), Span.at(prevEnd), List.of()));
        }
        return new Decl.Agent(id(), spanFrom(start), name, directives, input, output, prompt);
    }

    /**
     * A process body without section labels, which is an implicit
     * {@code script:}. It must be a single statement, without directives
     * before it. Returns null if a section label follows: then the
     * statements were misplaced before the sections.
     */
    private Section.Script implicitScript(boolean afterDirectives) {
        var firstSpan = curSpan();
        var found = describeCur();
        var hint = cur() == STRING || cur() == STRING_START
            ? "write the script in a 'script:' section"
            : "statements belong in the 'script:' or 'exec:' section";
        var body = sectionBody(PROCESS_LABELS);
        if (cur() != RBRACE && cur() != EOF) {
            error(ErrorCode.E0100, firstSpan, "expected a directive, found " + found, "expected a directive", hint);
            return null;
        }
        if (afterDirectives) {
            error(ErrorCode.E0110, body.span(), "the 'script:' or 'exec:' label is required when other sections are present",
                "expected 'script:' or 'exec:' before this", "write 'script:' or 'exec:' on the line before the script");
        }
        else if (body.stmts().size() > 1) {
            error(ErrorCode.E0110, body.span(), "the 'script:' or 'exec:' label is required when the body has several statements",
                "expected 'script:' or 'exec:' before this", "a process body without labels is a single statement, the script");
        }
        return new Section.Script(id(), body.span(), body);
    }

    /**
     * {@code output:} as {@code emit:}. Several outputs warn, as in Nextflow:
     * a process call has a single result.
     */
    private Section.Output outputSection(int labelStart, boolean agent) {
        var outputs = outputs(true);
        if (outputs.named() == null)
            return new Section.OutputValue(id(), spanFrom(labelStart), outputs.value());
        var labelSpan = new Span(labelStart, labelStart + "output:".length());
        if (outputs.named().size() > 1 && agent)
            error(ErrorCode.E0406, labelSpan, "agent with several outputs", "several outputs",
                "an agent has one output: combine them into a record, e.g. 'record(a: a, b: b)'");
        else if (outputs.named().size() > 1)
            warning(ErrorCode.W0400, labelSpan, "process with several outputs", "several outputs",
                "a process should have one output: combine them into a record, e.g. 'record(a: a, b: b)'");
        return new Section.OutputNamed(id(), spanFrom(labelStart), outputs.named());
    }

    /**
     * A line of process qualifiers in a typed process: one E0116 for the
     * line, which is skipped.
     */
    private void legacyLine(String what, String hint) {
        var start = start();
        syncStmt();
        error(ErrorCode.E0116, new Span(start, prevEnd), "legacy process " + what + " in a typed process", "legacy " + what,
            hint + "; or " + UNTYPED_HINT);
    }

    /**
     * Whether the token at {@code offset}, on the line of a name or property,
     * starts the arguments of a call without parentheses: a token that can
     * start an expression but not continue one.
     */
    private boolean commandArgAt(int offset) {
        return switch (peek(offset)) {
            case IDENT, FROM, PROCESS, INTEGER, FLOAT, STRING, STRING_START, TRUE, FALSE, NULL, NOT, TILDE, NEW -> true;
            default -> peek(offset).isMemberName() && peek(offset + 1) == COLON;
        };
    }

    /** The qualifiers of the outputs of an untyped process, which a typed process does not have. */
    private static boolean isOutputQualifier(String word) {
        return switch (word) {
            case "val", "path", "file", "env", "eval", "stdout", "tuple" -> true;
            default -> false;
        };
    }

    /**
     * The {@code input:} of an untyped process: one qualifier per line,
     * {@code val x}, {@code path(x, stageAs: 'a/*')}, {@code tuple val(a), path(b)},
     * or a bare qualifier such as {@code stdin}.
     */
    private Section.LegacyInput legacyInputSection(int labelStart) {
        var inputs = new ArrayList<Directive>();
        if (cur() == RBRACE || cur() == EOF || atLabel())
            unexpected("a process input", null);
        while (cur() != RBRACE && cur() != EOF && !atLabel()) {
            if (cur() == IDENT && peek(1) == COLON
                || (atWord("record") || atWord("tuple")) && peek(1) == LPAREN && peek(2).isName() && peek(3) == COLON) {
                typedLine("input", "process", "write a qualifier, e.g. 'val x' or 'path x'");
            }
            else {
                var input = command("a process input", true);
                if (input != null)
                    inputs.add(input);
            }
            if (!endOfItem())
                break;
        }
        return new Section.LegacyInput(id(), spanFrom(labelStart), inputs);
    }

    /**
     * The {@code output:} of an untyped process, as {@link #legacyInputSection}:
     * {@code path '*.txt', emit: txt}, or a bare qualifier such as {@code stdout}.
     */
    private Section.OutputLegacy legacyOutputSection(int labelStart) {
        var outputs = new ArrayList<Directive>();
        if (cur() == RBRACE || cur() == EOF || atLabel())
            unexpected("a process output", null);
        while (cur() != RBRACE && cur() != EOF && !atLabel()) {
            if (cur() == IDENT && (peek(1) == COLON || peek(1) == ASSIGN)) {
                typedLine("output", "process", "write a qualifier, e.g. 'val x' or \"path '*.txt', emit: txt\"");
            }
            else {
                var output = command("a process output", true);
                if (output != null)
                    outputs.add(output);
            }
            if (!endOfItem())
                break;
        }
        return new Section.OutputLegacy(id(), spanFrom(labelStart), outputs);
    }

    /** A typed line in an untyped process: one E0117 for the line, which is skipped. */
    private void typedLine(String what, String where, String hint) {
        var start = start();
        syncStmt();
        typedError(new Span(start, prevEnd), what, where, hint);
    }

    private void typedError(Span span, String what, String where, String hint) {
        error(ErrorCode.E0117, span, "typed " + what + " in an untyped " + where, "typed " + what, ENABLE_TYPES_HINT + ", or " + hint);
    }

    /** A directive, or null if the statement is not one. */
    private Directive directive() {
        return command("a directive", true);
    }

    /**
     * A command ({@code name args} or {@code name(args)}), or null if the
     * statement is not one.
     *
     * @param allowBare whether a name alone is a command without arguments
     */
    private Directive command(String what, boolean allowBare) {
        var start = start();
        if (cur() != IDENT) {
            String hint;
            if (what.equals("a stage call"))
                hint = "a 'stage:' section holds 'stageAs', 'env', and 'stdin' calls";
            else if (cur() == STRING || cur() == STRING_START)
                hint = "write the script in a 'script:' section";
            else if (cur() == DEF || cur() == IF)
                hint = "statements belong in the 'script:' or 'exec:' section";
            else
                hint = null;
            errorAtCur(ErrorCode.E0100, "expected " + what + ", found " + describeCur(), "expected " + what, hint);
            syncStmt();
            return null;
        }
        var name = name();
        var args = new ArrayList<Arg>();
        if (cur() == LBRACKET) {
            // Nextflow parses `shell ['a', 'b']` as an index expression, `shell['a', 'b']`
            var hint = name.text().equals("shell")
                ? "write the words as several arguments, e.g. \"shell '/bin/bash', '-eu'\""
                : "put the list in parentheses, e.g. \"" + name.text() + "([...])\"";
            errorAtCur(ErrorCode.E0100, "a list cannot be the first argument of " + what + " without parentheses",
                "parsed as an index expression", hint);
        }
        if (cur() == LPAREN) {
            var open = pos;
            var parenStart = start();
            advance();
            var list = args(RPAREN);
            expectClose(RPAREN, open);
            if (atStmtEnd() || cur() == LBRACE) {
                args.addAll(list);
                if (cur() == LBRACE)
                    args.add(closure(true));
            }
            else if (list.size() == 1 && list.get(0) instanceof Expr first) {
                // `cpus (2) * x`: the parentheses start the first argument
                var paren = new Expr.Paren(id(), spanFrom(parenStart), first);
                args.add(binaryFrom(selectors(paren), 1));
                while (accept(COMMA)) {
                    skipNls();
                    args.add(arg());
                }
            }
            else {
                args.addAll(list);
                unexpected("end of directive", "only a single parenthesized expression can start a directive argument");
            }
        }
        else if (atStmtEnd()) {
            // a bare directive, such as `debug`, is a directive without arguments
            if (!allowBare)
                errorAtCur(ErrorCode.E0100, "expected a value for call '" + name.text() + "'", "expected a value", null);
        }
        else {
            args.add(arg());
            while (accept(COMMA)) {
                skipNls();
                args.add(arg());
            }
        }
        checkNamedArgs(args);
        return new Directive(id(), spanFrom(start), name, args);
    }

    /**
     * The calls of a {@code stage:} section, written as commands, like
     * directives: {@code stageAs reads, 'x.fq'} is {@code stageAs(reads, 'x.fq')}.
     */
    private Section.Stage stageSection(int labelStart) {
        var calls = new ArrayList<Expr.Call>();
        if (cur() == RBRACE || cur() == EOF || atLabel())
            unexpected("a stage call", "the 'stage:' section cannot be empty");
        while (cur() != RBRACE && cur() != EOF && !atLabel()) {
            var command = command("a stage call", false);
            if (command != null)
                calls.add(new Expr.Call(command.id(), command.span(), null, Expr.Access.DOT, command.name(), command.args(), null));
            if (!endOfItem())
                break;
        }
        return new Section.Stage(id(), spanFrom(labelStart), calls);
    }

    /**
     * The statements of a {@code topic:} section, {@code value >> 'name'}. In
     * this section, a {@code >>} is the operator of a topic statement.
     */
    private Section.Topic topicSection(int labelStart) {
        var topics = new ArrayList<Expr.Binary>();
        if (cur() == RBRACE || cur() == EOF || atLabel())
            unexpected("a topic statement", "the 'topic:' section cannot be empty");
        while (cur() != RBRACE && cur() != EOF && !atLabel()) {
            var value = expr();
            if (value instanceof Expr.Binary b && b.op() == Expr.BinaryOp.RIGHT_SHIFT)
                topics.add(b);
            else if (!(value instanceof Expr.Error))
                error(ErrorCode.E0100, value.span(), "expected a topic statement", "not a topic statement",
                    "a topic statement sends a value to a topic, e.g. \"value >> 'versions'\"");
            if (!endOfItem())
                break;
        }
        return new Section.Topic(id(), spanFrom(labelStart), topics);
    }

    private Section.Input inputSection(int labelStart) {
        var inputs = new ArrayList<Section.InputDecl>();
        if (cur() == RBRACE || cur() == EOF || atLabel())
            unexpected("a process input", null);
        while (cur() != RBRACE && cur() != EOF && !atLabel()) {
            if (cur() == IDENT && !(atWord("record") || atWord("tuple")) && peek(1) == LPAREN || cur() == IDENT && commandArgAt(1)) {
                legacyLine("input", "a process input is 'name: Type', or 'tuple(...)' / 'record(...)' of them");
            }
            else if ((atWord("record") || atWord("tuple")) && peek(1) == LPAREN) {
                var start = start();
                var kind = atWord("record") ? Section.DestructureKind.RECORD : Section.DestructureKind.TUPLE;
                advance();
                var open = pos;
                advance();
                var fields = new ArrayList<Param>();
                while (cur() != RPAREN && cur() != EOF && cur() != RBRACE) {
                    fields.add(param(true, false, "input"));
                    if (!accept(COMMA))
                        break;
                }
                expectClose(RPAREN, open);
                inputs.add(new Section.Destructure(id(), spanFrom(start), kind, fields));
            }
            else {
                inputs.add(param(true, false, "input"));
            }
            if (!endOfItem())
                break;
        }
        return new Section.Input(id(), spanFrom(labelStart), inputs);
    }

    // ---- sections ---------------------------------------------------------

    /** IDENT ':' NL (or end of file): a section label. */
    private boolean atLabel() {
        return cur() == IDENT && peek(1) == COLON && (peek(2) == NL || peek(2) == EOF);
    }

    /**
     * IDENT ':' at the start of a statement in a body: a label, possibly
     * misplaced.
     */
    private boolean atLabelLike() {
        return cur() == IDENT && peek(1) == COLON;
    }

    /**
     * A label, or a known label word followed by ':' on the same line as its
     * content.
     */
    private boolean atSectionEnd(String[] labels) {
        if (atLabel())
            return true;
        if (!atLabelLike())
            return false;
        for (var label : labels) {
            if (atWord(label))
                return true;
        }
        return false;
    }

    /** Consume a section label. Its content must start on the next line. */
    private void sectionLabel() {
        var labelSpan = new Span(start(), ends[pos + 1]);
        advance();
        advance();
        if (cur() != NL && cur() != EOF && cur() != RBRACE) {
            error(ErrorCode.E0111, labelSpan, "section label '" + text(labelSpan) + "' must be on its own line",
                null, "start the section on the next line");
        }
        skipNls();
    }

    /** @param valid the labels allowed here, as the label of the diagnostic */
    private void unknownSection(String label, String[] labels, String valid) {
        var span = new Span(start(), ends[pos + 1]);
        String hint = switch (label) {
            case "input", "stage", "output", "topic", "when", "script", "exec", "shell", "stub" -> "'" + label + ":' is a process section";
            case "take", "main", "emit", "publish", "onComplete", "onError" -> "'" + label + ":' is a workflow section";
            case "prompt" -> "'prompt:' is an agent section";
            default -> null;
        };
        error(ErrorCode.E0108, span, "unknown section label '" + label + ":'", "expected " + valid, hint);
        advance();
        advance();
        skipSeps();
        while (cur() != RBRACE && cur() != EOF && !atLabel()) {
            syncStmt();
            skipSeps();
        }
    }

    private void checkSectionOrder(String label, int labelRank, int rank, int labelStart, String hint) {
        var span = new Span(labelStart, ends[pos + 1]);
        if (labelRank == rank)
            error(ErrorCode.E0109, span, "duplicate section '" + label + ":'", null, hint);
        else if (labelRank < rank)
            error(ErrorCode.E0109, span, "section '" + label + ":' is out of order", null, hint);
    }

    /** The statements of a section, up to the next label or '}'. */
    private Block sectionBody(String[] labels) {
        var start = prevEnd;
        var stmts = statements(labels, false);
        var span = stmts.isEmpty() ? Span.at(start) : new Span(stmts.get(0).span().start(), stmts.get(stmts.size() - 1).span().end());
        return new Block(id(), span, stmts);
    }

    /** The statements of a section that must have at least one. */
    private Block nonEmptySectionBody(String[] labels, String label) {
        var body = sectionBody(labels);
        if (body.stmts().isEmpty())
            unexpected("a statement", "the '" + label + ":' section cannot be empty");
        return body;
    }

    /**
     * Sections are built before their span is known; records are immutable, so
     * copy with the final span.
     */
    private static Section withSpan(Section section, Span span) {
        // TODO(java21): pattern switch
        if (section instanceof Section.Take s)
            return new Section.Take(s.id(), span, s.params());
        if (section instanceof Section.Main s)
            return new Section.Main(s.id(), span, s.body());
        if (section instanceof Section.EmitValue s)
            return new Section.EmitValue(s.id(), span, s.value());
        if (section instanceof Section.EmitNamed s)
            return new Section.EmitNamed(s.id(), span, s.outputs());
        if (section instanceof Section.OnComplete s)
            return new Section.OnComplete(s.id(), span, s.body());
        if (section instanceof Section.OnError s)
            return new Section.OnError(s.id(), span, s.body());
        if (section instanceof Section.Prompt s)
            return new Section.Prompt(s.id(), span, s.body());
        if (section instanceof Section.Publish s)
            return new Section.Publish(s.id(), span, s.outputs());
        if (section instanceof Section.Input s)
            return new Section.Input(s.id(), span, s.inputs());
        if (section instanceof Section.LegacyInput s)
            return new Section.LegacyInput(s.id(), span, s.inputs());
        if (section instanceof Section.OutputLegacy s)
            return new Section.OutputLegacy(s.id(), span, s.outputs());
        if (section instanceof Section.Stage s)
            return new Section.Stage(s.id(), span, s.calls());
        if (section instanceof Section.OutputValue s)
            return new Section.OutputValue(s.id(), span, s.value());
        if (section instanceof Section.OutputNamed s)
            return new Section.OutputNamed(s.id(), span, s.outputs());
        if (section instanceof Section.When s)
            return new Section.When(s.id(), span, s.condition());
        if (section instanceof Section.Shell s)
            return new Section.Shell(s.id(), span, s.body());
        if (section instanceof Section.Topic s)
            return new Section.Topic(s.id(), span, s.topics());
        if (section instanceof Section.Script s)
            return new Section.Script(s.id(), span, s.body());
        if (section instanceof Section.Exec s)
            return new Section.Exec(s.id(), span, s.body());
        if (section instanceof Section.Stub s)
            return new Section.Stub(s.id(), span, s.body());
        throw new IllegalArgumentException(section.toString());
    }

    // ---- shared declarations ----------------------------------------------

    /** {@code name [: type] [= value]}. */
    private Param param(boolean typeRequired, boolean allowDefault, String what) {
        var start = start();
        // the message is built only on error
        var name = cur().isName() ? checkReserved(name()) : expectName("a " + what + " name");
        TypeRef type = null;
        if (cur() == COLON) {
            if (config)
                typeAnnotationInConfig();
            advance();
            type = type(TypeUse.ANNOTATION);
        }
        else if (typeRequired && !name.isMissing()) {
            error(ErrorCode.E0107, name.span(), "missing type for " + what + " '" + name.text() + "'",
                "expected ': Type'", "write '" + name.text() + ": Type'");
        }
        Expr value = null;
        if (allowDefault && accept(ASSIGN)) {
            skipNls();
            value = expr();
        }
        return new Param(id(), spanFrom(start), name, type, value);
    }

    // ======================================================================
    // Statements
    // ======================================================================

    private Block block() {
        var start = start();
        var open = pos;
        if (!expectOpenBrace())
            return new Block(id(), Span.at(prevEnd), List.of());
        var stmts = statements(null, false);
        expectClose(RBRACE, open);
        return new Block(id(), spanFrom(start), stmts);
    }

    /**
     * Statements up to '}' or end of file. In a section ({@code labels} not
     * null), also up to the next section label. In the body of a trailing
     * closure ({@code stmtLabels}), a statement may have labels.
     */
    private List<Stmt> statements(String[] labels, boolean stmtLabels) {
        var stmts = new ArrayList<Stmt>();
        skipNls();
        while (cur() != RBRACE && cur() != EOF) {
            if (labels != null && atSectionEnd(labels))
                break;
            var stmt = stmtLabels && cur().isName() && peek(1) == COLON ? labeled() : statement();
            stmts.add(stmt);
            if (atStmtEnd()) {
                skipSeps();
                continue;
            }
            String hint = null;
            if (endsWithCallee(stmt) && commandArgAt(0))
                hint = "a call without parentheses must be a statement of its own: write 'f(x)'";
            expectedSep("statement", hint);
            var start = start();
            syncStmt();
            stmts.add(new Stmt.Error(id(), spanFrom(start)));
            skipSeps();
        }
        return stmts;
    }

    /**
     * True if a statement ends with a value that would be the callee of a
     * command, such as {@code x = f} or {@code return f}.
     */
    private static boolean endsWithCallee(Stmt stmt) {
        // TODO(java21): pattern switch
        Expr value = null;
        if (stmt instanceof Stmt.Assign s)
            value = s.value();
        else if (stmt instanceof Stmt.VarDecl s)
            value = s.init();
        else if (stmt instanceof Stmt.Return s)
            value = s.value();
        return value instanceof Expr.Ident || value instanceof Expr.Property;
    }

    /**
     * {@code label: stmt}, where the statement may be on the next line and
     * may have labels of its own.
     */
    private Stmt.Labeled labeled() {
        var start = start();
        var label = name();
        advance();
        skipNls();
        Stmt stmt;
        if (cur().isName() && peek(1) == COLON) {
            stmt = labeled();
        }
        else if (atStmtEnd()) {
            unexpected("a statement", "a label must be followed by a statement");
            stmt = new Stmt.Error(id(), Span.at(errorOffset()));
        }
        else {
            stmt = statement();
        }
        return new Stmt.Labeled(id(), spanFrom(start), label, stmt);
    }

    private Stmt statement() {
        return switch (cur()) {
            case IDENT -> atLegacyDecl() ? legacyDecl() : exprOrAssign();
            case LPAREN -> peek(1).isName() && peek(2) == COMMA ? multiAssign() : exprOrAssign();
            case DEF -> varDecl();
            case IF -> ifStmt();
            case RETURN -> returnStmt();
            case ASSERT -> assertStmt();
            case TRY -> tryStmt();
            case THROW -> throwStmt();
            default -> {
                if (cur() == LBRACE && atLineStart() && pos > 0 && kinds[pos - 1] == NL) {
                    errorAtCur(ErrorCode.E0102, "a '{' at the start of a line does not belong to the previous line",
                        null, "move '{' to the end of the previous line");
                }
                yield exprOrAssign();
            }
        };
    }

    private Stmt exprOrAssign() {
        var start = start();
        var target = expr();
        if (cur() == GT && adjacent(1, GT) && adjacent(2, GE)) {
            var opSpan = new Span(starts[pos], ends[pos + 2]);
            error(ErrorCode.E0009, opSpan, "unsupported operator '>>>='", null, UNSIGNED_SHIFT_HINT);
            advance();
            advance();
            advance();
            skipNls();
            expr();
            return new Stmt.ExprStmt(id(), spanFrom(start), new Expr.Error(id(), spanFrom(start)));
        }
        var op = assignOp();
        if (op == null) {
            if ((target instanceof Expr.Ident || target instanceof Expr.Property) && commandArgAt(0))
                target = commandCall(target);
            return new Stmt.ExprStmt(id(), spanFrom(start), target);
        }
        if (op == Stmt.AssignOp.RIGHT_SHIFT)
            advance();
        advance();
        skipNls();
        var value = expr();
        if (target instanceof Expr.Paren p && p.expr() instanceof Expr.Paren q && q.expr() instanceof Expr.Ident) {
            error(ErrorCode.E0106, target.span(), "nested parentheses are not allowed in a multiple assignment", "nested parentheses",
                "write the names in one pair of parentheses, e.g. '(a, b) = value'");
        }
        else if (!(target instanceof Expr.Ident || target instanceof Expr.Property || target instanceof Expr.Index || target instanceof Expr.Error)) {
            error(ErrorCode.E0106, target.span(), "invalid assignment target", "cannot assign to this",
                "the target of an assignment must be a name, a property, or an index expression");
        }
        return new Stmt.Assign(id(), spanFrom(start), target, op, value);
    }

    /**
     * A call without parentheses, {@code name args} or {@code a.b args}, as
     * the statement {@code println 'x'}: the same node as {@code name(args)}.
     */
    private Expr.Call commandCall(Expr callee) {
        var args = new ArrayList<Arg>();
        args.add(arg());
        while (accept(COMMA)) {
            skipNls();
            args.add(arg());
        }
        checkNamedArgs(args);
        // the call takes the id of the callee, which it replaces, so that ids stay dense
        var span = spanFrom(callee.span().start());
        // TODO(java21): pattern switch
        if (callee instanceof Expr.Property p)
            return new Expr.Call(p.id(), span, p.receiver(), p.access(), p.name(), args, null);
        if (callee instanceof Expr.Ident i)
            return new Expr.Call(i.id(), span, null, Expr.Access.DOT, new Name(i.span(), i.name()), args, null);
        throw new IllegalArgumentException("not a callee: " + callee);
    }

    /** {@code (a, b) = value}. */
    private Stmt.MultiAssign multiAssign() {
        var start = start();
        var open = pos;
        advance();
        var targets = new ArrayList<Expr.Ident>();
        while (true) {
            skipNls();
            var name = expectName("a variable name");
            if (!name.isMissing())
                targets.add(new Expr.Ident(id(), name.span(), name.text()));
            if (!accept(COMMA))
                break;
        }
        skipNls();
        expectClose(RPAREN, open);
        Expr value;
        if (accept(ASSIGN)) {
            skipNls();
            value = expr();
        }
        else {
            unexpected("'='", "a multiple assignment assigns the components of a tuple: '(a, b) = value'");
            value = new Expr.Error(id(), Span.at(errorOffset()));
        }
        return new Stmt.MultiAssign(id(), spanFrom(start), targets, value);
    }

    private Stmt.VarDecl varDecl() {
        var start = start();
        advance();
        if (atLegacyTypeAfterDef())
            return legacyDecl(start);
        var names = new ArrayList<Param>();
        var tuple = false;
        if (cur() == LPAREN) {
            tuple = true;
            var open = pos;
            advance();
            while (cur() != RPAREN && cur() != EOF && cur() != RBRACE) {
                names.add(param(false, false, "variable"));
                if (!accept(COMMA) || noTrailingComma("a variable name"))
                    break;
            }
            expectClose(RPAREN, open);
            if (names.size() == 1 && !names.get(0).name().isMissing()) {
                var name = names.get(0).name();
                error(ErrorCode.E0100, name.span(), "a destructuring declaration needs two or more names", "only one name",
                    "declare a single variable with 'def " + name.text() + " = ...'");
            }
        }
        else {
            names.add(param(false, false, "variable"));
        }
        Expr init = null;
        if (accept(ASSIGN)) {
            skipNls();
            init = expr();
        }
        else if (tuple || cur() == LPAREN) {
            var hint = cur() == LPAREN
                ? "functions can only be declared at the top level"
                : "a destructuring declaration requires a value";
            unexpected("'='", hint);
            init = new Expr.Error(id(), Span.at(errorOffset()));
        }
        return new Stmt.VarDecl(id(), spanFrom(start), names, tuple, init);
    }

    /**
     * At a statement that starts with an identifier: whether it is a
     * Groovy-style declaration, {@code Type name}, where the type is a
     * primitive or a capitalized name, possibly qualified by capitalized
     * names ({@code Map.Entry}), with type arguments and array dimensions.
     * Decided by the next token, then the first character, then a scan of
     * the type, so that {@code println x} and {@code a < b} cost two token
     * reads. A type qualified by a lowercase name ({@code java.util.Date d})
     * needs {@code def}: telling it from {@code a.b c} would take a scan at
     * every statement that starts with {@code a.b}.
     */
    private boolean atLegacyDecl() {
        switch (kinds[pos + 1]) {
            case IDENT:
                return isTypeName(pos);
            case LT, LBRACKET:
                if (!isTypeName(pos))
                    return false;
                break;
            case DOT:
                if (!isCapitalized(pos))
                    return false;
                break;
            default:
                return false;
        }
        var i = scanLegacyType(pos);
        return i >= 0 && kinds[i] == IDENT;
    }

    /**
     * After {@code def}, or at a function parameter: whether a Groovy-style
     * type and a name follow, as in {@code def String x} or
     * {@code def a.b.C f()}. Scans only if the next token can continue a type.
     */
    private boolean atLegacyTypeAfterDef() {
        return switch (peek(1)) {
            case IDENT, DOT, LT, LBRACKET -> {
                var i = scanLegacyType(pos);
                yield i >= 0 && kinds[i].isName();
            }
            default -> false;
        };
    }

    /**
     * At the top level: whether a Groovy-style function starts at token
     * {@code i}, {@code Type name(}, where the type may be qualified by
     * lowercase names ({@code java.util.Date f()}).
     */
    private boolean atLegacyFunction(int i) {
        i = scanLegacyType(i);
        return i >= 0 && kinds[i] == IDENT && kinds[i + 1] == LPAREN;
    }

    /**
     * The index after a Groovy-style type at token {@code i}, or -1: a
     * primitive or a class name, possibly qualified ({@code a.b.C}), with
     * type arguments and array dimensions ({@code []}). The scan stops at
     * the first token that cannot be part of the type.
     */
    private int scanLegacyType(int i) {
        if (kinds[i] != IDENT)
            return -1;
        while (kinds[i + 1] == DOT && kinds[i + 2] == IDENT)
            i += 2;
        if (!isTypeName(i))
            return -1;
        i = scanTypeArgs(i + 1);
        return i < 0 ? -1 : scanDims(i);
    }

    /** The index after the type arguments ({@code <A, B<C>>}), if any, at token {@code i}, or -1. */
    private int scanTypeArgs(int i) {
        if (kinds[i] != LT)
            return i;
        var depth = 0;
        do {
            switch (kinds[i]) {
                case LT -> depth++;
                case GT -> depth--;
                case IDENT, DOT, COMMA, QUESTION -> {}
                default -> {
                    return -1;
                }
            }
            i++;
        } while (depth > 0);
        return i;
    }

    /** The index after the array dimensions ({@code [] []}) at token {@code i}. */
    private int scanDims(int i) {
        while (kinds[i] == LBRACKET && kinds[i + 1] == RBRACKET)
            i += 2;
        return i;
    }

    /**
     * Whether token {@code i} names a type in a Groovy-style declaration: a
     * capitalized name or a primitive type name, read without allocating.
     */
    private boolean isTypeName(int i) {
        if (isCapitalized(i))
            return true;
        var s = starts[i];
        return switch (ends[i] - s) {
            case 3 -> text.startsWith("int", s);
            case 4 -> text.startsWith("long", s) || text.startsWith("byte", s) || text.startsWith("char", s);
            case 5 -> text.startsWith("short", s) || text.startsWith("float", s);
            case 6 -> text.startsWith("double", s);
            case 7 -> text.startsWith("boolean", s);
            default -> false;
        };
    }

    private boolean isCapitalized(int i) {
        var c = text.charAt(starts[i]);
        return c >= 'A' && c <= 'Z';
    }

    private Stmt.VarDecl legacyDecl() {
        return legacyDecl(start());
    }

    /**
     * The Groovy-style declaration {@code [def] Type name [= value]} from the
     * type, where {@code start} is that of {@code def} if it was written.
     */
    private Stmt.VarDecl legacyDecl(int start) {
        var type = legacyType();
        var name = expectName("a variable name");
        if (typed && !(type instanceof TypeRef.Error))
            legacyTypeInTypedScript(type, legacyDeclHint(start, type, name));
        var param = new Param(id(), spanFrom(type.span().start()), name, type, null);
        Expr init = null;
        if (accept(ASSIGN)) {
            skipNls();
            init = expr();
        }
        return new Stmt.VarDecl(id(), spanFrom(start), List.of(param), false, init);
    }

    private String legacyDeclHint(int start, TypeRef type, Name name) {
        if (name.isMissing() || !(type instanceof TypeRef.Named named))
            return "write 'def name: Type'";
        var typeName = named.name().text();
        // `FOO ch` is a declaration in Nextflow too, not a call
        if (start == type.span().start() && named.args().isEmpty() && typeName.equals(typeName.toUpperCase()))
            return "write 'def " + name.text() + ": " + typeName + "', or call the process with parentheses, '" + typeName + "(" + name.text() + ")'";
        return "write 'def " + name.text() + ": " + AstDump.type(type) + "'";
    }

    /** Reports a Groovy-style type in a typed script (E0116). */
    private void legacyTypeInTypedScript(TypeRef type, String hint) {
        if (typed && !(type instanceof TypeRef.Error))
            error(ErrorCode.E0116, type.span(), "legacy type annotation in a typed script", "legacy type", hint + "; or " + UNTYPED_HINT);
    }

    private Stmt.If ifStmt() {
        var start = start();
        advance();
        var open = pos;
        Expr cond;
        if (expect(LPAREN)) {
            cond = expr();
            expectClose(RPAREN, open);
        }
        else {
            cond = new Expr.Error(id(), Span.at(errorOffset()));
        }
        var then = statementOrBlock();
        Stmt.ElseBranch orElse = null;
        if (cur() == ELSE || (cur() == NL && peek(1) == ELSE)) {
            skipNls();
            advance();
            orElse = cur() == IF ? ifStmt() : statementOrBlock();
        }
        return new Stmt.If(id(), spanFrom(start), cond, then, orElse);
    }

    /**
     * The body of {@code if}, {@code else}, {@code try}, or {@code catch}: a
     * braced block, or a single statement on the same line or the next, as a
     * block with that statement. A '{' on the next line is reported and
     * accepted.
     */
    private Block statementOrBlock() {
        if (cur() == LBRACE || (cur() == NL && peek(1) == LBRACE))
            return block();
        if (cur() == NL)
            advance();
        if (atStmtEnd() || cur() == ELSE || cur() == CATCH) {
            unexpected("a statement", null);
            return new Block(id(), Span.at(prevEnd), List.of());
        }
        var stmt = statement();
        return new Block(id(), stmt.span(), List.of(stmt));
    }

    /** {@code assert cond} or {@code assert cond : message}. */
    private Stmt.Assert assertStmt() {
        var start = start();
        advance();
        var cond = expr();
        Expr message = null;
        if (cur() == COLON || (cur() == NL && peek(1) == COLON)) {
            skipNls();
            advance();
            skipNls();
            message = expr();
        }
        return new Stmt.Assert(id(), spanFrom(start), cond, message);
    }

    /** {@code try body} followed by zero or more {@code catch} clauses. */
    private Stmt.Try tryStmt() {
        var start = start();
        advance();
        var body = statementOrBlock();
        var catches = new ArrayList<Stmt.Catch>();
        while (cur() == CATCH || (cur() == NL && peek(1) == CATCH)) {
            skipNls();
            catches.add(catchClause());
        }
        return new Stmt.Try(id(), spanFrom(start), body, catches);
    }

    /**
     * {@code catch (e) body}, {@code catch (e: T1 | T2) body}, or the legacy
     * {@code catch (T1 | T2 e) body}.
     */
    private Stmt.Catch catchClause() {
        var start = start();
        advance();
        var open = pos;
        Param variable = null;
        var types = new ArrayList<TypeRef>();
        if (expect(LPAREN)) {
            if (cur() == IDENT && (peek(1) == IDENT || peek(1) == PIPE || peek(1) == DOT || peek(1) == LT)) {
                catchTypes(types);
                variable = catchVariable();
            }
            else {
                variable = catchVariable();
                if (cur() == COLON) {
                    if (config)
                        typeAnnotationInConfig();
                    advance();
                    catchTypes(types);
                }
            }
            expectClose(RPAREN, open);
        }
        if (variable == null)
            variable = new Param(id(), Span.at(errorOffset()), Name.missing(errorOffset()), null, null);
        var body = statementOrBlock();
        return new Stmt.Catch(id(), spanFrom(start), variable, types, body);
    }

    private Param catchVariable() {
        var name = expectName("a variable name");
        return new Param(id(), name.span(), name, null, null);
    }

    private void catchTypes(List<TypeRef> types) {
        do {
            types.add(type(TypeUse.CATCH));
        } while (accept(PIPE));
    }

    /** {@code throw value}. */
    private Stmt.Throw throwStmt() {
        var start = start();
        advance();
        var value = expr();
        return new Stmt.Throw(id(), spanFrom(start), value);
    }

    private Stmt.Return returnStmt() {
        var start = start();
        advance();
        Expr value = null;
        if (!atStmtEnd())
            value = expr();
        return new Stmt.Return(id(), spanFrom(start), value);
    }

    /** The assignment operator at the current token, or null. */
    private Stmt.AssignOp assignOp() {
        return switch (cur()) {
            case ASSIGN -> Stmt.AssignOp.ASSIGN;
            case PLUS_ASSIGN -> Stmt.AssignOp.ADD;
            case MINUS_ASSIGN -> Stmt.AssignOp.SUB;
            case STAR_ASSIGN -> Stmt.AssignOp.MUL;
            case SLASH_ASSIGN -> Stmt.AssignOp.DIV;
            case PERCENT_ASSIGN -> Stmt.AssignOp.MOD;
            case POWER_ASSIGN -> Stmt.AssignOp.POWER;
            case AMP_ASSIGN -> Stmt.AssignOp.BIT_AND;
            case PIPE_ASSIGN -> Stmt.AssignOp.BIT_OR;
            case CARET_ASSIGN -> Stmt.AssignOp.BIT_XOR;
            case SHL_ASSIGN -> Stmt.AssignOp.LEFT_SHIFT;
            case ELVIS_ASSIGN -> Stmt.AssignOp.ELVIS;
            case GT -> adjacent(1, GE) ? Stmt.AssignOp.RIGHT_SHIFT : null;
            default -> null;
        };
    }

    // ======================================================================
    // Expressions
    // ======================================================================

    Expr expr() {
        return binary(1);
    }

    private Expr binary(int minLevel) {
        return binaryFrom(unary(), minLevel);
    }

    private static final int POWER_LEVEL = Expr.BinaryOp.POWER.precedence;
    private static final String UNSIGNED_SHIFT_HINT = "unsigned right shift is not supported: use '>>'";

    /**
     * The Pratt loop: extend {@code left} with infix operators of level
     * {@code minLevel} or higher.
     */
    private Expr binaryFrom(Expr left, int minLevel) {
        var start = left.span().start();
        while (true) {
            continueBefore();
            var kind = cur();
            var level = infixLevel();
            if (level == 0 || level < minLevel)
                return left;
            var opSpan = curSpan();
            var shift = shiftLength();
            if (shift > 0) {
                opSpan = new Span(starts[pos], ends[pos + shift - 1]);
                for (int i = 0; i < shift; i++)
                    advance();
                skipNls();
                var right = binary(level + 1);
                if (shift == 3) {
                    error(ErrorCode.E0009, opSpan, "unsupported operator '>>>'", null, UNSIGNED_SHIFT_HINT);
                    left = new Expr.Error(id(), spanFrom(start));
                }
                else {
                    left = new Expr.Binary(id(), spanFrom(start), Expr.BinaryOp.RIGHT_SHIFT, left, right);
                }
                checkChained(level, opSpan);
                continue;
            }
            if (kind == QUESTION) {
                advance();
                skipNls();
                var then = expr();
                continueBefore();
                Expr orElse;
                if (expect(COLON)) {
                    skipNls();
                    orElse = binary(1);
                }
                else {
                    orElse = new Expr.Error(id(), Span.at(errorOffset()));
                }
                left = new Expr.Ternary(id(), spanFrom(start), left, then, orElse);
                continue;
            }
            if (kind == AS) {
                advance();
                skipNls();
                var type = type(TypeUse.CAST);
                left = new Expr.Cast(id(), spanFrom(start), left, type);
                continue;
            }
            if (kind == INSTANCEOF || kind == NOT_INSTANCEOF) {
                advance();
                skipNls();
                var type = type(TypeUse.CAST);
                left = new Expr.InstanceOf(id(), spanFrom(start), left, type, kind == NOT_INSTANCEOF);
                checkChained(level, opSpan);
                continue;
            }
            var op = binaryOp(kind);
            advance();
            skipNls();
            var right = binary(kind == ELVIS ? level : level + 1);
            left = new Expr.Binary(id(), spanFrom(start), op, left, right);
            checkChained(level, opSpan);
        }
    }

    /**
     * Report a non-associative operator that follows another of the same
     * level: comparisons, and a range next to a range or shift.
     */
    private void checkChained(int level, Span opSpan) {
        continueBefore();
        if (infixLevel() != level)
            return;
        if (level == Expr.BinaryOp.RANGE.precedence && !text(opSpan).startsWith("..") && cur() != RANGE && cur() != RANGE_EXCLUSIVE)
            return;
        if (!isNonAssociative(level))
            return;
        var shift = shiftLength();
        var span = shift > 0 ? new Span(starts[pos], ends[pos + shift - 1]) : curSpan();
        var d = error(ErrorCode.E0103, span, "operator '" + text(span) + "' cannot be chained with '" + text(opSpan) + "'",
            null, "add parentheses to group the operands");
        addSecondary(d, new Label(opSpan, "previous operator"));
    }

    /** The binding power of the current infix operator, counting {@code >>}, or 0. */
    private int infixLevel() {
        if (cur() == GT) {
            // `>>=` and `>>>=` are assignments
            if (adjacent(1, GE) || (adjacent(1, GT) && adjacent(2, GE)))
                return 0;
            if (adjacent(1, GT))
                return Expr.BinaryOp.RIGHT_SHIFT.precedence;
        }
        return infixLevel(cur());
    }

    /**
     * The number of adjacent '>' tokens of a shift operator at the current
     * token: 2 for {@code >>}, 3 for {@code >>>}, or 0.
     */
    private int shiftLength() {
        if (cur() != GT || !adjacent(1, GT))
            return 0;
        return adjacent(2, GT) ? 3 : 2;
    }

    /**
     * Whether the token at {@code offset} has this kind and directly follows
     * the token before it, without space.
     */
    private boolean adjacent(int offset, TokenKind kind) {
        return peek(offset) == kind && ends[pos + offset - 1] == starts[pos + offset];
    }

    /** Binding power of an infix operator (1 is lowest), or 0. */
    static int infixLevel(TokenKind kind) {
        return switch (kind) {
            case QUESTION, ELVIS -> 1;
            case OR -> 2;
            case AND -> 3;
            case PIPE -> 4;
            case CARET -> 5;
            case AMP -> 6;
            case REGEX_FIND, REGEX_MATCH -> 7;
            case EQ, NE, SPACESHIP -> 8;
            case LT, LE, GT, GE, IN, NOT_IN, INSTANCEOF, NOT_INSTANCEOF -> 9;
            case AS -> 10;
            case RANGE, RANGE_EXCLUSIVE, SHL -> 11;
            case PLUS, MINUS -> 12;
            case STAR, SLASH, PERCENT -> 13;
            case POWER -> POWER_LEVEL;
            default -> 0;
        };
    }

    private static boolean isNonAssociative(int level) {
        return level == 7 || level == 8 || level == 9 || level == 11;
    }

    private static Expr.BinaryOp binaryOp(TokenKind kind) {
        return switch (kind) {
            case ELVIS -> Expr.BinaryOp.ELVIS;
            case OR -> Expr.BinaryOp.OR;
            case AND -> Expr.BinaryOp.AND;
            case PIPE -> Expr.BinaryOp.BIT_OR;
            case CARET -> Expr.BinaryOp.BIT_XOR;
            case AMP -> Expr.BinaryOp.BIT_AND;
            case REGEX_FIND -> Expr.BinaryOp.FIND;
            case REGEX_MATCH -> Expr.BinaryOp.MATCH;
            case EQ -> Expr.BinaryOp.EQ;
            case NE -> Expr.BinaryOp.NE;
            case SPACESHIP -> Expr.BinaryOp.COMPARE;
            case LT -> Expr.BinaryOp.LT;
            case LE -> Expr.BinaryOp.LE;
            case GT -> Expr.BinaryOp.GT;
            case GE -> Expr.BinaryOp.GE;
            case IN -> Expr.BinaryOp.IN;
            case NOT_IN -> Expr.BinaryOp.NOT_IN;
            case RANGE -> Expr.BinaryOp.RANGE;
            case RANGE_EXCLUSIVE -> Expr.BinaryOp.RANGE_EXCLUSIVE;
            case SHL -> Expr.BinaryOp.LEFT_SHIFT;
            case PLUS -> Expr.BinaryOp.ADD;
            case MINUS -> Expr.BinaryOp.SUB;
            case STAR -> Expr.BinaryOp.MUL;
            case SLASH -> Expr.BinaryOp.DIV;
            case PERCENT -> Expr.BinaryOp.MOD;
            case POWER -> Expr.BinaryOp.POWER;
            default -> throw new IllegalArgumentException(kind.name());
        };
    }

    /** Rule P2: skip a newline if the next token cannot start a statement. */
    private void continueBefore() {
        if (cur() == NL && continuesBefore(peek(1)))
            advance();
    }

    private static boolean continuesBefore(TokenKind kind) {
        return switch (kind) {
            case DOT, SAFE_DOT, SPREAD_DOT, QUESTION, COLON, ELVIS, STAR, SLASH, PERCENT, EQ, NE, SPACESHIP,
                 REGEX_FIND, REGEX_MATCH, LT, LE, GT, GE, AND, OR, PIPE, AMP, CARET, RANGE, RANGE_EXCLUSIVE, SHL,
                 IN, NOT_IN, INSTANCEOF, NOT_INSTANCEOF, AS -> true;
            default -> false;
        };
    }

    /**
     * A prefix operator and its operand: {@code !} and {@code ~} bind tighter
     * than {@code **}, {@code -} and {@code +} looser, so {@code -2 ** 2} is
     * {@code -(2 ** 2)}.
     */
    private Expr unary() {
        var kind = cur();
        if (kind != NOT && kind != TILDE && kind != MINUS && kind != PLUS)
            return postfix();
        var start = start();
        var op = switch (kind) {
            case NOT -> Expr.UnaryOp.NOT;
            case TILDE -> Expr.UnaryOp.BIT_NOT;
            case MINUS -> Expr.UnaryOp.NEG;
            default -> Expr.UnaryOp.POS;
        };
        advance();
        skipNls();
        Expr operand;
        if (kind == NOT || kind == TILDE)
            operand = unary();
        else if (kind == MINUS && cur() == INTEGER && !selectorFollows(1))
            operand = binaryFrom(intLiteral(true), POWER_LEVEL);
        else
            operand = binary(POWER_LEVEL);
        return new Expr.Unary(id(), spanFrom(start), op, operand);
    }

    /**
     * Whether the token at {@code offset} (possibly after a newline) starts a
     * selector.
     */
    private boolean selectorFollows(int offset) {
        var kind = peek(offset);
        if (kind == NL)
            kind = peek(offset + 1);
        return kind == DOT || kind == SAFE_DOT || kind == SPREAD_DOT || peek(offset) == LBRACKET;
    }

    private Expr postfix() {
        if (cur().isName()) {
            var start = start();
            var name = name();
            // in a script, a Groovy keyword as a reference or call name is reported by the resolver
            if (config)
                checkGroovyKeyword(name);
            if (cur() == LPAREN || cur() == LBRACE)
                return selectors(call(start, null, Expr.Access.DOT, name));
            checkUnderscore(name);
            return selectors(new Expr.Ident(id(), name.span(), name.text()));
        }
        return selectors(primary());
    }

    /** Member access, calls on members, and indexing after {@code e}. */
    private Expr selectors(Expr e) {
        var start = e.span().start();
        while (true) {
            if (cur() == NL && (peek(1) == DOT || peek(1) == SAFE_DOT || peek(1) == SPREAD_DOT))
                advance();
            switch (cur()) {
                case DOT, SAFE_DOT, SPREAD_DOT -> {
                    var access = cur() == DOT ? Expr.Access.DOT : cur() == SAFE_DOT ? Expr.Access.SAFE : Expr.Access.SPREAD;
                    advance();
                    skipNls();
                    Name name;
                    if (cur().isMemberName()) {
                        name = name();
                    }
                    else if (cur() == STRING) {
                        name = nameOrString();
                    }
                    else {
                        var hint = cur().isKeyword() ? "'" + word() + "' is a reserved keyword and cannot be a member name" : null;
                        unexpected("a member name", hint);
                        name = Name.missing(errorOffset());
                    }
                    if (cur() == LPAREN || cur() == LBRACE)
                        e = call(start, e, access, name);
                    else
                        e = new Expr.Property(id(), spanFrom(start), e, access, name);
                }
                case LBRACKET -> {
                    var open = pos;
                    advance();
                    var index = expr();
                    expectClose(RBRACKET, open);
                    e = new Expr.Index(id(), spanFrom(start), e, index);
                }
                case LPAREN -> {
                    var open = pos;
                    advance();
                    var args = args(RPAREN);
                    expectClose(RPAREN, open);
                    checkNamedArgs(args);
                    e = new Expr.Invoke(id(), spanFrom(start), e, args);
                }
                case LBRACE -> {
                    var hint = "only a name or a member, as in 'f { x }' or 'a.b { x }', can be called with a closure";
                    var d = errorAtCur(ErrorCode.E0104, "this expression cannot be called", null, hint);
                    addSecondary(d, new Label(e.span(), "not a name or member"));
                    var depth = skipOne(0);
                    while (depth > 0 && cur() != EOF)
                        depth = skipOne(depth);
                    e = new Expr.Error(id(), spanFrom(start));
                }
                default -> {
                    return e;
                }
            }
        }
    }

    /**
     * {@code name(args) { closure }}, {@code name(args)}, or
     * {@code name { closure }}.
     */
    private Expr.Call call(int start, Expr receiver, Expr.Access access, Name name) {
        List<Arg> args = List.of();
        if (cur() == LPAREN) {
            var open = pos;
            advance();
            args = args(RPAREN);
            expectClose(RPAREN, open);
            checkNamedArgs(args);
        }
        Expr.Closure trailing = null;
        if (cur() == LBRACE)
            trailing = closure(true);
        return new Expr.Call(id(), spanFrom(start), receiver, access, name, args, trailing);
    }

    private List<Arg> args(TokenKind closer) {
        var args = new ArrayList<Arg>();
        while (cur() != closer && cur() != EOF && cur() != RBRACE) {
            args.add(arg());
            if (!accept(COMMA))
                break;
        }
        return args;
    }

    private Arg arg() {
        if (atKey()) {
            var start = start();
            var name = keyName();
            advance();
            var value = expr();
            return new Expr.NamedArg(id(), spanFrom(start), name, value);
        }
        var value = expr();
        if (cur() == COLON) {
            error(ErrorCode.E0105, value.span(), "invalid argument name", "not a name or string",
                "a named argument is written 'name: value', where the name is an identifier or a plain string");
            advance();
            var argValue = expr();
            return new Expr.NamedArg(id(), spanFrom(value.span().start()), new Name(value.span(), text(value.span())), argValue);
        }
        return value;
    }

    /** Report a named argument given twice, as Nextflow does. */
    private void checkNamedArgs(List<Arg> args) {
        for (int i = 1; i < args.size(); i++) {
            if (!(args.get(i) instanceof Expr.NamedArg arg) || arg.name().isMissing())
                continue;
            for (int j = 0; j < i; j++) {
                if (args.get(j) instanceof Expr.NamedArg first && first.name().text().equals(arg.name().text())) {
                    var d = error(ErrorCode.E0115, arg.span(), "duplicate named argument '" + arg.name().text() + "'",
                        "given again", "give each named argument once");
                    addSecondary(d, new Label(first.span(), "first given here"));
                    break;
                }
            }
        }
    }

    /**
     * {@code (IDENT | keyword | STRING) ':'}: a named argument or a literal
     * map key. {@code if}, {@code else}, and {@code enum} are reported by
     * {@link #keyName}.
     */
    private boolean atKey() {
        return (cur() == IDENT || cur() == STRING || cur().isKeyword()) && peek(1) == COLON;
    }

    /**
     * The name of a named argument or literal map key: an identifier, a
     * keyword other than {@code if}, {@code else}, and {@code enum}, or a
     * plain string.
     */
    private Name keyName() {
        if (cur() != STRING && !cur().isMemberName()) {
            error(ErrorCode.E0105, curSpan(), "'" + word() + "' cannot be a key", "reserved keyword",
                "write the key as a string: '" + word() + "'");
        }
        var name = nameOrString();
        if (config && kinds[pos - 1] == IDENT)
            checkGroovyKeyword(name);
        return name;
    }

    /** An identifier, keyword, or plain string, as a name. */
    private Name nameOrString() {
        var span = curSpan();
        var value = cur() == STRING ? StringLiterals.value(text, span.start(), span.end()) : text(span);
        advance();
        return new Name(span, value);
    }

    private Expr primary() {
        var start = start();
        switch (cur()) {
            case INTEGER:
                return intLiteral(false);
            case FLOAT:
                return floatLiteral();
            case STRING: {
                var span = curSpan();
                advance();
                return new Expr.StrLit(id(), span, StringLiterals.value(text, span.start(), span.end()));
            }
            case STRING_START:
                return interpString();
            case TRUE:
            case FALSE: {
                var value = cur() == TRUE;
                advance();
                return new Expr.BoolLit(id(), spanFrom(start), value);
            }
            case NULL:
                advance();
                return new Expr.NullLit(id(), spanFrom(start));
            case LPAREN: {
                var open = pos;
                advance();
                var inner = expr();
                expectClose(RPAREN, open);
                return new Expr.Paren(id(), spanFrom(start), inner);
            }
            case LBRACKET:
                return listOrMap();
            case LBRACE:
                return closure(false);
            case NEW: {
                advance();
                var type = type(TypeUse.NEW);
                if (cur() == QUESTION) {
                    // not a ternary: `new T` needs arguments
                    unexpected("'('", "a class name cannot be nullable");
                    advance();
                }
                List<Arg> args = List.of();
                var open = pos;
                if (expect(LPAREN)) {
                    args = args(RPAREN);
                    expectClose(RPAREN, open);
                    checkNamedArgs(args);
                }
                return new Expr.New(id(), spanFrom(start), type, args);
            }
            case ERROR:
                // an invalid token that the lexer reported takes its operand
                advance();
                if (canStartExpr(cur()))
                    unary();
                return new Expr.Error(id(), spanFrom(start));
            default: {
                errorAtCur(ErrorCode.E0100, "expected an expression, found " + describeCur(), "expected an expression", null);
                return new Expr.Error(id(), Span.at(errorOffset()));
            }
        }
    }

    private Expr.IntLit intLiteral(boolean negated) {
        var span = curSpan();
        advance();
        var small = smallDecimal(span.start(), span.end());
        if (small >= 0)
            return new Expr.IntLit(id(), span, small);
        var digits = text.substring(span.start(), span.end()).replace("_", "");
        var radix = 10;
        if (digits.length() > 1 && (digits.charAt(1) == 'x' || digits.charAt(1) == 'X')) {
            radix = 16;
            digits = digits.substring(2);
        }
        else if (digits.length() > 1 && (digits.charAt(1) == 'b' || digits.charAt(1) == 'B')) {
            radix = 2;
            digits = digits.substring(2);
        }
        var suffix = digits.isEmpty() ? ' ' : digits.charAt(digits.length() - 1);
        if ("lLiIgG".indexOf(suffix) >= 0)
            digits = digits.substring(0, digits.length() - 1);
        else
            suffix = ' ';
        if (radix == 10 && digits.length() > 1 && digits.charAt(0) == '0')
            radix = 8;
        long value = 0;
        if (isAllDigits(digits, radix)) {
            var big = new BigInteger(digits, radix);
            // TODO: an integer beyond 64 bits without a suffix is a BigInteger in Groovy
            value = big.longValue();
            var max = suffix == 'i' || suffix == 'I' ? Integer.MAX_VALUE : Long.MAX_VALUE;
            var tooLarge = negated ? big.compareTo(BigInteger.valueOf(max).add(BigInteger.ONE)) > 0 : big.compareTo(BigInteger.valueOf(max)) > 0;
            if (tooLarge && suffix != 'g' && suffix != 'G' && suffix != ' ') {
                error(ErrorCode.E0007, span, "integer literal is too large", "out of range",
                    suffix == 'i' || suffix == 'I'
                        ? "an int is between -2147483648 and 2147483647"
                        : "a long is between -9223372036854775808 and 9223372036854775807");
                value = 0;
            }
        }
        return new Expr.IntLit(id(), span, value);
    }

    /**
     * The value of a decimal literal of at most 18 digits, without a leading
     * zero or suffix, which cannot overflow, or -1. The common case,
     * without allocating.
     */
    private long smallDecimal(int start, int end) {
        if (end - start > 18 || (text.charAt(start) == '0' && end - start > 1))
            return -1;
        long value = 0;
        for (int i = start; i < end; i++) {
            var c = text.charAt(i);
            if (c < '0' || c > '9')
                return -1;
            value = value * 10 + (c - '0');
        }
        return value;
    }

    private Expr.FloatLit floatLiteral() {
        var span = curSpan();
        advance();
        var digits = text.substring(span.start(), span.end()).replace("_", "");
        if ("fFdDgG".indexOf(digits.charAt(digits.length() - 1)) >= 0)
            digits = digits.substring(0, digits.length() - 1);
        double value = 0;
        try {
            value = Double.parseDouble(digits);
        }
        catch (NumberFormatException e) {
            // malformed: already reported by the lexer
            return new Expr.FloatLit(id(), span, 0);
        }
        var mantissa = digits.split("[eE]")[0];
        if (Double.isInfinite(value) || (value == 0 && mantissa.chars().anyMatch(c -> c >= '1' && c <= '9'))) {
            error(ErrorCode.E0008, span, "float literal is out of range", Double.isInfinite(value) ? "too large" : "too small",
                "a Float is an IEEE 754 double");
            value = 0;
        }
        return new Expr.FloatLit(id(), span, value);
    }

    /** Whether {@code s} is all digits of the radix. Malformed literals were reported by the lexer. */
    private static boolean isAllDigits(String s, int radix) {
        if (s.isEmpty())
            return false;
        for (int i = 0; i < s.length(); i++) {
            if (Character.digit(s.charAt(i), radix) < 0)
                return false;
        }
        return true;
    }

    private Expr.InterpStr interpString() {
        var start = start();
        advance();
        var parts = new ArrayList<Expr.Part>();
        while (true) {
            switch (cur()) {
                case STRING_TEXT -> {
                    var span = curSpan();
                    advance();
                    parts.add(new Expr.Text(span, StringLiterals.decode(text, span.start(), span.end())));
                }
                case INTERP_PATH -> {
                    var span = curSpan();
                    advance();
                    parts.add(new Expr.Interp(span, interpPath(span)));
                }
                case INTERP_START -> {
                    var interpStart = start();
                    advance();
                    Expr value;
                    if (cur() == INTERP_END) {
                        errorAtCur(ErrorCode.E0100, "expected an expression in '${}'", "expected an expression", null);
                        value = new Expr.Error(id(), Span.at(start()));
                    }
                    else {
                        value = expr();
                    }
                    if (cur() != INTERP_END) {
                        unexpected("'}'", null);
                        var depth = 0;
                        while (cur() != EOF && !(depth == 0 && (cur() == INTERP_END || cur() == STRING_END)))
                            depth = skipOne(depth);
                    }
                    accept(INTERP_END);
                    parts.add(new Expr.Interp(spanFrom(interpStart), value));
                }
                case STRING_END -> {
                    advance();
                    return new Expr.InterpStr(id(), spanFrom(start), parts);
                }
                default -> {
                    // only reachable after an error inside an interpolation
                    return new Expr.InterpStr(id(), spanFrom(start), parts);
                }
            }
        }
    }

    /**
     * {@code $a.b.c}: the name {@code a}, then a property per segment, as in
     * {@code ${a.b.c}}.
     */
    private Expr interpPath(Span span) {
        var start = span.start() + 1;
        var end = StringLiterals.indexOf(text, '.', start, span.end());
        if (end < 0)
            end = span.end();
        Expr expr = new Expr.Ident(id(), new Span(start, end), text.substring(start, end));
        while (end < span.end()) {
            var segment = end + 1;
            end = StringLiterals.indexOf(text, '.', segment, span.end());
            if (end < 0)
                end = span.end();
            var segmentSpan = new Span(segment, end);
            expr = new Expr.Property(id(), new Span(start, end), expr, Expr.Access.DOT, new Name(segmentSpan, text.substring(segment, end)));
        }
        return expr;
    }

    /** A plain string where an interpolated string is not allowed. */
    private Expr.StrLit plainString(String what) {
        var start = start();
        if (cur() == STRING) {
            var span = curSpan();
            advance();
            return new Expr.StrLit(id(), span, StringLiterals.value(text, span.start(), span.end()));
        }
        if (cur() == STRING_START) {
            var depth = 0;
            do {
                depth = skipStringToken(depth);
            } while (depth > 0 && cur() != EOF);
            var span = spanFrom(start);
            error(ErrorCode.E0112, span, what + " must be a plain string", "interpolated string",
                "remove the '${...}', or escape '$' as '\\$'");
            return new Expr.StrLit(id(), span, text(span));
        }
        unexpected("a string", null);
        return new Expr.StrLit(id(), Span.at(errorOffset()), "");
    }

    private int skipStringToken(int depth) {
        var kind = cur();
        advance();
        return switch (kind) {
            case STRING_START -> depth + 1;
            case STRING_END -> depth - 1;
            default -> depth;
        };
    }

    private Expr listOrMap() {
        var start = start();
        var open = pos;
        advance();
        if (accept(RBRACKET))
            return new Expr.ListLit(id(), spanFrom(start), List.of());
        if (cur() == COLON && peek(1) == RBRACKET) {
            advance();
            advance();
            return new Expr.MapLit(id(), spanFrom(start), List.of());
        }
        Expr first = null;
        if (cur() == LPAREN) {
            var paren = primary();
            if (cur() != COLON)
                first = binaryFrom(selectors(paren), 1);
            else
                return mapLit(start, open, mapEntryFrom(paren));
        }
        else if (atKey()) {
            return mapLit(start, open, null);
        }
        else if (atLiteralKey()) {
            var literal = primary();
            if (cur() == COLON)
                return mapLit(start, open, mapEntryFrom(literal));
            first = binaryFrom(selectors(literal), 1);
        }
        var elements = new ArrayList<Expr>();
        var element = first;
        while (true) {
            if (element == null) {
                if (cur() == RBRACKET || cur() == EOF || cur() == RBRACE)
                    break;
                element = expr();
            }
            if (cur() == COLON) {
                invalidMapKey(element);
                if (elements.isEmpty())
                    return mapLit(start, open, mapEntryFrom(element));
                advance();
                expr();
            }
            elements.add(element);
            element = null;
            if (!accept(COMMA))
                break;
        }
        expectClose(RBRACKET, open);
        return new Expr.ListLit(id(), spanFrom(start), elements);
    }

    /** The rest of a map literal, after an optional first entry. */
    private Expr.MapLit mapLit(int start, int open, Expr.MapEntry first) {
        var entries = new ArrayList<Expr.MapEntry>();
        if (first != null) {
            entries.add(first);
            if (!accept(COMMA)) {
                expectClose(RBRACKET, open);
                return new Expr.MapLit(id(), spanFrom(start), entries);
            }
        }
        while (cur() != RBRACKET && cur() != EOF && cur() != RBRACE) {
            entries.add(mapEntry());
            if (!accept(COMMA))
                break;
        }
        expectClose(RBRACKET, open);
        return new Expr.MapLit(id(), spanFrom(start), entries);
    }

    private Expr.MapEntry mapEntry() {
        if (atKey()) {
            var span = curSpan();
            var name = keyName();
            return mapEntryFrom(new Expr.StrLit(id(), span, name.text()));
        }
        Expr key;
        if (cur() == LPAREN) {
            key = primary();
        }
        else if (atLiteralKey()) {
            key = primary();
            if (cur() != COLON) {
                key = binaryFrom(selectors(key), 1);
                if (cur() == COLON)
                    invalidMapKey(key);
            }
        }
        else {
            key = expr();
            if (cur() == COLON)
                invalidMapKey(key);
        }
        return mapEntryFrom(key);
    }

    /** {@code key ':' value}, with the key already parsed. */
    private Expr.MapEntry mapEntryFrom(Expr key) {
        Expr value;
        if (expect(COLON))
            value = expr();
        else
            value = new Expr.Error(id(), Span.at(errorOffset()));
        return new Expr.MapEntry(id(), spanFrom(key.span().start()), key, value);
    }

    /**
     * A number or interpolated string, which may be a map key as written:
     * {@code [1: 'a']} is {@code [(1): 'a']}.
     */
    private boolean atLiteralKey() {
        return cur() == INTEGER || cur() == FLOAT || cur() == STRING_START;
    }

    private void invalidMapKey(Expr key) {
        if (key instanceof Expr.Error)
            return;
        error(ErrorCode.E0105, key.span(), "invalid map key", "not a name, literal, or '(expr)'",
            "a map key is a name, a keyword, a string or number literal, or a computed key in parentheses '(expr)'");
    }

    /**
     * {@code { params -> body }}. A trailing closure, the last argument of a
     * call written after it, may have statement labels.
     */
    private Expr.Closure closure(boolean trailing) {
        var start = start();
        var open = pos;
        advance();
        var params = new ArrayList<Param>();
        if (atClosureParams()) {
            skipNls();
            if (cur() != ARROW) {
                while (true) {
                    params.add(closureParam());
                    if (!accept(COMMA))
                        break;
                    skipNls();
                }
                skipNls();
            }
            expect(ARROW);
        }
        // Nextflow's config grammar has no statement labels
        var stmts = statements(null, trailing && !config);
        var bodySpan = stmts.isEmpty() ? Span.at(prevEnd) : new Span(stmts.get(0).span().start(), stmts.get(stmts.size() - 1).span().end());
        var body = new Block(id(), bodySpan, stmts);
        expectClose(RBRACE, open);
        return new Expr.Closure(id(), spanFrom(start), params, body);
    }

    /**
     * After '{': whether closure params follow, up to '->', possibly after
     * newlines. A name followed by ',' or '->' commits; other forms, such as
     * a type before the name ({@code String s}, {@code def s}), a typed
     * param, or a newline, are checked by a scan that stops at the first
     * token that cannot be part of the params.
     */
    private boolean atClosureParams() {
        var i = pos;
        var first = kinds[i];
        if (first == ARROW)
            return true;
        if (first.isName() && (kinds[i + 1] == COMMA || kinds[i + 1] == ARROW))
            return true;
        while (kinds[i] == NL)
            i++;
        if (kinds[i] == ARROW)
            return true;
        if (kinds[i] == DEF)
            return scanClosureParams(i);
        if (!kinds[i].isName())
            return false;
        return switch (kinds[i + 1]) {
            case COMMA, ARROW, COLON, IDENT, DOT, LT, LBRACKET, NL -> scanClosureParams(i);
            default -> false;
        };
    }

    /** Whether closure params start at token {@code i} and end with '->'. */
    private boolean scanClosureParams(int i) {
        while (true) {
            if (kinds[i] == DEF) {
                i++;
                if (kinds[i].isName() && kinds[i + 1] == COLON)
                    return false;
            }
            if (!kinds[i].isName())
                return false;
            if (kinds[i + 1] == COLON) {
                i = scanType(i + 2, true);
            }
            else if (kinds[i + 1] != COMMA && kinds[i + 1] != ARROW && kinds[i + 1] != NL && kinds[i + 1] != ASSIGN) {
                i = scanType(i, false);
                if (i < 0)
                    return false;
                i = scanDims(i);
                if (!kinds[i].isName())
                    return false;
                i++;
            }
            else {
                i++;
            }
            if (i < 0)
                return false;
            if (kinds[i] == ASSIGN && (i = skipParamDefault(i + 1)) < 0)
                return false;
            while (kinds[i] == NL)
                i++;
            if (kinds[i] == ARROW)
                return true;
            if (kinds[i] != COMMA)
                return false;
            i++;
            while (kinds[i] == NL)
                i++;
        }
    }

    /**
     * The index of the ',' or '->' after the default value of a closure
     * param that starts at token {@code i}, or -1 if a closing bracket or
     * the end of the file comes first.
     */
    private int skipParamDefault(int i) {
        var depth = 0;
        while (true) {
            switch (kinds[i]) {
                case LPAREN, LBRACKET, LBRACE -> depth++;
                case RPAREN, RBRACKET, RBRACE -> {
                    if (depth-- == 0)
                        return -1;
                }
                case COMMA, ARROW -> {
                    if (depth == 0)
                        return i;
                }
                case EOF -> {
                    return -1;
                }
                default -> {}
            }
            i++;
        }
    }

    /**
     * The index after a type at token {@code i} ({@code a.b.C<T, ?>}, and a
     * {@code ?} if {@code nullable}), or -1.
     */
    private int scanType(int i, boolean nullable) {
        if (kinds[i] != IDENT)
            return -1;
        i++;
        while (kinds[i] == DOT && kinds[i + 1] == IDENT)
            i += 2;
        i = scanTypeArgs(i);
        if (i < 0)
            return -1;
        if (nullable && kinds[i] == QUESTION)
            i++;
        return i;
    }

    /**
     * A closure param: {@code name}, {@code name: Type}, or the Groovy forms
     * {@code Type name}, {@code def name}, and {@code def Type name}, where
     * {@code Type} may be qualified ({@code a.b.C}). A Groovy-style type is
     * kept before the name ({@link Param#legacyType()}); {@code def} is
     * dropped.
     */
    private Param closureParam() {
        var start = start();
        var def = accept(DEF);
        TypeRef type = null;
        if (cur().isName() && peek(1) != COLON && peek(1) != COMMA && peek(1) != ARROW && peek(1) != NL && peek(1) != ASSIGN)
            type = legacyType();
        else if (!def)
            return param(false, true, "parameter");
        var name = expectName("a parameter name");
        Expr value = null;
        if (accept(ASSIGN)) {
            skipNls();
            value = expr();
        }
        return new Param(id(), spanFrom(start), name, type, value);
    }

    // ======================================================================
    // Types
    // ======================================================================

    /**
     * A Groovy-style type, before a name: a type with array dimensions,
     * {@code Name [<args>] ([])*}.
     */
    private TypeRef legacyType() {
        var start = start();
        var type = type(TypeUse.ANNOTATION);
        while (cur() == LBRACKET && peek(1) == RBRACKET) {
            advance();
            advance();
            type = new TypeRef.Array(id(), spanFrom(start), type);
        }
        return type;
    }

    /** Where a type is written, which decides its form. */
    private enum TypeUse {
        /** A declared type: {@code Name [<args>] [?]}. */
        ANNOTATION,
        /** After {@code as} or {@code instanceof}: a class name or a primitive, with type arguments and '?'. */
        CAST,
        /** In {@code catch}: a class name only. */
        CATCH,
        /** After {@code new}: a class name or a primitive, with type arguments. */
        NEW
    }

    /**
     * {@code Name [<args>] [?]}, where the name may be qualified
     * ({@code a.b.C}), as one dotted {@link Name}. Except in an annotation,
     * the last segment of the name must be capitalized, or a primitive after
     * {@code as}, {@code instanceof}, and {@code new}. After {@code as}, a
     * '?' that is followed by the start of an expression is a ternary
     * operator, not a nullable marker.
     */
    private TypeRef type(TypeUse use) {
        var start = start();
        if (cur() != IDENT) {
            if (cur() == ERROR) {
                advance();
                return new TypeRef.Error(id(), spanFrom(start));
            }
            errorAtCur(ErrorCode.E0100, "expected a type, found " + describeCur(), "expected a type", null);
            return new TypeRef.Error(id(), Span.at(errorOffset()));
        }
        advance();
        while (cur() == DOT && peek(1) == IDENT) {
            advance();
            advance();
        }
        if (use != TypeUse.ANNOTATION && !(use == TypeUse.CATCH ? isCapitalized(pos - 1) : isTypeName(pos - 1)))
            notAClassName(pos - 1);
        var span = spanFrom(start);
        return typeFrom(start, new Name(span, text(span)), use);
    }

    /** Reports a type name whose last segment is not capitalized (cold). */
    private void notAClassName(int i) {
        error(ErrorCode.E0100, new Span(starts[i], ends[i]), "expected a class name, found '" + text(new Span(starts[i], ends[i])) + "'",
            "expected a class name", "a class name starts with an uppercase letter");
    }

    /** The rest of a type after its name. */
    private TypeRef typeFrom(int start, Name name, TypeUse use) {
        var args = new ArrayList<TypeRef>();
        if (cur() == LT && use != TypeUse.CATCH) {
            advance();
            while (true) {
                if (cur() == QUESTION && (peek(1) == COMMA || peek(1) == GT || peek(1) == GE)) {
                    var span = curSpan();
                    if (config)
                        errorAtCur(ErrorCode.E0100, "'?' type arguments are not supported in config files", "unknown type argument",
                            "omit the type arguments");
                    advance();
                    args.add(new TypeRef.Wildcard(id(), span));
                }
                else {
                    args.add(type(TypeUse.ANNOTATION));
                }
                if (!accept(COMMA))
                    break;
            }
            closeAngle();
        }
        // a class name in `catch` or after `new` is never nullable: the caller reports the '?'
        var nullable = false;
        var inCast = use == TypeUse.CAST;
        if (cur() == QUESTION && (use == TypeUse.ANNOTATION || inCast && !canStartExpr(peek(1)))) {
            if (config)
                nullableInConfig();
            advance();
            nullable = true;
        }
        else if (cur() == ELVIS_ASSIGN && use == TypeUse.ANNOTATION) {
            if (config)
                nullableInConfig();
            // `x: T?= v` is `x: T? = v`
            var split = starts[pos] + 1;
            kinds[pos] = ASSIGN;
            starts[pos] = split;
            prevEnd = split;
            nullable = true;
        }
        return new TypeRef.Named(id(), spanFrom(start), name, args, nullable);
    }

    /** {@code x: T} in a config file, best effort: Nextflow's config grammar has no typed declarations. */
    private void typeAnnotationInConfig() {
        errorAtCur(ErrorCode.E0100, "type annotations are not supported in config files", "type annotation",
            "write a Groovy-style type before the name, e.g. 'String x', or omit the type");
    }

    private void nullableInConfig() {
        error(ErrorCode.E0100, new Span(starts[pos], starts[pos] + 1), "nullable types are not supported in config files", "nullable type",
            "remove the '?'");
    }

    /** Consume a '>' closing type arguments, splitting '>=' into '>' '='. */
    private void closeAngle() {
        if (cur() == GE) {
            var split = starts[pos] + 1;
            kinds[pos] = ASSIGN;
            starts[pos] = split;
            prevEnd = split;
            return;
        }
        expect(GT);
    }

    private static boolean canStartExpr(TokenKind kind) {
        return switch (kind) {
            case IDENT, INTEGER, FLOAT, STRING, STRING_START, TRUE, FALSE, NULL,
                 LPAREN, LBRACKET, LBRACE, NOT, MINUS, NEW -> true;
            default -> false;
        };
    }

    // ======================================================================
    // Config files
    // ======================================================================

    private ConfigFile configFile() {
        typed = false;
        config = true;
        var stmts = configStatements(true);
        var id = id();
        return new ConfigFile(id, new Span(0, text.length()), source, stmts, tokens.comments(), nextId);
    }

    private List<ConfigStmt> configStatements(boolean topLevel) {
        var stmts = new ArrayList<ConfigStmt>();
        skipNls();
        while (cur() != EOF && (topLevel || cur() != RBRACE)) {
            stmts.add(configStatement());
            if (atStmtEnd() && !(topLevel && cur() == RBRACE)) {
                skipSeps();
                continue;
            }
            expectedSep("config statement");
            var start = start();
            syncStmt();
            if (topLevel && cur() == RBRACE)
                advance();
            stmts.add(new ConfigStmt.Error(id(), spanFrom(start)));
            skipSeps();
        }
        return stmts;
    }

    private ConfigStmt configStatement() {
        var start = start();
        if (atWord("includeConfig") && peekPastNl(1) != ASSIGN && peek(1) != DOT && peekPastNl(1) != LBRACE) {
            advance();
            var path = expr();
            return new ConfigStmt.Include(id(), spanFrom(start), path);
        }
        if (cur() == IDENT && peek(1) == COLON) {
            var kind = name();
            advance();
            Name pattern;
            if (atConfigName()) {
                pattern = nameOrString();
            }
            else if (cur() == STRING_START) {
                var str = plainString("a selector pattern");
                pattern = new Name(str.span(), str.value());
            }
            else {
                unexpected("a name or string", configNameHint());
                pattern = Name.missing(errorOffset());
            }
            var body = configBlockBody();
            return new ConfigStmt.Selector(id(), spanFrom(start), kind, pattern, body);
        }
        if (atWord("plugins") && peekPastNl(1) == LBRACE && atPluginsBody())
            return plugins(start);
        if (atConfigName() && peekPastNl(1) == LBRACE) {
            var name = nameOrString();
            var body = configBlockBody();
            return new ConfigStmt.Scope(id(), spanFrom(start), name, body);
        }
        if (atConfigName() && (peekPastNl(1) == ASSIGN || peek(1) == DOT)) {
            var path = new ArrayList<Name>();
            path.add(nameOrString());
            while (accept(DOT)) {
                if (atConfigName()) {
                    path.add(nameOrString());
                }
                else {
                    unexpected("a config name", configNameHint());
                    path.add(Name.missing(errorOffset()));
                    break;
                }
            }
            Expr value;
            if (cur() == NL && peek(1) == ASSIGN)
                advance();
            if (expect(ASSIGN)) {
                skipNls();
                value = expr();
            }
            else {
                value = new Expr.Error(id(), Span.at(errorOffset()));
            }
            return new ConfigStmt.Assign(id(), spanFrom(start), path, value);
        }
        String hint;
        if (cur().isKeyword() && (peek(1) == ASSIGN || peek(1) == DOT || peek(1) == LBRACE))
            hint = configNameHint();
        else if (cur() == DEF || cur() == IF || cur() == TRY)
            hint = "config files have no variables or statements; use a closure for a dynamic setting";
        else if (atConfigName() && canStartExpr(peek(1)))
            hint = "a setting is written 'name = value'";
        else
            hint = null;
        errorAtCur(ErrorCode.E0100, "expected a config setting, found " + describeCur(), "expected a config setting", hint);
        if (cur() == DEF || cur() == IF || cur() == TRY) {
            // skip the whole statement, including its 'else' or 'catch', without reporting its errors
            var count = diagnostics.size();
            statement();
            diagnostics.subList(count, diagnostics.size()).clear();
            syncStmt();
        }
        else {
            syncStmt();
        }
        return new ConfigStmt.Error(id(), spanFrom(start));
    }

    /** The kind of the token at {@code offset}, or of the token after it if it is a newline. */
    private TokenKind peekPastNl(int offset) {
        var kind = peek(offset);
        return kind == NL ? peek(offset + 1) : kind;
    }

    /**
     * At {@code plugins}, before '{': whether the block has commands, as
     * opposed to settings, so that an empty block or a block of settings is
     * a scope, as in Nextflow.
     */
    private boolean atPluginsBody() {
        var i = pos + 1;
        while (kinds[i] == NL || kinds[i] == LBRACE)
            i++;
        if (kinds[i] == RBRACE || kinds[i] == EOF)
            return false;
        var next = kinds[i + 1];
        return !(next == ASSIGN || next == DOT || next == LBRACE || next == COLON);
    }

    /**
     * {@code plugins { id 'name@version' }}: commands, one per line, which
     * Nextflow accepts in a block of this name only.
     */
    private ConfigStmt.Plugins plugins(int start) {
        var name = name();
        var body = new ArrayList<Directive>();
        var open = pos;
        if (expectOpenBrace()) {
            skipNls();
            while (cur() != RBRACE && cur() != EOF) {
                var command = command("a plugin", false);
                if (command != null)
                    body.add(command);
                if (atStmtEnd()) {
                    skipSeps();
                    continue;
                }
                expectedSep("plugin");
                syncStmt();
                skipSeps();
            }
            expectClose(RBRACE, open);
        }
        return new ConfigStmt.Plugins(id(), spanFrom(start), name, body);
    }

    /**
     * An identifier, a plain string, or one of the keywords that Nextflow
     * accepts as a config name.
     */
    private boolean atConfigName() {
        return cur() == STRING || cur().isConfigName();
    }

    private String configNameHint() {
        return cur().isKeyword() ? "'" + word() + "' is a reserved keyword; write the name as a string: '" + word() + "'" : null;
    }

    private List<ConfigStmt> configBlockBody() {
        var open = pos;
        if (!expectOpenBrace())
            return List.of();
        var body = configStatements(false);
        expectClose(RBRACE, open);
        return body;
    }

    // ======================================================================
    // Tokens
    // ======================================================================

    private TokenKind cur() {
        return kinds[pos];
    }

    private TokenKind peek(int offset) {
        return kinds[Math.min(pos + offset, last)];
    }

    private int start() {
        return starts[pos];
    }

    private Span curSpan() {
        return new Span(starts[pos], ends[pos]);
    }

    private String text(Span span) {
        return text.substring(span.start(), span.end());
    }

    /**
     * Consume the current token. Separators do not count as the end of a node.
     */
    private void advance() {
        if (pos < last) {
            if (kinds[pos] != NL && kinds[pos] != SEMI)
                prevEnd = ends[pos];
            pos++;
        }
    }

    private boolean accept(TokenKind kind) {
        if (cur() != kind)
            return false;
        advance();
        return true;
    }

    private boolean expect(TokenKind kind) {
        if (accept(kind))
            return true;
        unexpected(kind.display(), null);
        return false;
    }

    /**
     * Expect
     * '{' on the same line. A '{' on the next line is reported and accepted.
     */
    private boolean expectOpenBrace() {
        if (accept(LBRACE))
            return true;
        if (cur() == NL && peek(1) == LBRACE) {
            advance();
            // Nextflow's config grammar allows it
            if (!config)
                error(ErrorCode.E0102, curSpan(), "opening brace must be on the same line", null,
                    "move '{' to the end of the previous line");
            advance();
            return true;
        }
        unexpected("'{'", null);
        return false;
    }

    /**
     * Whether an unterminated string (E0002) runs to the end of the file, so
     * that an unclosed bracket before it is not worth reporting.
     */
    private boolean stringRunsToEnd() {
        return last > 0 && ends[last - 1] == text.length()
            && tokens.diagnostics().stream().anyMatch(d -> d.code() == ErrorCode.E0002);
    }

    /**
     * Expect a closing bracket. If it is missing, skip to it, or stop at the
     * end of the statement.
     */
    private void expectClose(TokenKind closer, int open) {
        if (accept(closer))
            return;
        var openSpan = new Span(starts[open], ends[open]);
        var opener = text(openSpan);
        if (cur() == EOF) {
            if (!stringRunsToEnd())
                error(ErrorCode.E0101, openSpan, "unclosed '" + opener + "'", "unclosed '" + opener + "'",
                    "add the missing " + closer.display());
            return;
        }
        var d = unexpected(closer.display(), null);
        addSecondary(d, new Label(openSpan, "'" + opener + "' opened here"));
        var depth = 0;
        while (cur() != EOF) {
            if (depth == 0 && cur() == closer) {
                advance();
                return;
            }
            if (depth == 0 && closer != RBRACE && (cur() == NL || cur() == SEMI || cur() == RBRACE))
                return;
            depth = skipOne(depth);
        }
    }

    private Name name() {
        var span = curSpan();
        advance();
        return new Name(span, text(span));
    }

    private Name expectName(String what) {
        if (cur().isName())
            return checkReserved(name());
        var hint = cur().isKeyword() ? "'" + text(curSpan()) + "' is a reserved keyword and cannot be used as a name" : null;
        return missingName(what, hint);
    }

    /**
     * Reports {@code _}, which Nextflow reserves, or a Groovy keyword, such
     * as {@code class} or {@code int}, as a declared name.
     */
    private Name checkReserved(Name name) {
        checkUnderscore(name);
        if (GroovyKeywords.contains(name.text())) {
            var m = GroovyKeywords.message(name.text());
            error(ErrorCode.E0114, name.span(), m.message(), GroovyKeywords.LABEL, m.hint());
        }
        return name;
    }

    /**
     * Reports a Groovy keyword other than a primitive type name, such as
     * {@code class}, as a name in a config file, as Nextflow's config grammar
     * does.
     */
    private void checkGroovyKeyword(Name name) {
        if (GroovyKeywords.contains(name.text()) && !GroovyKeywords.isPrimitiveType(name.text())) {
            var m = GroovyKeywords.message(name.text());
            error(ErrorCode.E0114, name.span(), m.message(), GroovyKeywords.LABEL, m.hint());
        }
    }

    /** Reports {@code _}, which Nextflow reserves in scripts, as a name. */
    private void checkUnderscore(Name name) {
        if (!config && name.text().equals("_"))
            error(ErrorCode.E0114, name.span(), "'_' cannot be used as a name", "reserved name",
                "Nextflow reserves '_' for future use: use another name, e.g. '_unused'");
    }

    private Name missingName(String what, String hint) {
        unexpected(what, hint);
        return Name.missing(errorOffset());
    }

    private boolean atWord(String word) {
        return cur() == IDENT && ends[pos] - starts[pos] == word.length() && text.startsWith(word, starts[pos]);
    }

    private String word() {
        return text(curSpan());
    }

    private boolean atSep() {
        return cur() == NL || cur() == SEMI;
    }

    private boolean atStmtEnd() {
        return switch (cur()) {
            case NL, SEMI, RBRACE, EOF -> true;
            default -> false;
        };
    }

    private void skipNls() {
        while (cur() == NL)
            advance();
    }

    private void skipSeps() {
        while (cur() == NL || cur() == SEMI)
            advance();
    }

    /**
     * After an item in a list of newline-separated items: consume the
     * separator. Returns false at the end of the list. Garbage after the item
     * is reported and skipped.
     */
    private boolean endOfItem() {
        if (atSep()) {
            skipSeps();
            return true;
        }
        if (cur() == RBRACE || cur() == EOF)
            return false;
        expectedSep("item");
        syncStmt();
        skipSeps();
        return cur() != RBRACE && cur() != EOF;
    }

    /**
     * Skip to the end of the statement: a newline, ';', or '}' outside of
     * brackets.
     */
    private void syncStmt() {
        var depth = 0;
        while (cur() != EOF) {
            if (depth == 0 && atStmtEnd())
                return;
            depth = skipOne(depth);
        }
    }

    /**
     * Skip one token, tracking the bracket depth. A stray closer at depth 0 is
     * skipped.
     */
    private int skipOne(int depth) {
        var kind = cur();
        advance();
        return switch (kind) {
            case LPAREN, LBRACKET, LBRACE, INTERP_START -> depth + 1;
            case RPAREN, RBRACKET, RBRACE, INTERP_END -> Math.max(0, depth - 1);
            default -> depth;
        };
    }

    private int id() {
        return nextId++;
    }

    private Span spanFrom(int start) {
        return new Span(start, Math.max(start, prevEnd));
    }

    // ======================================================================
    // Diagnostics
    // ======================================================================

    /**
     * Where an error about the current token is reported: after the previous
     * token if the current one is a newline or EOF.
     */
    private int errorOffset() {
        return (cur() == NL || cur() == EOF) && pos > 0 ? prevEnd : starts[pos];
    }

    private Span errorSpan() {
        return (cur() == NL || cur() == EOF) && pos > 0 ? Span.at(prevEnd) : curSpan();
    }

    private String describeCur() {
        return switch (cur()) {
            case IDENT -> "identifier '" + word() + "'";
            case STRING, STRING_START -> "a string";
            case INTEGER, FLOAT -> "number '" + word() + "'";
            default -> cur().display();
        };
    }

    /**
     * After a ',': report a ')' that follows it, where a trailing comma is not
     * allowed. Returns true if one is found.
     */
    private boolean noTrailingComma(String expected) {
        if (cur() != RPAREN)
            return false;
        unexpected(expected, "remove the trailing ','");
        return true;
    }

    private Diagnostic unexpected(String expected, String hint) {
        return errorAtCur(ErrorCode.E0100, "expected " + expected + ", found " + describeCur(), "expected " + expected, hint);
    }

    private void expectedSep(String what) {
        expectedSep(what, null);
    }

    private void expectedSep(String what, String hint) {
        unexpected("newline or ';' after " + what, hint);
    }

    /**
     * Report an error at the current token. Nothing is reported at an ERROR
     * token, which the lexer already reported.
     */
    private Diagnostic errorAtCur(ErrorCode code, String message, String label, String hint) {
        if (cur() == ERROR)
            return null;
        return error(code, errorSpan(), message, label, hint);
    }

    /**
     * Report an error, unless one was already reported at the same offset.
     * Returns the diagnostic, or null.
     */
    private Diagnostic error(ErrorCode code, Span span, String message, String label, String hint) {
        if (span.start() == lastErrorOffset)
            return null;
        lastErrorOffset = span.start();
        var d = Diagnostic.error(code, message, source, span, label).withHint(hint);
        diagnostics.add(d);
        return d;
    }

    /** Report a warning, which does not count as a syntax error. */
    private void warning(ErrorCode code, Span span, String message, String label, String hint) {
        diagnostics.add(Diagnostic.of(code, message, source, span, label).withHint(hint));
    }

    /** Add a secondary label to a diagnostic that was just reported. */
    private void addSecondary(Diagnostic d, Label label) {
        if (d != null && diagnostics.get(diagnostics.size() - 1) == d)
            diagnostics.set(diagnostics.size() - 1, d.withSecondary(label));
    }
}
