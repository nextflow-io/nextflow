# Hand-written parser and Groovy-free AST for nf-lang

- Authors: Ben Sherman
- Status: accepted (implemented, with the deviations in [Implementation notes](#implementation-notes))
- Date: 2026-11-18
- Tags: lang, parser, linter, performance

## Summary

Replace nf-lang's ANTLR grammar and Groovy-based AST with a hand-written parser and an AST of plain Java records, modeled on the `seqeralabs/nf` prototype. nf-lang (and later the language server) no longer depends on Groovy; the runtime translates the new AST into Groovy AST for execution.

## Problem Statement

`nextflow lint` takes 10.7 s on nf-core/rnaseq. Profiling shows 83–93% of that time in ANTLR adaptive prediction, which falls back to full LL parsing on most files because of contextual keywords. The runtime uses the same parser for every script and config file, so `nextflow run` pays the same cost. Name resolution, type checking and Groovy AST construction are each a few percent.

nf-lang also builds on Groovy's AST (`ModuleNode`, `ClassNode`, `ClassCodeVisitorSupport`, `SourceUnit`, ...), so the linter and language server carry the Groovy runtime and its startup cost even though only the runtime needs Groovy. The parser stops at the first syntax error and produces no AST, which hurts the language server.

The `nf` prototype parses the same corpus 45–85x faster with a recursive-descent parser over immutable records, with error recovery and full source spans.

## Goals

- Make lint and script/config compilation substantially faster.
- Remove Groovy from nf-lang's main classpath (Groovy remains a test dependency).
- Always produce a complete AST with error nodes, so later passes and the language server can work on broken files.
- Keep Nextflow's language semantics (name resolution, type checking rules, runtime behavior).

## Non-goals

- Integrating with or tracking the `nf` prototype. Its code is a starting point to port, not a dependency.
- Porting `nf`'s semantic rules, `.nfd` stdlib, or config type checking. Nextflow's existing rules stay.
- Changing how the stdlib is declared. The annotated Java interfaces stay the source of truth.
- Migrating the language server. It stays on the last Groovy-based nf-lang release until a separate effort.
- Removing the v1 parser (`NXF_SYNTAX_PARSER=v1`). It is unaffected and can be removed independently.
- A Groovy-free lint entry point that skips runtime startup. This becomes possible afterwards.

## Solution or decision outcome

Port `nf`'s lexer, parser, AST and diagnostics into nf-lang, port Nextflow's analysis and formatter onto the new AST, and move Groovy code generation into `modules/nextflow`.

## Rationale & discussion

### Syntax

The parser accepts the syntax specified in the docs (`docs/reference/syntax.mdx`, `docs/strict-syntax.mdx`), for both scripts and config files. Forms that the ANTLR grammar happens to accept but the docs don't specify (e.g. octal literals, `f(x)(y)`, `xs[0, 1]`) are not supported by default; we iterate on these as real-world code requires.

### Diagnostics

Adopt `nf`'s error messages for syntax errors, which are more specific than ANTLR's. Message wording and test expectations change accordingly. Diagnostics from semantic checks keep their current wording unless the new message is clearly better.

### Java level

nf-lang stays on Java 17. Code ported from `nf` that uses Java 21 features (pattern-matching `switch`, sequenced collections) is rewritten with `instanceof` chains and similar, with a `// TODO(java21): ...` line comment where a pattern switch would be the natural form.

### Type model

Groovy's `ClassNode` is replaced by nf-lang's own type model. Types are built by reflection on the existing annotated Java interfaces (`script/types`, `script/dsl`, `script/namespaces`), so javac still checks that runtime implementations match their declarations. Stdlib declarations that reference Groovy types (`groovy.lang.Closure`, `@NamedParams`) are made Groovy-free.

### `lib/` classes

nf-lang no longer resolves classes from the pipeline's `lib/` directory or arbitrary Groovy classes; references to them type-check as unknown. The runtime still compiles and loads `lib/`.

### Formatter

The formatter is ported to the new AST. Output should stay the same within reason, including the existing options. Some divergence in comment placement is acceptable.

### Runtime

A translation pass in `modules/nextflow` converts the new AST and analysis results into Groovy AST (not source text, to keep positions for stack traces and skip Groovy's parser), replacing `ScriptToGroovyVisitor`, `ConfigToGroovyVisitor` and related visitors. Visitors used only by the v1 parser move to `modules/nextflow` alongside it.

### Phases

Each phase is independently mergeable and differentially tested against the previous behavior:

0. **Oracle**: record golden outputs (syntax errors, AST dumps, lint diagnostics, formatter output, generated Groovy AST) on pinned nf-core pipelines.
1. **Parser**: new lexer, parser and AST behind the existing API, with a converter from the new AST to the existing Groovy-based AST. Config files first, then scripts. Removes ANTLR and delivers most of the speedup.
2. **Analysis**: Groovy-free type model, then name resolution, type checking, config checks and the formatter on the new AST. Lint and the runtime share this analysis.
3. **Translation**: the new AST → Groovy translation moves into `modules/nextflow`, and Groovy is removed from nf-lang.

### Risks

- The translation must reproduce subtle Groovy semantics: number literal types, GString vs String, closure arity (`{ -> x }` vs `{ x }`), variable scopes, source positions.
- Syntax edge cases in real pipelines that the docs don't cover.
- Downstream consumers of diagnostic wording (`lint -o json`, tests).

## Implementation notes

Decided while implementing, where the result differs from the text above:

- **Syntax errors**: nf's messages are used, with nf's hint appended as `message -- hint` (the format of Nextflow's existing messages), so that common mistakes keep a specific explanation (e.g. `cpus 2` in a config file). All syntax errors of a file are reported, not just the first.
- **`lib/` classes**: nf-lang does not compile `lib/`, but it does not treat every name as unknown either, so that misspelled names are still reported. Lint indexes the class declarations of `lib/` sources (by simple name in the default package, by qualified name in a package). A name that `lib/` may declare is an opaque class (members unchecked), including any class name when `lib/` has a jar. The runtime gives the analysis its class loader (which includes `lib/`), so a class is resolved exactly as Groovy resolves it. Qualified names outside the JDK are checked against the runtime classes in both lint and the runtime. The old lint also resolved the file name of a script or config file as a class (Groovy's script class); that quirk was dropped, as the runtime never had it.
- **Formatter**: types and class names are printed as written instead of as the canonical Nextflow type (which changed semantics, e.g. `as long` to `as Integer`), plus fixes for broken output (typed catch in configs, quoted config names, comments in directive arguments and unbraced branches) and non-idempotent output. Lint refuses to write formatted code that loses comments or does not parse.
- **Diagnostic ranges**: semantic diagnostics keep the ranges that the Groovy-based checks reported (`LegacySpans` in nf-lang), and the translator recovers the old node positions, so that lint output, stack-trace lines and generated bytecode are unchanged. Using the spans of the new AST directly is a follow-up that changes lint ranges.
- **Stdlib declarations**: `groovy.lang.Closure` params became the declaration-only shim `nextflow.script.types.shim.Closure`, and `@NamedParams` became nf-lang annotations of the same shape. A snapshot test of the type model replaces the comparison with Groovy's `ClassNode`s.
- **Differential oracle**: the `ast/` category (the intermediate Groovy AST of phase 1) was retired once no such AST existed; `syntax/`, `lint/`, `format/` and `groovy/` (the Groovy AST given to the compiler, plus resolved process names and compile errors) stayed the gates.
