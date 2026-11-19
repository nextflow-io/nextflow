# Testing

## S3 integration tests

S3 tests run only when `AWS_ACCESS_KEY_ID` and `AWS_SECRET_ACCESS_KEY` are set; otherwise they are silently skipped.

- `make test` exports them from the `nextflow-oss` SSO profile (override with `aws_profile=<name>`) and prints which case applies.
- With `./gradlew` directly, check the session with `aws sts get-caller-identity --profile nextflow-oss`, then run
  `eval "$(aws configure export-credentials --profile nextflow-oss --format env)"; unset AWS_PROFILE` in the same shell command.
- If the session is expired, ask the user to run `aws sso login --profile nextflow-oss`.
- Changing only env vars does not invalidate Gradle's test cache: pass `--no-build-cache`
  (e.g. `make test gradle="./gradlew --console=plain --no-build-cache"`).

## Other suites

- `tests/`: integration workflows with expected outputs, run with `tests/checks/run.sh`.
- `validation/`: cloud end-to-end tests; require provider credentials.
- `docs/snippets/`: verified documentation examples; update them alongside the docs that include them.

## Differential oracle for nf-lang

Use it to check that a change to the parser, analysis, formatter or translator does not change behavior on real code. `modules/nextflow/src/oracle` (Gradle source set `oracle`, not built by `make test`) dumps, per script and config file of a corpus, the syntax errors, the lint diagnostics, the formatter output and the Groovy AST given to the compiler (plus resolved process names and compile errors).

1. Clone the corpus (e.g. a few nf-core pipelines plus nf-core/modules) at fixed commits.
2. Before the change: `./gradlew :nextflow:corpusDump -Pout=<empty-dir> -Pcorpus=<project>,<project>,...` (or set `NXF_ORACLE_CORPUS=<project>:<project>`). Each dump records the corpus commits in `corpus.txt`.
3. After the change: dump again to another empty directory.
4. Compare: `python3 modules/nextflow/src/oracle/diff.py <before> <after> [-c syntax,lint,format,groovy] [-v]`. It exits with 1 on any difference. Run it with `-h` for the options that discount expected noise (`--ignore-meta`, `--strip`, `--ignore-messages`).

A full run on 8 nf-core repositories takes a few minutes and about 8 GB of heap.
