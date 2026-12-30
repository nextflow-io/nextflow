#!/bin/bash
#
# Copyright 2013-2026, Seqera Labs
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
# End-to-end validation of eager cleanup against the local development build.
#
#   make compile                              # writes .launch.classpath
#   ./examples/eager-cleanup/validate.sh      # runs every scenario in a new temp dir
#   ./examples/eager-cleanup/validate.sh DIR  # ... in DIR (must not exist yet)
#
# The scenarios run in order in one directory (`eager/`), each one resuming the
# previous one. After each successful run, the published results must be
# identical to those of a fresh run with the same params and no cleanup
# (`reference-<step>/`), and the work directory must not contain any output
# files except the ones published as symlinks and the ones written by tasks
# that failed or were aborted (eager cleanup only tracks the outputs of tasks
# that completed or were cached).
#
# Runs are done one at a time, with an isolated NXF_HOME and cache, so they do
# not touch (or lock) the user's Nextflow cache.
#
# Exits non-zero if any check fails.
set -u

HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
LAUNCH="$ROOT/launch.sh"
[ -f "$ROOT/.launch.classpath" ] || { echo "Missing .launch.classpath -- run 'make compile' first" >&2; exit 2; }

DIR=${1:-$(mktemp -d)}
if [ $# -gt 0 ]; then
    [ -e "$DIR" ] && { echo "$DIR already exists" >&2; exit 2; }
    mkdir -p "$DIR"
fi
DIR=$(cd "$DIR" && pwd)
mkdir "$DIR/eager" "$DIR/no-lineage"
echo 'cleanup = false' > "$DIR/no-cleanup.config"
echo "trace.fields = 'task_id,hash,name,status,workdir'" > "$DIR/trace.config"
echo 'lineage.enabled = false' > "$DIR/no-lineage.config"

export NXF_HOME="$DIR/.nxf"
export NXF_ANSI_LOG=false
unset NXF_WORK NXF_CACHE_DIR NXF_RESUME

FAILURES=0
STEP=0

pass() { printf '  \033[32mPASS\033[0m %s\n' "$1"; }
fail() { printf '  \033[31mFAIL\033[0m %s\n' "$1"; FAILURES=$((FAILURES + 1)); }
check() { # check <description> <actual> <expected>
    if [ "$2" = "$3" ]; then pass "$1: $2"; else fail "$1: expected $3, got $2"; fi
}

# launch <dir> <log> [args...] -- run the example pipeline in <dir>
launch() {
    local dir=$1 log=$2; shift 2
    ( cd "$dir" && NXF_CACHE_DIR="$dir/.nextflow" "$LAUNCH" run "$HERE/main.nf" -w work "$@" > "$log" 2>&1 )
}

# counts of the eager run that just finished
executed() { # tasks that were executed, excluding restores
    local completed restores
    completed=$(awk -F'\t' 'NR > 1 && $4 == "COMPLETED"' "$DIR/eager/trace-$STEP.txt" | wc -l)
    echo $((completed - $(restores)))
}
restores() { grep -c 'Restoring files deleted by eager cleanup >' "$DIR/eager/.nextflow.log"; }
copies() { grep -c 'Restored file deleted by eager cleanup from published copy' "$DIR/eager/.nextflow.log"; }
incomplete() { # work dirs of the tasks that failed or were aborted in any run so far
    cat "$DIR"/eager/trace-*.txt 2>/dev/null | awk -F'\t' '$4 != "COMPLETED" && $4 != "CACHED" && $4 != "status" { print $5 }' | sort -u
}
leftover() { # output files left in the work dir, except the symlink-published FASTQC outputs
    # and the files written by tasks that failed or were aborted
    find "$1/work" -type f ! -name '.command.*' ! -name '.exitcode' ! -name '*_fastqc.*' \
        | grep -v -F -f <(incomplete | sed 's|$|/|'; echo /dev/null/) | wc -l
}

# step <title> <expect: ok|fail> [args...] -- run one scenario, and a fresh reference run without cleanup
step() {
    local title=$1 expect=$2; shift 2
    STEP=$((STEP + 1))
    local resume=()
    [ $STEP -gt 1 ] && resume=(-resume)
    echo
    echo "[$STEP] $title"
    echo "    nextflow run main.nf ${resume[*]} $*"

    launch "$DIR/eager" "$DIR/eager/run-$STEP.log" "${resume[@]}" -c "$DIR/trace.config" -with-trace "trace-$STEP.txt" "$@"
    local status=$?

    if [ "$expect" = ok ]; then
        local ref="$DIR/reference-$STEP"
        mkdir "$ref"
        launch "$ref" "$ref/run.log" -c "$DIR/no-cleanup.config" "$@"
        check 'exit status' $status 0
        check 'reference exit status' $? 0
        check 'output files left in work dir' "$(leftover "$DIR/eager")" 0
        check 'symlink-published FASTQC files kept' "$(find "$DIR/eager/work" -type f -name '*_fastqc.*' | wc -l)" 6
        if diff -r "$DIR/eager/results" "$ref/results" > "$DIR/diff-$STEP.txt"; then
            pass 'results identical to a fresh run without cleanup'
        else
            fail "results differ from a fresh run without cleanup (see $DIR/diff-$STEP.txt)"
        fi
    else
        [ $status -ne 0 ] && pass 'run failed as expected' || fail 'run should have failed'
    fi
    echo "    executed=$(executed) restored-by-rerun=$(restores) restored-by-copy=$(copies)"
    local kept
    kept=$(incomplete | while read -r d; do find "$d" -maxdepth 1 -type f ! -name '.command.*' ! -name '.exitcode' 2>/dev/null; done)
    if [ -n "$kept" ]; then
        echo "    files kept from failed or aborted tasks:"
        echo "$kept" | sed "s|^$DIR/|      |"
    fi
}

# expect <executed> <restored-by-rerun> <restored-by-copy> -- '-' skips a count
expect() {
    [ "$1" = - ] || check 'tasks executed' "$(executed)" "$1"
    [ "$2" = - ] || check 'tasks re-run to restore deleted files' "$(restores)" "$2"
    [ "$3" = - ] || check 'files restored from published copies' "$(copies)" "$3"
}

echo "Validating eager cleanup in $DIR"

step 'Fresh run: every task is executed and every output file is deleted' ok
expect 19 0 0

step 'Unchanged resume: every task is cached, nothing is restored' ok
expect 0 0 0

step 'Change the final collect step (MULTIQC): only MULTIQC runs, its inputs are copied from the published files' ok \
    --multiqc_title 'Changed title'
expect 1 0 6

step 'Change QUANT: the forwarded BAMs, their indexes and the BED file are copied from the published files' ok \
    --multiqc_title 'Changed title' --quant_args changed
expect 4 0 7

step 'Change ALIGN: the unpublished genome index and trimmed reads are restored by re-running their tasks' ok \
    --multiqc_title 'Changed title' --quant_args changed --align_args changed
expect 11 4 -

touch "$DIR/eager/FAIL_S2"
step 'Change TRIM, and make QUANT fail for one sample (simulated crash)' fail \
    --multiqc_title 'Changed title' --quant_args changed --align_args changed --trim_quality 30
rm "$DIR/eager/FAIL_S2"

step 'Resume after the crash: the remaining tasks run and the files left by the crash are deleted' ok \
    --multiqc_title 'Changed title' --quant_args changed --align_args changed --trim_quality 30

step 'Revert every change: tasks whose published files are out of date run again to publish them' ok

echo
echo "[$((STEP + 1))] Eager cleanup without lineage: a warning, and files are still deleted"
launch "$DIR/no-lineage" "$DIR/no-lineage/run.log" -c "$DIR/no-lineage.config"
check 'exit status' $? 0
check 'lineage warning' "$(grep -c 'Eager cleanup is enabled without lineage' "$DIR/no-lineage/.nextflow.log")" 1
check 'output files left in work dir' "$(leftover "$DIR/no-lineage")" 0

echo
if [ $FAILURES -eq 0 ]; then
    echo "All checks passed ($DIR)"
else
    echo "$FAILURES check(s) failed ($DIR)"
    exit 1
fi
