#!/usr/bin/env bash
set -euo pipefail
root=$(cd -- "$(dirname -- "$0")/.." && pwd)

function usage {
    cat << EOF
Usage: $0 [--fast]

Run lint, formatting, type checks and the test scripts in tests/.
The test scripts run in parallel, at most GENESIS_CHECK_JOBS at once (default 4), and each
script runs up to that many independent Nextflow runs at once. Set GENESIS_CHECK_JOBS=1 on
shared machines.

ARGS:
    -h|--help: Show this message and exit.
    --fast: Skip the Nextflow pipeline regressions, for quick checks while editing.
EOF
}

# Worker mode, used by the parallel run below: one test script, its output in LOGS/NAME.log.
function run_test {
    local start=$SECONDS
    if uv run --frozen --project "$root/genesis_tools" python "$root/tests/$1.py" \
        > "$logs/$1.log" 2>&1; then
        printf 'PASS %s (%ss)\n' "$1" "$((SECONDS - start))"
    else
        touch -- "$logs/$1.failed"
        printf 'FAIL %s (%ss)\n' "$1" "$((SECONDS - start))"
    fi
}

fast=false
case "${1:-}" in
    --run-test)
        logs=$3
        run_test "$2"
        exit 0
        ;;
    -h | --help)
        usage
        exit 0
        ;;
    --fast) fast=true ;;
    "") ;;
    *)
        usage >&2
        exit 2
        ;;
esac
jobs=${GENESIS_CHECK_JOBS:-4}
if [[ ! $jobs =~ ^[1-9][0-9]*$ ]]; then
    printf 'GENESIS_CHECK_JOBS must be a positive integer: %s\n' "$jobs" >&2
    exit 2
fi
export GENESIS_CHECK_JOBS=$jobs
# Check with Nextflow's default strict parser even where a shell selects the legacy one.
export NXF_SYNTAX_PARSER=v2
# The checks start many short Nextflow runs, whose JVMs spend most of their CPU compiling code
# they barely run. Quick compilation and a serial collector cut the suite's CPU time by about 2/3.
export NXF_OPTS="${NXF_OPTS:+$NXF_OPTS }-XX:TieredStopAtLevel=1 -XX:+UseSerialGC"

# workflows/bin/ holds shell scripts and Perl ones (tss-extract): shellcheck the shell ones and
# check the Perl ones compile.
shell_scripts=("$root"/scripts/*.sh)
for script in "$root"/workflows/bin/*; do
    if [[ $(head -n 1 "$script") == *perl* ]]; then
        perl -c "$script"
    else
        shell_scripts+=("$script")
    fi
done
shellcheck "${shell_scripts[@]}"
# Format the Python in place, before linting it. CI (which sets CI=true) only checks the format,
# so unformatted code still fails there rather than passing once reformatted on the runner.
format_options=()
if [[ ${CI:-} == true ]]; then
    format_options=(--check)
fi
uv run --frozen --project "$root/genesis_tools" ruff format ${format_options[@]+"${format_options[@]}"} \
    --config "$root/genesis_tools/pyproject.toml" "$root/genesis_tools" "$root/tests" "$root/scripts"
uv run --frozen --project "$root/genesis_tools" ruff check \
    --config "$root/genesis_tools/pyproject.toml" "$root/genesis_tools" "$root/tests" "$root/scripts"
uv run --frozen --project "$root/genesis_tools" ty check --project "$root/genesis_tools"
uv run --frozen --project "$root/genesis_tools" ty check --project "$root/genesis_tools" \
    --extra-search-path "$root/tests" "$root/tests" "$root/scripts"

# The tests run Nextflow offline, so ensure the plugins nextflow.config pins are installed.
plugins_dir=${NXF_PLUGINS_DIR:-${NXF_HOME:-$HOME/.nextflow}/plugins}
missing_plugins=()
while IFS= read -r plugin; do
    [[ -n $plugin ]] || continue
    if [[ ! -d $plugins_dir/${plugin//@/-} ]]; then
        missing_plugins+=("$plugin")
    fi
done < <(grep -o "id '[^']*'" "$root/nextflow.config" | cut -d "'" -f 2)
if ((${#missing_plugins[@]} > 0)); then
    plugins=$(
        IFS=,
        printf '%s' "${missing_plugins[*]}"
    )
    nextflow -q plugin install "$plugins"
fi

# Slowest first, so the heaviest suites start immediately instead of trailing at the end.
tests=()
if ! $fast; then
    tests+=(verify_scatac_reads verify_pipeline verify_download verify_tss verify_atac
        verify_rna verify_scatac verify_nextflow_style verify_deployment)
else
    tests+=(verify_download verify_nextflow_style verify_deployment)
fi
tests+=(verify_call_peaks verify_split_sheet verify_build_tags verify_multiqc verify_metro
    verify_readme)

# Each test writes to its own log, printed in full if it fails.
logs=$(mktemp -d)
trap 'rm -rf -- "$logs"' EXIT
printf '%s\n' "${tests[@]}" | xargs -P "$jobs" -I '{}' "$0" --run-test '{}' "$logs"

failed=0
for test in "${tests[@]}"; do
    if [[ -e $logs/$test.failed ]]; then
        printf '\n===== %s output =====\n' "$test"
        cat -- "$logs/$test.log"
        failed=1
    fi
done
exit "$failed"
