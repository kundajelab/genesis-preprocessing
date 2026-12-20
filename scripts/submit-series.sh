#!/usr/bin/env bash
set -euo pipefail
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
repo_dir=$(dirname -- "$script_dir")

group=""
dry_run=false

function usage {
    cat << EOF
Usage: $0 [ARGS] SERIES.tsv [SUBMIT_ARGS]

Queue a series of pipeline runs that Slurm runs one at a time, in the order listed: each is
submitted with scripts/submit-pipeline.sh --serial GROUP, and starts once the run before it
ends, whether that run succeeded, failed or was cancelled. Returns once all are queued.

SERIES.tsv has one run per line, a workflow and a sample sheet separated by a tab:
    workflow<TAB>sample_sheet
    dap-seq<TAB>samplesheets/Sorghum_bicolor/dap-seq-curated.tsv
    rna-seq<TAB>/path/to/Zea_mays/rna.tsv
A header line "workflow<TAB>sample_sheet", blank lines and lines starting with # are skipped.
Relative sheet paths are relative to the current folder, as with submit-pipeline.sh. Every line
is checked before any run is queued.

ARGS:
    -h|--help: Show this message and exit.
    -S|--serial: Serial group. Default: SERIES's basename without .tsv. Queue more runs in the
        same group later (another series, or submit-pipeline.sh -S GROUP) and they wait their turn.
    --dry-run: Check the series and print the commands, without submitting.
SUBMIT_ARGS: Passed to every submit-pipeline.sh call, before the workflow and sheet: its own
    options first (e.g. -T, -Q), then run-pipeline.sh options (e.g. -p, -P, -R). Not
    -J/--job-name or -n/--run-name, which would give every run the same name.

Watch the group with: squeue --me -n genesis-serial-GROUP -o '%i %k %T %r'
(With -N, worker jobs are named genesis-serial-GROUP-wKK; use squeue --me -o '%i %j %k %T %r'.)
EOF
}

while (($# >= 1)); do
    case "$1" in
        -h | --help)
            usage
            exit 0
            ;;
        -S | --serial)
            group=$2
            shift 2
            ;;
        --dry-run)
            dry_run=true
            shift 1
            ;;
        --)
            shift 1
            break
            ;;
        *)
            break
            ;;
    esac
done
if (($# < 1)); then
    usage >&2
    exit 2
fi
series=$1
shift 1
submit_args=("$@")
if [[ ! -f $series ]]; then
    printf 'Series file not found: %s\n' "$series" >&2
    exit 2
fi
for argument in ${submit_args[@]+"${submit_args[@]}"}; do
    case "$argument" in
        -J | --job-name | -n | --run-name | -S | --serial | --workflow)
            printf '%s cannot be passed to every run of a series.\n' "$argument" >&2
            exit 2
            ;;
    esac
done
if [[ -z $group ]]; then
    group=$(basename -- "$series" .tsv)
fi
if [[ ! $group =~ ^[A-Za-z0-9._-]+$ ]]; then
    printf 'Serial group must be letters, digits, ".", "_" or "-", not: %s (pass -S)\n' \
        "$group" >&2
    exit 2
fi

# Read and check every line first, so that a mistake does not leave half a series queued.
workflows=()
sheets=()
errors=0
line_number=0
while IFS= read -r line || [[ -n $line ]]; do
    line_number=$((line_number + 1))
    line=${line%$'\r'}
    [[ -z ${line//[[:space:]]/} || $line == \#* ]] && continue
    IFS=$'\t' read -r -a fields <<< "$line"
    if ((${#fields[@]} != 2)) || [[ -z ${fields[0]} || -z ${fields[1]} ]]; then
        printf '%s:%d: expected workflow<TAB>sample_sheet, got: %s\n' \
            "$series" "$line_number" "$line" >&2
        errors=$((errors + 1))
        continue
    fi
    workflow=${fields[0]}
    sheet=${fields[1]}
    if [[ $workflow == workflow && $sheet == sample_sheet ]]; then
        continue
    fi
    if [[ ! -f "$repo_dir/workflows/$workflow.nf" || ! -f "$repo_dir/conf/$workflow.config" ]]; then
        printf '%s:%d: unknown workflow: %s\n' "$series" "$line_number" "$workflow" >&2
        errors=$((errors + 1))
    fi
    if [[ $sheet != http://* && $sheet != https://* && ! -f $sheet ]]; then
        printf '%s:%d: sample sheet not found: %s\n' "$series" "$line_number" "$sheet" >&2
        errors=$((errors + 1))
    fi
    workflows+=("$workflow")
    sheets+=("$sheet")
done < "$series"
if ((errors > 0)); then
    printf '%d problem(s) in %s; nothing was queued.\n' "$errors" "$series" >&2
    exit 2
fi
if ((${#sheets[@]} == 0)); then
    printf 'No runs in %s.\n' "$series" >&2
    exit 2
fi

# Queue in order: the group's jobs start in priority order, which follows submission order.
for i in "${!sheets[@]}"; do
    command=("$script_dir/submit-pipeline.sh" -S "$group" ${submit_args[@]+"${submit_args[@]}"}
        --workflow "${workflows[i]}" "${sheets[i]}")
    printf '[%d/%d] %s %s\n' $((i + 1)) "${#sheets[@]}" "${workflows[i]}" "${sheets[i]}"
    if "$dry_run"; then
        printf '   '
        printf ' %q' "${command[@]}"
        printf '\n'
    elif ! "${command[@]}"; then
        printf 'Submitting run %d of %d failed; runs 1 to %d are queued in group %s.\n' \
            $((i + 1)) "${#sheets[@]}" "$i" "$group" >&2
        printf 'Queue the rest by rerunning with the remaining lines and -S %s.\n' "$group" >&2
        exit 1
    fi
done
if ! "$dry_run"; then
    printf 'Queued %d runs in serial group %s:\n' "${#sheets[@]}" "$group"
    printf "    squeue --me -n genesis-serial-%s -o '%%i %%k %%T %%r'\n" "$group"
fi
