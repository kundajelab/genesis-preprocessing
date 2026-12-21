#!/usr/bin/env bash
set -euo pipefail
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
repo_dir=$(dirname -- "$script_dir")

group=""
dry_run=false

function usage {
    cat << EOF
Usage: $0 [ARGS] SERIES.tsv [SUBMIT_ARGS]

Queue a series of pipeline runs on Slurm, in the order listed: each is submitted with
scripts/submit-pipeline.sh --serial GROUP. Without -N, runs execute one at a time; with -N, up to
--simultaneous-chunks whole-node jobs (10 by default) run at once across the series, balancing
workers and single-chunk runs across the group's lanes. Returns once all are queued.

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

Watch the group with:
    pixi run series-status GROUP --watch
    squeue --me -n genesis-serial-GROUP -o '%i %k %T %r'
(With -N, worker jobs are named genesis-serial-GROUP-wKK; use squeue --me -o '%i %j %k %T %r'.)
EOF
}

function resolve_path {
    local path=$1
    if [[ -n $path && $path != /* ]]; then
        printf '%s/%s\n' "$PWD" "$path"
    else
        printf '%s\n' "$path"
    fi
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

# Resolve directories from SUBMIT_ARGS (matching submit-pipeline.sh / run-pipeline.sh) so the
# manifest written for scripts/series-status.py remembers where workspace, outputs and logs live.
log_dir="$HOME/logs/genesis"
workspace=""
persist_dir=""
profile=""
i=0
while ((i < ${#submit_args[@]})); do
    case "${submit_args[i]}" in
        -L | --log-dir)
            log_dir=${submit_args[i + 1]:-$log_dir}
            i=$((i + 2))
            ;;
        -w | --workspace)
            workspace=${submit_args[i + 1]:-$workspace}
            i=$((i + 2))
            ;;
        -P | --persist-dir)
            persist_dir=${submit_args[i + 1]:-$persist_dir}
            i=$((i + 2))
            ;;
        -p | --profile)
            profile=${submit_args[i + 1]:-$profile}
            i=$((i + 2))
            ;;
        *)
            i=$((i + 1))
            ;;
    esac
done

# shellcheck disable=SC2218 # False positive: resolve_path is defined above.
function record_manifest {
    local count=$1
    ((count > 0)) || return 0
    local resolved_profile=$profile
    if [[ -z $resolved_profile ]]; then
        resolved_profile=$("$script_dir/get-default-profile.sh" 2> /dev/null || true)
    fi
    local resolved_workspace=$workspace
    if [[ -z $resolved_workspace ]]; then
        resolved_workspace=$("$script_dir/get-default-workspace.sh" 2> /dev/null || true)
    fi
    local resolved_persist=$persist_dir
    if [[ -z $resolved_persist && -n $resolved_profile ]]; then
        resolved_persist=$("$script_dir/get-default-persist-dir.sh" "$resolved_profile" 2> /dev/null || true)
    fi
    local resolved_log
    resolved_log=$(resolve_path "$log_dir")
    resolved_workspace=$(resolve_path "$resolved_workspace")
    resolved_persist=$(resolve_path "$resolved_persist")
    local resolved_series
    resolved_series=$(resolve_path "$series")
    mkdir -p -- "$resolved_log"
    local manifest="$resolved_log/series-$group.tsv"
    local existing_rows=()
    if [[ -f $manifest ]]; then
        local mline
        while IFS= read -r mline || [[ -n $mline ]]; do
            [[ -z $mline || $mline == \#* || $mline == $'workflow\tsample_sheet\trun_name\tjob_name' ]] && continue
            existing_rows+=("$mline")
        done < "$manifest"
    fi
    local tmp="$manifest.$$.tmp"
    {
        printf '# genesis-series-manifest\tv1\n'
        printf '# group\t%s\n' "$group"
        printf '# series_file\t%s\n' "$resolved_series"
        printf '# submitted_at\t%s\n' "$(date '+%Y-%m-%dT%H:%M:%S%z')"
        printf '# workspace\t%s\n' "$resolved_workspace"
        printf '# persist_dir\t%s\n' "$resolved_persist"
        printf '# log_dir\t%s\n' "$resolved_log"
        printf 'workflow\tsample_sheet\trun_name\tjob_name\n'
        local seen=$'\n'
        local row wf _sh rn _jn
        for row in ${existing_rows[@]+"${existing_rows[@]}"}; do
            IFS=$'\t' read -r wf _sh rn _jn <<< "$row"
            if [[ $seen != *$'\n'"$wf"$'\t'"$rn"$'\n'* ]]; then
                printf '%s\n' "$row"
                seen+="$wf"$'\t'"$rn"$'\n'
            fi
        done
        local idx folder sheet_base parent run_name job_name stored_sheet
        for ((idx = 0; idx < count; idx++)); do
            wf=${workflows[idx]}
            sh=${sheets[idx]}
            if [[ $sh == http://* || $sh == https://* ]]; then
                stored_sheet=$sh
                folder=$sh
            else
                stored_sheet=$(resolve_path "$sh")
                folder=$stored_sheet
            fi
            sheet_base=$(basename -- "$sh")
            sheet_base=${sheet_base%.gz}
            sheet_base=${sheet_base%.tsv}
            parent=$(basename -- "$(dirname -- "$folder")")
            run_name="$parent/$sheet_base"
            job_name="genesis-$parent-$sheet_base"
            if [[ $seen != *$'\n'"$wf"$'\t'"$run_name"$'\n'* ]]; then
                printf '%s\t%s\t%s\t%s\n' "$wf" "$stored_sheet" "$run_name" "$job_name"
                seen+="$wf"$'\t'"$run_name"$'\n'
            fi
        done
    } > "$tmp"
    mv -- "$tmp" "$manifest"
}

# Track lanes assigned within this invocation so rapid submissions spread across all -N lanes even
# before squeue reflects them (cleaned up on exit). Record any runs submitted so far on interrupt.
serial_lanes_file=""
submitted_runs=0
manifest_recorded=false
function cleanup_series {
    if ! "$dry_run" && ! "$manifest_recorded" && ((submitted_runs > 0)); then
        record_manifest "$submitted_runs" || true
        manifest_recorded=true
    fi
    if [[ -n $serial_lanes_file ]]; then
        rm -f -- "$serial_lanes_file"
    fi
}
if ! "$dry_run"; then
    serial_lanes_file=$(mktemp "${TMPDIR:-/tmp}/genesis-series-lanes.XXXXXX")
    trap cleanup_series EXIT
    export GENESIS_SERIAL_LANES_FILE=$serial_lanes_file
fi

# Queue in order: within each lane, jobs start in priority order, which follows submission order.
for i in "${!sheets[@]}"; do
    command=("$script_dir/submit-pipeline.sh" -S "$group" ${submit_args[@]+"${submit_args[@]}"}
        --workflow "${workflows[i]}" "${sheets[i]}")
    printf '[%d/%d] %s %s\n' $((i + 1)) "${#sheets[@]}" "${workflows[i]}" "${sheets[i]}"
    if "$dry_run"; then
        printf '   '
        printf ' %q' "${command[@]}"
        printf '\n'
    elif ! "${command[@]}"; then
        record_manifest "$i"
        manifest_recorded=true
        printf 'Submitting run %d of %d failed; runs 1 to %d are queued in group %s.\n' \
            $((i + 1)) "${#sheets[@]}" "$i" "$group" >&2
        printf 'Queue the rest by rerunning with the remaining lines and -S %s.\n' "$group" >&2
        exit 1
    else
        submitted_runs=$((i + 1))
    fi
done
if ! "$dry_run"; then
    record_manifest "${#sheets[@]}"
    manifest_recorded=true
    printf 'Queued %d runs in serial group %s:\n' "${#sheets[@]}" "$group"
    printf '    pixi run series-status %s --watch\n' "$group"
    printf "    squeue --me -n genesis-serial-%s -o '%%i %%k %%T %%r'\n" "$group"
fi
