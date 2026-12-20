#!/usr/bin/env bash
set -euo pipefail

function usage {
    cat << EOF
Usage: $0 FOLDER

Show how far a run split into chunks has got: each chunk done, failed (with its exit status),
claimed by a worker (with the state of that worker's Slurm job), or waiting; the references run
of its workers; and the worker jobs queued or running. FOLDER is the run's folder in the
workspace (WORKSPACE/RUN_NAME) or its chunks/ folder, as scripts/submit-pipeline.sh prints.
EOF
}

if (($# != 1)) || [[ $1 == -h || $1 == --help ]]; then
    usage
    if (($# == 1)); then exit 0; fi
    exit 2
fi
chunks=$1
if [[ -d $chunks/chunks ]]; then chunks="$chunks/chunks"; fi
if [[ ! -e $chunks/plan.tsv ]]; then
    printf 'No chunks in %s: no plan.tsv there, or in its chunks/ folder.\n' "$1" >&2
    exit 2
fi

# The newest owner of a claim or lock folder (see run-pipeline.sh): a link g1, g2, ... to the
# worker's number.
function owner {
    local newest=0 entry number
    for entry in "$1"/g*; do
        [[ -L $entry ]] || continue
        number=${entry##*/g}
        if [[ $number =~ ^[0-9]+$ ]] && ((10#$number > newest)); then
            newest=$((10#$number))
        fi
    done
    if ((newest > 0)); then readlink -- "$1/g$newest"; fi
}

# The worker jobs, by the label of the run's jobs (their Slurm comments are LABEL-wKK).
label=""
if [[ -e $chunks/worker-label ]]; then label=$(< "$chunks/worker-label"); fi
jobs=""
squeue_ok=false
if [[ -n $label ]] && command -v squeue > /dev/null &&
    jobs=$(squeue --me -h -o '%k|%T|%i' 2> /dev/null); then
    squeue_ok=true
fi

# The state of worker K's jobs, e.g. "RUNNING 123", "no job", or "unknown" when squeue is absent.
function worker_state {
    if ! $squeue_ok; then
        printf 'unknown\n'
        return 0
    fi
    local comment state id found=""
    while IFS='|' read -r comment state id; do
        [[ $comment == "$label"-w* ]] || continue
        local number=${comment#"$label"-w}
        if [[ $number =~ ^[0-9]+$ ]] && ((10#$number == $1)); then
            found+="${found:+, }$state $id"
        fi
    done <<< "$jobs"
    printf '%s\n' "${found:-no job}"
}

samples=$(awk -F '\t' '$1 == "total_samples" {t = $2} $1 == "samples" {s = $2}
    END {print (t != "" ? t : s)}' "$chunks/plan.tsv")
count=$(awk -F '\t' '$1 == "chunks" {print $2}' "$chunks/plan.tsv")
printf 'Run %s: %s chunks, %s samples\n' "$(dirname -- "$chunks")" "$count" "$samples"
if [[ -e $chunks/references.done ]]; then
    references="done"
elif [[ -e $chunks/references.failed ]]; then
    references="failed (exit status $(< "$chunks/references.failed"))"
elif [[ -n $(owner "$chunks/references.lock") ]]; then
    holder=$(owner "$chunks/references.lock")
    references="worker $holder ($(worker_state "$holder"))"
else
    references="not started"
fi
printf 'References: %s\n' "$references"

done_count=0 failed_count=0 claimed_count=0 waiting_count=0
for part in "$chunks"/part-*.tsv; do
    name=$(basename -- "$part" .tsv)
    holder=$(owner "$chunks/$name.claim")
    by=""
    if [[ -n $holder ]]; then by="worker $holder"; fi
    if [[ -e $chunks/$name.done ]]; then
        state="done"
        done_count=$((done_count + 1))
    elif [[ -e $chunks/$name.failed ]]; then
        state="failed (exit status $(< "$chunks/$name.failed"))"
        failed_count=$((failed_count + 1))
    elif [[ -n $holder ]]; then
        state="claimed"
        by+=" ($(worker_state "$holder"))"
        claimed_count=$((claimed_count + 1))
    else
        state="waiting"
        waiting_count=$((waiting_count + 1))
    fi
    printf '  %-12s %-24s %s\n' "$name" "$state" "$by"
done
printf '%d done, %d failed, %d claimed, %d waiting\n' \
    "$done_count" "$failed_count" "$claimed_count" "$waiting_count"
if [[ -n $label ]]; then
    printf 'Worker jobs (%s-wKK):\n' "$label"
    if ! $squeue_ok; then
        printf '  unknown (squeue unavailable)\n'
    else
        listed=false
        while IFS='|' read -r comment state id; do
            [[ $comment == "$label"-w* ]] || continue
            number=${comment#"$label"-w}
            [[ $number =~ ^[0-9]+$ ]] || continue
            printf '  %-40s %-10s job %s\n' "$comment" "$state" "$id"
            listed=true
        done <<< "$jobs"
        if ! $listed; then printf '  none queued or running\n'; fi
    fi
fi
