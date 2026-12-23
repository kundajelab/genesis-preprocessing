#!/usr/bin/env bash
set -euo pipefail
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
repo_dir=$(dirname -- "$script_dir")

profile=$("$script_dir/get-default-profile.sh")
workspace=$("$script_dir/get-default-workspace.sh")
references=""
persist_dir=""
run_name=""
workflow="dap-seq"
chunk_size=250
clean_work=true
worker=""
worker_label=""
split_only=false
scratch_limit=80

function usage {
    cat << EOF
Usage: $0 [ARGS] [--] INPUT.tsv [NEXTFLOW_ARGS]

Run a pipeline on exactly one sample sheet: a file, or an http(s) URL ending in .tsv or .tsv.gz,
which Nextflow reads directly. Each run saves the sheet it used beside its trace files.
* Work and the Nextflow log go in WORKSPACE/RUN_NAME/; published output and trace files go
  in PERSIST_DIR/RUN_NAME/, or with the rest when there is no persist folder.
* Nextflow is launched from WORKSPACE/RUN_NAME, so -resume picks up that run's history.
  Relative paths in NEXTFLOW_ARGS resolve against that folder; prefer absolute paths.
* NEXTFLOW_ARGS are passed directly to nextflow unchecked (e.g. -resume, --queue owners).
* If launching via pixi, be sure to use full paths.
* A run that succeeds is summarized in resources_TIMESTAMP.tsv beside its trace files, with its
  trace files' timestamp (scripts/summarize-resources.sh); then its work folder is deleted,
  unless --no-clean-work. Resuming it later reruns every task, as the cache refers to work deleted.
  A run that fails or is stopped keeps its work folder, so that -resume continues it.

ARGS:
    -h|--help: Show this message and exit.
    -p|--profile: Use comma-separated nextflow profiles. Default inferred from environment ($profile)
    -w|--workspace: Where to put run folders. Default inferred from environment ($workspace)
    -R|--references: Folder holding the FASTAs and annotations, where runs also publish reference
        indexes; created if missing. Default from scripts/get-default-references.sh, by profile:
        \$CFS/PROJECT/\$USER/references with nersc (PROJECT: your default Slurm account),
        \$OAK/\$USER/genesis/references with sherlock, otherwise the checkout's references/
    -P|--persist-dir: Folder for output and trace files to keep, in PERSIST_DIR/RUN_NAME/, as the
        workspace may be purged; created if missing. Default from get-default-persist-dir.sh, by
        profile: \$CFS/PROJECT/\$USER/runs with nersc, \$OAK/\$USER/genesis/runs with sherlock,
        otherwise none
    -n|--run-name: Name of the run folder in the workspace, which may be FOLDER/NAME. Default:
        INPUT.tsv's folder and basename (of the file or URL) without .tsv, e.g.
        Sorghum_bicolor/dap-seq-curated, so alike-named sheets of different species get their
        own folders
    --workflow: Workflow in workflows/ to run: dap-seq, atac-seq, scatac-seq, scatac-reads, rna-seq or tss-seq. Default: $workflow
    --chunk-size: Run a sheet of more than this many samples in chunks of at most this many, one
        after another, each its own run RUN_NAME/part-NNNN (WORKSPACE/RUN_NAME/part-NNNN, with its
        output and trace files in PERSIST_DIR/RUN_NAME/part-NNNN), so that scratch holds one
        chunk's work at a time. A DAP-seq sample stays in the chunk of its control, and the rows
        of a merge_group in one chunk. The chunks and their plan are kept in
        WORKSPACE/RUN_NAME/chunks/; a chunk that succeeds is marked there part-NNNN.done. The
        first chunk that fails stops the run; running the command again skips the chunks done
        and resumes the one that failed or was stopped. The same sheet and chunk size are then
        needed, or another run name. A sheet that fits in one chunk is an ordinary run; 0 runs
        the whole sheet as one run. Default: $chunk_size
    --worker: Run the chunks as worker K (1, 2, ...) of several running at once, each on its
        own node (scripts/submit-pipeline.sh -N --simultaneous-chunks): instead of running the
        chunks in order, the worker first resumes a chunk it claimed before (stopped by the
        walltime or preemption), then one claimed by a worker whose job is no longer running,
        then claims chunks no worker has, one at a time, until none is left. A chunk that fails
        is marked part-NNNN.failed and stops only its worker. Before any chunk, the first worker
        to start runs RUN_NAME/references, building or checking every reference the sheet needs
        (--references_only), while the others wait for it, so that no two build the same index.
    --worker-label: The Slurm comment of the run's worker jobs, LABEL-wKK for worker K (as
        submit-pipeline.sh sets it), by which a worker tells whether another's job is running.
        Without it, every other worker is taken to be running.
    --scratch-limit: A worker claims no new chunk while the workspace's file system (Lustre, by
        lfs quota: space or inodes) is at least this percentage of the user's quota full. It waits,
        checking every 5 minutes, for up to 20 minutes (adopting orphaned chunks meanwhile); then it
        stops with exit status 75, and its Slurm job submits itself again (up to 3 times without
        progress). 0 turns the check off. Default: $scratch_limit
    --split-only: Split the sheet into chunks (or check the chunks already split), print their
        folder (chunks: FOLDER) and, last, their number, and prepare the run for workers: clear
        the failed marks, so that workers retry those chunks (and the references run, if it
        failed), and keep --worker-label for scripts/run-status.sh. Runs nothing.
    --clean-work: Delete a run's work folder once it succeeds (the default).
    --no-clean-work: Keep a run's work folder when it succeeds. A work folder that Nextflow
        arguments place elsewhere (-w, -work-dir) is always kept.
EOF
}

while (($# >= 1)); do
    case "$1" in
        -h | --help)
            usage
            exit 0
            ;;
        -p | --profile)
            profile=$2
            shift 2
            ;;
        -w | --workspace)
            workspace=$2
            shift 2
            ;;
        -R | --references)
            references=$2
            shift 2
            ;;
        -P | --persist-dir)
            persist_dir=$2
            shift 2
            ;;
        -n | --run-name)
            run_name=$2
            shift 2
            ;;
        --workflow)
            workflow=$2
            shift 2
            ;;
        --chunk-size)
            chunk_size=$2
            shift 2
            ;;
        --worker)
            worker=$2
            shift 2
            ;;
        --worker-label)
            worker_label=$2
            shift 2
            ;;
        --scratch-limit)
            scratch_limit=$2
            shift 2
            ;;
        --split-only)
            split_only=true
            shift 1
            ;;
        --clean-work)
            clean_work=true
            shift 1
            ;;
        --no-clean-work)
            clean_work=false
            shift 1
            ;;
        --)
            shift 1
            break
            ;;
        -*)
            printf 'Unknown argument: %s\n\n' "$1" >&2
            usage >&2
            exit 2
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
if [[ ! $chunk_size =~ ^[0-9]+$ ]]; then
    printf 'The chunk size must be a whole number of samples, not: %s\n' "$chunk_size" >&2
    exit 2
fi
chunk_size=$((10#$chunk_size))
if [[ -n $worker && ! $worker =~ ^[0-9]*[1-9][0-9]*$ ]]; then
    printf 'The worker must be a number from 1, not: %s\n' "$worker" >&2
    exit 2
fi
if [[ -n $worker ]]; then worker=$((10#$worker)); fi
if [[ ! $scratch_limit =~ ^[0-9]+$ ]] || ((10#$scratch_limit > 100)); then
    printf 'The scratch limit must be a percentage from 0 to 100, not: %s\n' "$scratch_limit" >&2
    exit 2
fi
scratch_limit=$((10#$scratch_limit))
sheet=$1
shift
# A sheet at an http(s) URL goes to Nextflow as is; its schema checks that it exists.
remote_sheet=false
if [[ "$sheet" == http://* || "$sheet" == https://* ]]; then remote_sheet=true; fi
if ! $remote_sheet && [[ ! -f "$sheet" ]]; then
    printf 'Missing input TSV: %s\n' "$sheet" >&2
    exit 2
fi
if [[ ! -f "$repo_dir/workflows/$workflow.nf" || ! -f "$repo_dir/conf/$workflow.config" ]]; then
    printf 'Unknown workflow: %s\n' "$workflow" >&2
    exit 2
fi
if ! $remote_sheet && [[ "$sheet" != /* ]]; then sheet="$PWD/$sheet"; fi
# Make the workspace absolute: nextflow is launched from inside the run folder.
if [[ "$workspace" != /* ]]; then workspace="$PWD/$workspace"; fi
# The default is looked up only when needed, so -R works where there is none (e.g. no $OAK).
if [[ -z "$references" ]]; then
    references=$("$script_dir/get-default-references.sh" "$profile")
fi
if [[ "$references" != /* ]]; then references="$PWD/$references"; fi
# Runs publish reference products such as indexes into this folder, so it must exist.
mkdir -p -- "$references"
# Without -P, use the default; where it cannot be found, outputs stay in the workspace.
if [[ -z "$persist_dir" ]] &&
    ! persist_dir=$("$script_dir/get-default-persist-dir.sh" "$profile"); then
    printf 'Output and trace files stay in the workspace, which may be purged; pass %s\n' \
        -P/--persist-dir >&2
    persist_dir=""
fi
persist_args=()
if [[ -n "$persist_dir" ]]; then
    if [[ "$persist_dir" != /* ]]; then persist_dir="$PWD/$persist_dir"; fi
    mkdir -p -- "$persist_dir"
    persist_args=(--persist_dir "$persist_dir")
fi
# The sheet is an absolute path or a URL by now, so it has a folder.
if [[ -z $run_name ]]; then
    sheet_base=$(basename -- "$sheet")
    sheet_base=${sheet_base%.gz}
    sheet_base=${sheet_base%.tsv}
    run_name="$(basename -- "$(dirname -- "$sheet")")/$sheet_base"
fi
# Whole-node runs in a serial group share one download-lock folder across all active lanes.
if [[ -n ${GENESIS_SERIAL_GROUP:-} && ,$profile, == *,node,* ]]; then
    export GENESIS_DOWNLOAD_LOCK_DIR="${GENESIS_DOWNLOAD_LOCK_DIR:-$workspace/.series-download-locks/$GENESIS_SERIAL_GROUP}"
    mkdir -p -- "$GENESIS_DOWNLOAD_LOCK_DIR"
fi

if [[ ,$profile, == *,nersc,* ]]; then
    # Pull the pinned images here, on the login node, unless scripts/submit-pipeline.sh already
    # did before submitting this as a Slurm job, or this is a chunk of a run that did.
    if [[ -z ${GENESIS_IMAGES_PULLED:-} ]]; then
        "$script_dir/pull-nersc-images.sh"
        export GENESIS_IMAGES_PULLED=1
    fi
    # The `podman` Nextflow runs must be podman-hpc (see scripts/podman-hpc-bin/podman).
    export PATH="$script_dir/podman-hpc-bin:$PATH"
fi

# Workers (--worker). A chunk's claim, CHUNK.claim/, and the references run's lock,
# references.lock/, each hold owners g1, g2, ...: symbolic links to the owning worker's number,
# made with ln -s, which only one worker can do for a given name, also on Lustre. The newest
# owns it. A worker takes over by making the next one, which fails if another got there first.
poll_seconds=${GENESIS_POLL_SECONDS:-60}
scratch_poll_seconds=${GENESIS_SCRATCH_POLL_SECONDS:-300}
scratch_wait_seconds=${GENESIS_SCRATCH_WAIT_SECONDS:-1200}

# The newest owner's generation in a claim or lock folder, or 0 for none.
function newest_owner {
    local newest=0 entry number
    for entry in "$1"/g*; do
        [[ -L $entry ]] || continue
        number=${entry##*/g}
        if [[ $number =~ ^[0-9]+$ ]] && ((10#$number > newest)); then
            newest=$((10#$number))
        fi
    done
    printf '%d\n' "$newest"
}

# The worker that generation GENERATION of FOLDER names; nothing for generation 0.
function owner_of {
    if (($2 > 0)); then readlink -- "$1/g$2"; fi
}

# Own FOLDER, if no worker took it since generation GENERATION.
function take {
    mkdir -p -- "$1"
    ln -sn -- "$worker" "$1/g$(($2 + 1))" 2> /dev/null
}

# The workers with a job running (or ending), from the Slurm comments of the run's jobs. Unknown
# without a label or squeue: then every worker is taken to be running.
active_workers="?"
function find_active_workers {
    active_workers="?"
    if [[ -z $worker_label ]]; then return 0; fi
    local listing comment state number
    listing=$(squeue --me -h -o '%k|%T' 2> /dev/null) || return 0
    active_workers=" "
    while IFS='|' read -r comment state; do
        [[ $comment == "$worker_label"-w* ]] || continue
        number=${comment#"$worker_label"-w}
        if [[ $number =~ ^[0-9]+$ && $state != PENDING ]]; then
            active_workers+="$((10#$number)) "
        fi
    done <<< "$listing"
}

function is_active {
    [[ $active_workers == "?" || $active_workers == *" $1 "* ]]
}

# Sleep, waking for Slurm's signals: they end the wait, setting stopping.
function pause {
    sleep "$1" &
    local sleeper=$!
    wait "$sleeper" || kill "$sleeper" 2> /dev/null || true
}

# Cross-run lock in $references/.genesis-ref-build.lock so concurrent whole-node runs in a series
# do not race to build and publish shared reference indexes (e.g. bwa-mem2, chrom.sizes). Uses the
# same atomic gN symlink generations as chunk claims, with liveness checks by Slurm job ID or PID.
ref_lock_poll_seconds=${GENESIS_REF_LOCK_POLL_SECONDS:-15}
ref_lock_dir="$references/.genesis-ref-build.lock"
if [[ -n ${GENESIS_SLURM_JOB_ID:-} ]]; then
    ref_lock_owner="slurm:$GENESIS_SLURM_JOB_ID"
else
    ref_lock_owner="pid:$$"
fi
ref_lock_gen=0

function ref_lock_owner_alive {
    local owner=$1
    if [[ $owner == slurm:* ]]; then
        local jid=${owner#slurm:} output status=0 state
        if ! command -v squeue > /dev/null; then return 0; fi
        output=$(squeue -h -j "$jid" -o '%T' 2>&1) || status=$?
        if ((status != 0)); then
            # Slurm exits non-zero with "Invalid job id" once a completed/cancelled job leaves
            # the controller queue; treat other errors (e.g. transient slurmctld timeout) as alive.
            [[ $output == *"Invalid job id"* ]] && return 1
            return 0
        fi
        state=${output//[[:space:]]/}
        case "$state" in
            "" | COMPLETED | FAILED | CANCELLED* | TIMEOUT | NODE_FAIL | PREEMPTED | \
                OUT_OF_MEMORY | BOOT_FAIL | DEADLINE | REVOKED | SPECIAL_EXIT)
                return 1
                ;;
            *)
                return 0
                ;;
        esac
    elif [[ $owner == pid:* ]]; then
        local owner_pid=${owner#pid:}
        [[ $owner_pid =~ ^[0-9]+$ ]] && kill -0 "$owner_pid" 2> /dev/null
        return $?
    fi
    return 1
}

# shellcheck disable=SC2218 # False positive: helpers above are defined before any call.
function acquire_ref_lock {
    mkdir -p -- "$ref_lock_dir" 2> /dev/null || return 0
    [[ -w $ref_lock_dir ]] || return 0
    local generation owner told="" next_link
    while :; do
        if $stopping; then return 143; fi
        generation=$(newest_owner "$ref_lock_dir")
        owner=$(owner_of "$ref_lock_dir" "$generation")
        if [[ -z $owner || $owner == free || $owner == "$ref_lock_owner" ]] ||
            ! ref_lock_owner_alive "$owner"; then
            next_link="$ref_lock_dir/g$((generation + 1))"
            if ln -sn -- "$ref_lock_owner" "$next_link" 2> /dev/null; then
                ref_lock_gen=$((generation + 1))
                return 0
            fi
            # If the link does not exist after ln failed, the filesystem is not writable (not an
            # EEXIST race with another waiter); proceed without locking rather than spinning.
            [[ -L $next_link || -e $next_link ]] || return 0
            pause 1
        else
            if [[ $told != "$owner" ]]; then
                printf 'Waiting for %s to finish building or checking references in %s.\n' \
                    "$owner" "$references"
                told=$owner
            fi
            pause "$ref_lock_poll_seconds"
        fi
    done
}

# shellcheck disable=SC2218 # False positive: helpers above are defined before any call.
function release_ref_lock {
    if ((ref_lock_gen > 0)); then
        local generation owner
        generation=$(newest_owner "$ref_lock_dir")
        owner=$(owner_of "$ref_lock_dir" "$generation")
        if [[ $owner == "$ref_lock_owner" ]]; then
            ln -sn -- "free" "$ref_lock_dir/g$((generation + 1))" 2> /dev/null || true
        fi
        ref_lock_gen=0
    fi
}
trap release_ref_lock EXIT

# The maximum percentage of the user's block or inode quota in use on the workspace's file system,
# from lfs quota: KBYTES QUOTA LIMIT ... FILES QUOTA LIMIT (a * marks one over). Nothing when unknown.
function scratch_percent {
    command -v lfs > /dev/null || return 0
    local report
    report=$(lfs quota -q -u "${USER:-$(id -un)}" "$workspace" 2> /dev/null) || return 0
    awk '!/^uid / {
        for (i = 1; i <= NF; i++) { value = $i; sub(/\*$/, "", value); if (value ~ /^[0-9]+$/) n[++c] = value }
    }
    END {
        p = -1
        if (c >= 3) {
            q = n[2] > 0 ? n[2] : n[3]
            if (q > 0) p = int(n[1] * 100 / q)
        }
        if (c >= 6) {
            fq = n[5] > 0 ? n[5] : n[6]
            if (fq > 0) {
                fp = int(n[4] * 100 / fq)
                if (fp > p) p = fp
            }
        }
        if (p >= 0) printf "%d\n", p
    }' <<< "$report"
}

# Build or check the references every chunk needs, once: the worker that takes the lock runs
# RUN_NAME/references, and the others wait for it. One whose job is no longer running loses the
# lock to a waiting worker. Returns the status the worker should stop with, if it should.
# shellcheck disable=SC2218 # False positive: the helpers above are defined before any call.
function prepare_references {
    local lock="$chunks/references.lock" generation owner told=""
    while [[ ! -e $chunks/references.done ]]; do
        if $stopping; then return 143; fi
        if [[ -e $chunks/references.failed ]]; then
            printf 'The references run %s/references failed; worker %d stops.\n' \
                "$run_name" "$worker" >&2
            return 1
        fi
        find_active_workers
        generation=$(newest_owner "$lock")
        owner=$(owner_of "$lock" "$generation")
        # Always advance the generation with take (even when resuming our own lock) so another
        # worker that saw us non-active moments earlier cannot take the same generation.
        if { [[ $owner == "$worker" ]] || [[ -z $owner ]] || ! is_active "$owner"; } &&
            take "$lock" "$generation"; then
            printf 'Worker %d builds or checks the references for every chunk: %s/references\n' \
                "$worker" "$run_name"
            acquire_ref_lock || return $?
            if $stopping; then
                release_ref_lock
                return 143
            fi
            export GENESIS_REF_LOCK_HELD=1
            run_forwarding "$script_dir/run-pipeline.sh" "${chunk_options[@]}" \
                -n "$run_name/references" -- "$sheet" "$@" --references_only true
            unset GENESIS_REF_LOCK_HELD
            release_ref_lock
            if ((status == 0)); then
                touch -- "$chunks/references.done"
            elif $stopping; then
                return "$status"
            else
                printf '%d\n' "$status" > "$chunks/references.failed"
                printf 'The references run failed (exit status %d); worker %d stops.\n' \
                    "$status" "$worker" >&2
                return "$status"
            fi
        else
            if [[ $told != "$owner" ]]; then
                printf 'Worker %d waits for worker %s to build or check the references.\n' \
                    "$worker" "$owner"
                told=$owner
            fi
            pause "$poll_seconds"
        fi
        if $stopping; then return 143; fi
    done
}

# The next chunk for this worker, in picked: one it claimed before; else one whose worker's job
# is no longer running; else one no worker has claimed, if scratch has room. Returns 1 when none
# is left, 2 when scratch is at least scratch_limit full (with percent in scratch_full_percent),
# 3 when stopping.
scratch_full_percent=""
# shellcheck disable=SC2218 # False positive: the helpers above are defined before any call.
function pick_chunk {
    picked=""
    scratch_full_percent=""
    if $stopping; then return 3; fi
    find_active_workers
    local part name claim generation owner
    local orphans=() unclaimed=()
    for part in "$chunks"/part-*.tsv; do
        name=$(basename -- "$part" .tsv)
        if [[ -e $chunks/$name.done || -e $chunks/$name.failed ]]; then continue; fi
        claim="$chunks/$name.claim"
        generation=$(newest_owner "$claim")
        owner=$(owner_of "$claim" "$generation")
        if [[ $owner == "$worker" ]]; then
            # Advance the generation with take so a racing adopter cannot run the same chunk.
            if take "$claim" "$generation"; then
                picked=$name
                return 0
            fi
        elif [[ -z $owner ]]; then
            unclaimed+=("$name")
        elif ! is_active "$owner"; then
            orphans+=("$name:$generation:$owner")
        fi
    done
    local orphan
    for orphan in ${orphans[@]+"${orphans[@]}"}; do
        if $stopping; then return 3; fi
        IFS=: read -r name generation owner <<< "$orphan"
        if take "$chunks/$name.claim" "$generation"; then
            printf 'Worker %d resumes chunk %s, claimed by worker %s, whose job is not running.\n' \
                "$worker" "$name" "$owner"
            picked=$name
            return 0
        fi
    done
    if ((${#unclaimed[@]} == 0)); then return 1; fi
    if ((scratch_limit > 0)); then
        local percent
        percent=$(scratch_percent)
        if [[ -n $percent ]] && ((percent >= scratch_limit)); then
            scratch_full_percent=$percent
            return 2
        fi
    fi
    if $stopping; then return 3; fi
    for name in "${unclaimed[@]}"; do
        if take "$chunks/$name.claim" 0; then
            picked=$name
            return 0
        fi
    done
    return 1
}

# Run chunks as worker number $worker until none is left to claim; exits.
function run_worker {
    trap 'stopping=true' TERM INT
    local finished picked_status number scratch_waited=0
    prepare_references "$@" || exit $?
    # References are already prepared for this whole run; chunk sub-runs must not run a nested
    # .../part-NNNN/references pre-step.
    export GENESIS_REF_LOCK_HELD=1
    # Share download slots dynamically across simultaneous workers via flock (nextflow.config);
    # keep the series-wide lock folder if already set for a whole-node serial group.
    export GENESIS_DOWNLOAD_LOCK_DIR="${GENESIS_DOWNLOAD_LOCK_DIR:-$chunks/download-locks}"
    mkdir -p -- "$GENESIS_DOWNLOAD_LOCK_DIR"
    while :; do
        if $stopping; then exit 143; fi
        picked_status=0
        pick_chunk || picked_status=$?
        if ((picked_status == 3)) || $stopping; then
            exit 143
        fi
        if ((picked_status == 2)); then
            if ((scratch_waited >= scratch_wait_seconds)); then
                printf 'Scratch stayed at least %d%% full; worker %d stops to be submitted again.\n' \
                    "$scratch_limit" "$worker" >&2
                exit 75
            fi
            printf 'Scratch is %d%% full (limit %d%%): worker %d waits to claim a chunk.\n' \
                "$scratch_full_percent" "$scratch_limit" "$worker"
            pause "$scratch_poll_seconds"
            scratch_waited=$((scratch_waited + scratch_poll_seconds))
            if $stopping; then exit 143; fi
            continue
        fi
        if ((picked_status != 0)); then break; fi
        scratch_waited=0
        number=${picked#part-}
        printf 'Worker %d: chunk %s, %d of %d: %s/%s\n' \
            "$worker" "$picked" "$((10#$number))" "$count" "$run_name" "$picked"
        run_forwarding "$script_dir/run-pipeline.sh" "${chunk_options[@]}" \
            -n "$run_name/$picked" -- "$chunks/$picked.tsv" "$@"
        if ((status != 0)); then
            if $stopping; then
                printf 'Worker %d stopped during chunk %s, which it resumes when run again.\n' \
                    "$worker" "$picked" >&2
            else
                printf '%d\n' "$status" > "$chunks/$picked.failed"
                printf 'Chunk %s failed (exit status %d); worker %d stops. Submit the run again %s\n' \
                    "$picked" "$status" "$worker" "to retry it." >&2
            fi
            exit "$status"
        fi
        touch -- "$chunks/$picked.done"
        if [[ -n ${GENESIS_PROGRESS_FILE:-} ]]; then
            printf '%s\n' "$picked" >> "$GENESIS_PROGRESS_FILE"
        fi
        if $stopping; then
            printf 'Worker %d stopped after chunk %s; run it again to continue.\n' \
                "$worker" "$picked" >&2
            exit 143
        fi
    done
    finished=$(find "$chunks" -maxdepth 1 -name 'part-*.done' | wc -l)
    finished=$((finished))
    if ((finished == count)); then
        printf 'All %d chunks of %s are done.\n' "$count" "$run_name"
    else
        printf 'Worker %d: no chunk left to claim; %d of %d chunks are done, %s\n' "$worker" \
            "$finished" "$count" "the others claimed by other workers or failed."
    fi
    exit 0
}

# Run a command in the background and wait for it, passing on SIGTERM and SIGINT: Slurm's
# warning before the walltime, and Ctrl-C, which a background command would otherwise ignore.
# Nextflow then stops its tasks before exiting. Sets status to the command's exit status, and
# stopping once signalled: a run that was finishing may still succeed. A worker (--worker) notes
# signals between runs too, to stop at the next chance.
child=""
stopping=false
function run_forwarding {
    "$@" &
    child=$!
    trap 'stopping=true; kill -TERM "$child" 2> /dev/null || true' TERM INT
    while :; do
        wait "$child" && status=0 || status=$?
        kill -0 "$child" 2> /dev/null || break
    done
    if [[ -n $worker ]]; then
        trap 'stopping=true' TERM INT
    else
        trap - TERM INT
    fi
}

run_folder="$workspace/$run_name"
publish_base="${persist_dir:+$persist_dir/$run_name}"
publish_base="${publish_base:-$run_folder}"
chunks="$run_folder/chunks"

# Skip split-sheet.py only for a fresh small local sheet with no existing outputs to filter out.
has_existing_outputs=false
if [[ -d $publish_base/output ]]; then
    has_existing_outputs=true
else
    for existing_part in "$publish_base"/part-*/output; do
        if [[ -d $existing_part ]]; then
            has_existing_outputs=true
            break
        fi
    done
fi
if ((chunk_size > 0)) && ! $remote_sheet && [[ $sheet != *.gz ]] && ! $has_existing_outputs &&
    [[ ! -e $chunks/plan.tsv ]] && (($(awk 'END {print NR}' "$sheet") <= chunk_size + 1)); then
    chunk_size=0
fi
count=1
if ((chunk_size > 0)); then
    # A worker's chunks were already split at submission time (--split-only); reuse plan.tsv
    # directly so an upstream edit to a remote sheet while jobs wait in the queue does not fail
    # workers with a sha256 mismatch.
    if [[ -n $worker && -e $chunks/plan.tsv ]] && ! $split_only; then
        count=$(awk -F '\t' '$1 == "chunks" {print $2}' "$chunks/plan.tsv")
    else
        count=$(pixi run --manifest-path "$repo_dir" \
            python "$script_dir/split-sheet.py" --chunk-size "$chunk_size" \
            --output-dir "$publish_base" --workflow "$workflow" "$sheet" "$chunks" |
            tail -n 1)
    fi
    if [[ ! $count =~ ^[0-9]+$ ]]; then
        printf 'Could not split %s into chunks\n' "$sheet" >&2
        exit 1
    fi
fi
if $split_only; then
    # Workers retry the chunks, and the references run, that failed. scripts/run-status.sh finds
    # their jobs by the label. Refuse a different label while jobs of the old label exist, since
    # new workers would not see the old ones as active and would steal their chunks.
    if ((chunk_size > 0 && count > 0)) && [[ -e $chunks/plan.tsv ]]; then
        if [[ -n $worker_label && -e $chunks/worker-label ]]; then
            old_label=$(< "$chunks/worker-label")
            if [[ -n $old_label && $old_label != "$worker_label" ]] &&
                command -v squeue > /dev/null; then
                existing=$(squeue --me -h -o '%k|%T' 2> /dev/null || true)
                while IFS='|' read -r comment _state; do
                    [[ $comment == "$old_label"-w* ]] || continue
                    suffix=${comment#"$old_label"-w}
                    if [[ $suffix =~ ^[0-9]+$ ]]; then
                        printf 'Run %s already has active worker label %s (%s); %s\n' \
                            "$run_name" "$old_label" "$comment" \
                            "use -J $old_label or wait for those jobs to end." >&2
                        exit 2
                    fi
                done <<< "$existing"
            fi
        fi
        rm -f -- "$chunks"/part-*.failed "$chunks/references.failed"
        if [[ -n $worker_label ]]; then
            printf '%s\n' "$worker_label" > "$chunks/worker-label"
        fi
        remaining=0
        for part in "$chunks"/part-*.tsv; do
            name=$(basename -- "$part" .tsv)
            if [[ ! -e $chunks/$name.done ]]; then
                remaining=$((remaining + 1))
            fi
        done
        refs_done=false
        if [[ -e $chunks/references.done ]]; then refs_done=true; fi
        printf 'chunks: %s\n' "$chunks"
        printf 'remaining: %d\n' "$remaining"
        printf 'references_done: %s\n' "$refs_done"
    fi
    printf '%d\n' "$count"
    exit 0
fi
if ((chunk_size > 0 && count == 0)); then
    printf 'All samples of %s already have outputs in %s; nothing to run.\n' \
        "$run_name" "$publish_base"
    exit 0
fi
if ((chunk_size > 0)) && [[ -e $chunks/plan.tsv ]]; then
    # Each chunk is a run of its own, with these settings.
    chunk_options=(-p "$profile" -w "$workspace" -R "$references" --workflow "$workflow"
        --chunk-size 0)
    if [[ -n $persist_dir ]]; then chunk_options+=(-P "$persist_dir"); fi
    if ! $clean_work; then chunk_options+=(--no-clean-work); fi
    if [[ -n $worker ]]; then
        run_worker "$@"
    fi
    # In a whole-node serial group, check/build references once under the shared lock before chunks
    # rather than per part-NNNN (whose run_name would also fail schema validation).
    if [[ -n ${GENESIS_SERIAL_GROUP:-} && ,$profile, == *,node,* && -z ${GENESIS_REF_LOCK_HELD:-} ]]; then
        trap 'stopping=true' TERM INT
        acquire_ref_lock || exit $?
        if $stopping; then
            release_ref_lock
            exit 143
        fi
        export GENESIS_REF_LOCK_HELD=1
        run_forwarding "$script_dir/run-pipeline.sh" "${chunk_options[@]}" \
            -n "$run_name/references" -- "$sheet" "$@" --references_only true
        release_ref_lock
        trap - TERM INT
        if ((status != 0)); then
            exit "$status"
        fi
        if $stopping; then
            exit 143
        fi
    fi
    # One after another, in order.
    number=0
    for part in "$chunks"/part-*.tsv; do
        number=$((number + 1))
        name=$(basename -- "$part" .tsv)
        if [[ -e $chunks/$name.done ]]; then
            continue
        fi
        rm -f -- "$chunks/$name.failed"
        printf 'Chunk %s, %d of %d: %s/%s\n' "$name" "$number" "$count" "$run_name" "$name"
        run_forwarding "$script_dir/run-pipeline.sh" "${chunk_options[@]}" \
            -n "$run_name/$name" -- "$part" "$@"
        if ((status != 0)); then
            if ! $stopping; then
                printf '%d\n' "$status" > "$chunks/$name.failed"
            fi
            printf 'Chunk %s did not finish (exit status %d); run this again to resume it.\n' \
                "$name" "$status" >&2
            exit "$status"
        fi
        touch -- "$chunks/$name.done"
        if [[ -n ${GENESIS_PROGRESS_FILE:-} ]]; then
            printf '%s\n' "$name" >> "$GENESIS_PROGRESS_FILE"
        fi
        if $stopping; then
            printf 'Stopped after chunk %s; run this again to continue.\n' "$name" >&2
            exit 143
        fi
    done
    printf 'All %d chunks of %s are done.\n' "$count" "$run_name"
    exit 0
fi

# Whole-node runs in a serial group can overlap with other runs sharing $references; serialize the
# brief --references_only check/build across runs before starting this single-chunk run.
if [[ -n ${GENESIS_SERIAL_GROUP:-} && ,$profile, == *,node,* && -z ${GENESIS_REF_LOCK_HELD:-} ]]; then
    has_ref_only=false
    for arg in "$@"; do
        if [[ $arg == --references_only ]]; then
            has_ref_only=true
            break
        fi
    done
    if ! $has_ref_only; then
        trap 'stopping=true' TERM INT
        acquire_ref_lock || exit $?
        if $stopping; then
            release_ref_lock
            exit 143
        fi
        ref_options=(-p "$profile" -w "$workspace" -R "$references" --workflow "$workflow"
            --chunk-size 0)
        if [[ -n $persist_dir ]]; then ref_options+=(-P "$persist_dir"); fi
        if ! $clean_work; then ref_options+=(--no-clean-work); fi
        export GENESIS_REF_LOCK_HELD=1
        run_forwarding "$script_dir/run-pipeline.sh" "${ref_options[@]}" \
            -n "$run_name/references" -- "$sheet" "$@" --references_only true
        unset GENESIS_REF_LOCK_HELD
        release_ref_lock
        trap - TERM INT
        if ((status != 0)); then
            exit "$status"
        fi
        if $stopping; then
            exit 143
        fi
    fi
fi

mkdir -p -- "$run_folder"
# Launch from the run folder so .nextflow/ history and .nextflow.log are kept with the run.
cd -- "$run_folder"
# The workflow lives in workflows/, so pass its config explicitly: Nextflow only looks for
# nextflow.config beside the script and in the launch folder. conf/WORKFLOW.config includes the
# shared nextflow.config.
run_forwarding pixi run --manifest-path "$repo_dir" \
    nextflow run "$repo_dir/workflows/$workflow.nf" \
    -c "$repo_dir/conf/$workflow.config" \
    --input "$sheet" \
    -profile "$profile" \
    --workspace "$workspace" \
    --run_name "$run_name" \
    --references "$references" \
    ${persist_args[@]+"${persist_args[@]}"} \
    "$@"
if ((status != 0)); then
    exit "$status"
fi

# The work folder: the run folder's, unless Nextflow arguments name another (relative to the run
# folder, where Nextflow runs), which may hold other runs' work too and is kept.
work="$run_folder/work"
own_work=true
arguments=("$@")
for ((i = 0; i < ${#arguments[@]}; i++)); do
    case "${arguments[i]}" in
        -w | -work-dir)
            work=${arguments[i + 1]:-}
            own_work=false
            ;;
    esac
done
if [[ $work != /* ]]; then work="$run_folder/$work"; fi
# Summarize a run that wrote trace files, while its work folder still exists.
traces=("$publish_base"/trace/execution_trace_*.txt)
if [[ -e ${traces[0]} && -d $work ]]; then
    "$script_dir/summarize-resources.sh" "$publish_base" "$work" ||
        printf 'Could not summarize resources in %s\n' "$publish_base" >&2
fi
if $clean_work && [[ -d $work ]]; then
    if $own_work; then
        rm -rf -- "$work"
        printf 'Deleted the work folder %s (pass --no-clean-work to keep it)\n' "$work"
    else
        printf 'Kept the work folder %s, which Nextflow arguments name\n' "$work"
    fi
fi
