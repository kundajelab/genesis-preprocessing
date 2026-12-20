#!/usr/bin/env bash
set -euo pipefail
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)

# The Nextflow manager mostly waits on Slurm, so it needs a long walltime rather than many CPUs.
# Whole-node jobs (-N) default to 12 hours instead of 48 for faster backfill, chaining via resubmit.
manager_queue=""
time_limit=""
cpus=2
memory="8G"
log_dir="$HOME/logs/genesis"
job_name=""
serial=""
node=false
resources_given=false
resubmit=1
simultaneous=10
simultaneous_given=false

function usage {
    cat << EOF
Usage: $0 [ARGS] [--] [RUN_PIPELINE_ARGS] INPUT.tsv [NEXTFLOW_ARGS]

Submit scripts/run-pipeline.sh as a Slurm job, so the Nextflow manager runs in the queue instead
of on the login node; it then submits each task as its own job. Returns once the job is queued.
* ARGS come first. Everything else is passed to run-pipeline.sh unchanged (see its --help), e.g.
  -p, -w, -R, -P, -n, --workflow, the sample sheet, then Nextflow arguments such as -resume.
* The job runs from the current folder, so relative paths work as with run-pipeline.sh.
* The walltime caps the whole run. A resubmitted run resumes where the last one stopped.
* A run that succeeds is summarized in resources_TIMESTAMP.tsv beside its trace files, and its
  work folder deleted (run-pipeline.sh --no-clean-work keeps it).
* run-pipeline.sh runs a sheet of more than 250 samples in chunks, one after another, so that
  scratch holds one chunk's work at a time (its --chunk-size sets another size; 0, none). With
  -N, up to --simultaneous-chunks chunks run at once, each on a node of its own.

ARGS:
    -h|--help: Show this message and exit.
    -Q|--manager-queue: Where the manager job runs (not the tasks; for those pass --queue to
        Nextflow): the QOS with nersc (default shared, at most 48 hours; workflow, for runs of up
        to 90 days, needs NERSC's approval and may require scrontab instead of sbatch), the
        partition with sherlock (default normal) or slurm (default regular).
    -T|--time: Walltime of the manager job. Default: 12:00:00 with -N, else 2-00:00:00
    -C|--cpus: CPUs for the manager job. Default: $cpus
    -M|--mem: Memory for the manager job; Nextflow gets 3/4 of it. Default: $memory
    -L|--log-dir: Folder for the manager's log. Default: $log_dir
    -J|--job-name: Slurm job name. Default: genesis-FOLDER-INPUT, FOLDER and INPUT the sample
        sheet's folder and basename without .tsv (e.g. genesis-Sorghum_bicolor-dap-seq-curated),
        as the default run name
    -S|--serial: Queue the run in serial group GROUP: Slurm runs one manager job of the group at
        a time, and starts the next when one ends, whether it succeeded, failed or was cancelled.
        The jobs share the Slurm name genesis-serial-GROUP (squeue --me -n genesis-serial-GROUP);
        the run's own name (-J) labels its log and is the job's comment (squeue -o '%i %k %T').
        GROUP: letters, digits, '.', '_' or '-'. See scripts/submit-series.sh to queue a list.
        Waiting jobs start in priority order, which matches submission order for identical jobs,
        but backfill or priority changes could reorder them.
    -N|--node: Run the pipeline in one job on a whole node: Nextflow runs the tasks on the node
        itself (the node profile, added to the run's), so none waits in the queue. -Q then sets
        the node's QOS with nersc: regular by default; -Q preempt to run preemptibly, at a lower
        charge; -Q debug for a trial of up to 30 minutes; not shared. With sherlock or slurm, -Q
        sets the node's partition. Not with -C or -M.
    --resubmit: When the job reaches its walltime with the run unfinished, submit it again, up
        to this many times, to resume the run once the job ends: for runs longer than a job may
        last. A preempted job always submits itself again, however many times it is preempted.
        A run that fails, or a job cancelled, is not resubmitted. A worker job (see
        --simultaneous-chunks) that finished a chunk always submits itself again at its
        walltime. Default: $resubmit
    --simultaneous-chunks: With -N, a sheet split into chunks (run-pipeline.sh --chunk-size) runs
        as up to this many worker jobs, each on a node of its own, that claim the chunks one at
        a time (run-pipeline.sh --worker): worker K is job NAME-wKK (Slurm comment too). The
        sheet is split here, before submitting. Submitting the run again resubmits the workers
        with no job queued or running, and retries the chunks that failed. With -S, the group
        shares this many whole-node lanes (genesis-serial-GROUP-w01..wKK), assigning each job to
        the least-loaded lane so up to this many nodes stay busy across the series. 1 runs one
        node at a time. Default: $simultaneous
EOF
}

while (($# >= 1)); do
    case "$1" in
        -h | --help)
            usage
            exit 0
            ;;
        -Q | --manager-queue)
            manager_queue=$2
            shift 2
            ;;
        -T | --time)
            time_limit=$2
            shift 2
            ;;
        -C | --cpus)
            cpus=$2
            resources_given=true
            shift 2
            ;;
        -M | --mem)
            memory=$2
            resources_given=true
            shift 2
            ;;
        -L | --log-dir)
            log_dir=$2
            shift 2
            ;;
        -J | --job-name)
            job_name=$2
            shift 2
            ;;
        -S | --serial)
            serial=$2
            shift 2
            ;;
        -N | --node)
            node=true
            shift 1
            ;;
        --resubmit)
            resubmit=$2
            shift 2
            ;;
        --simultaneous-chunks)
            simultaneous=$2
            simultaneous_given=true
            shift 2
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
if [[ -n $serial && ! $serial =~ ^[A-Za-z0-9._-]+$ ]]; then
    printf 'Serial group must be letters, digits, ".", "_" or "-", not: %s\n' "$serial" >&2
    exit 2
fi
if [[ ! $resubmit =~ ^[0-9]+$ ]]; then
    printf 'The number of resubmissions must be a whole number, not: %s\n' "$resubmit" >&2
    exit 2
fi
resubmit=$((10#$resubmit))
if $node && $resources_given; then
    printf 'A whole-node job (-N) has all of the node: drop -C and -M.\n' >&2
    exit 2
fi
if [[ ! $simultaneous =~ ^[0-9]*[1-9][0-9]*$ ]]; then
    printf 'The number of simultaneous chunks must be a number from 1, not: %s\n' \
        "$simultaneous" >&2
    exit 2
fi
simultaneous=$((10#$simultaneous))
if $simultaneous_given && ! $node; then
    printf 'Chunks run at once only on whole nodes: --simultaneous-chunks needs -N.\n' >&2
    exit 2
fi
if [[ -z $time_limit ]]; then
    if $node; then
        time_limit="12:00:00"
    else
        time_limit="2-00:00:00"
    fi
fi

# Read the profile and sample sheet from run-pipeline.sh's arguments, without changing them.
profile=""
profile_index=""
sheet=""
arguments=("$@")
i=0
while ((i < ${#arguments[@]})); do
    case "${arguments[i]}" in
        -p | --profile)
            profile=${arguments[i + 1]:-}
            profile_index=$((i + 1))
            i=$((i + 2))
            ;;
        -w | --workspace | -R | --references | -P | --persist-dir | -n | --run-name | --workflow | \
            --chunk-size | --worker | --worker-label | --scratch-limit)
            i=$((i + 2))
            ;;
        --)
            sheet=${arguments[i + 1]:-}
            break
            ;;
        -*)
            i=$((i + 1))
            ;;
        *)
            sheet=${arguments[i]}
            break
            ;;
    esac
done
if [[ -z $profile ]]; then
    profile=$("$script_dir/get-default-profile.sh")
fi
# A whole-node run adds the node profile to the run's.
if $node; then
    node_profile=$profile
    if [[ ,$profile, != *,node,* ]]; then node_profile="$profile,node"; fi
    if [[ -n $profile_index ]]; then
        arguments[profile_index]=$node_profile
        set -- "${arguments[@]}"
    else
        set -- -p "$node_profile" "${arguments[@]}"
    fi
fi
if [[ -z $job_name ]]; then
    # The sheet's folder as run-pipeline.sh names the run: a relative file's is the current one.
    folder=${sheet:-run}
    if [[ $folder != /* && $folder != http://* && $folder != https://* ]]; then
        folder="$PWD/$folder"
    fi
    sheet_base=$(basename -- "${sheet:-run}")
    sheet_base=${sheet_base%.gz}
    sheet_base=${sheet_base%.tsv}
    job_name="genesis-$(basename -- "$(dirname -- "$folder")")-$sheet_base"
fi

# Where the manager job goes, by site.
site_options=()
environment=""
case ",$profile," in
    *,nersc,*)
        if $node; then
            manager_queue=${manager_queue:-regular}
            if [[ $manager_queue == shared* || $manager_queue == workflow ]]; then
                printf 'A whole-node job (-N) needs a QOS of whole nodes, e.g. regular, preempt\n' >&2
                printf 'or debug, not %s.\n' "$manager_queue" >&2
                exit 2
            fi
        fi
        manager_queue=${manager_queue:-shared}
        if [[ $manager_queue == workflow ]]; then
            site_options=(--qos=workflow --constraint=cron)
        else
            site_options=("--qos=$manager_queue" --constraint=cpu)
        fi
        # Pull here, on the login node: pulls on compute nodes run out of memory.
        "$script_dir/pull-nersc-images.sh"
        environment="export GENESIS_IMAGES_PULLED=1"
        ;;
    *,sherlock,*)
        site_options=("--partition=${manager_queue:-normal}")
        ;;
    *,slurm,*)
        site_options=("--partition=${manager_queue:-regular}")
        ;;
    *)
        printf 'submit-pipeline.sh needs a Slurm profile (nersc, sherlock or slurm), not %s;\n' \
            "$profile" >&2
        printf 'pass one with -p, or run scripts/run-pipeline.sh directly.\n' >&2
        exit 2
        ;;
esac
if ! command -v sbatch > /dev/null; then
    printf 'sbatch not found: submit-pipeline.sh runs on a Slurm login node.\n' >&2
    exit 2
fi

# Nextflow's JVM gets 3/4 of the job's memory, leaving room for the shell and pixi; on a whole
# node, 8 GB, plenty for a chunk of the default size.
heap=""
if $node; then
    heap="-Xmx8g"
elif [[ $memory =~ ^([0-9]+)[Gg]$ ]]; then
    heap="-Xmx$((BASH_REMATCH[1] * 3 / 4 > 0 ? BASH_REMATCH[1] * 3 / 4 : 1))g"
elif [[ $memory =~ ^([0-9]+)[Mm]?$ ]]; then
    heap="-Xmx$((BASH_REMATCH[1] * 3 / 4))m"
fi

# A whole node, or a few CPUs for a manager that mostly waits on Slurm. Slurm warns the job
# before its walltime, so that Nextflow can stop its tasks; on a node, with time to stop many
# and to resubmit the job.
warning=120
resource_options=()
if $node; then
    resource_options=(--nodes=1 --exclusive)
    if [[ ,$profile, != *,nersc,* ]]; then
        # All the node's memory, which Perlmutter's whole-node QOSes give anyway.
        resource_options+=(--mem=0)
    fi
    warning=300
else
    resource_options=("--cpus-per-task=$cpus" "--mem=$memory")
fi

# The sbatch options of a job named NAME (its log's name too), with Slurm comment COMMENT, if
# any; in a serial group, named SERIAL_NAME instead, which the group's jobs share so that
# singleton runs them one at a time, and commented with NAME. In Slurm's file name patterns a
# literal % is %%. A requeued job would run its script again under the same job ID, at most
# MaxBatchRequeue times (5 on Perlmutter); instead, a job stopped by its walltime or preempted
# submits a new job, which resumes the run.
function set_sbatch_options {
    local name=$1 comment=$2 serial_name=$3
    local slurm_options=("--job-name=$name")
    if [[ -n $serial ]]; then
        slurm_options=("--job-name=$serial_name" "--dependency=singleton" "--comment=$name")
    elif [[ -n $comment ]]; then
        slurm_options+=("--comment=$comment")
    fi
    sbatch_options=(
        "${slurm_options[@]}"
        "${resource_options[@]}"
        "--output=$log_dir/${name//%/%%}-%j.out"
        "--time=$time_limit"
        "--chdir=$PWD"
        --no-requeue
        "--signal=B:TERM@$warning"
        "${site_options[@]}"
    )
}

# The job's script, running command_line, submitted with sbatch_options; worker_job says whether
# command_line is a chunk worker (run-pipeline.sh --worker).
function job_script {
    cat << EOF
#!/usr/bin/env bash
set -euo pipefail
echo "Nextflow manager: job \${SLURM_JOB_ID:-?} on \$(hostname)"
job_id=\${SLURM_JOB_ID:-}
# Jobs this run may still submit to resume itself when it reaches the walltime unfinished; each
# passes on one fewer, except after a worker's job that finished a chunk. Scratch-full exits
# (status 75) have their own cap so a stuck quota cannot burn whole nodes indefinitely.
resubmits=\${GENESIS_RESUBMITS:-$resubmit}
scratch_resubmits=\${GENESIS_SCRATCH_RESUBMITS:-3}
worker_job=$worker_job
export GENESIS_SIMULTANEOUS_CHUNKS=$simultaneous_env
export GENESIS_SLURM_JOB_ID=\$job_id
${serial:+export GENESIS_SERIAL_GROUP=$serial}
# A worker (run-pipeline.sh --worker) lists here the chunks it finished in this job.
progress=\$(mktemp "\${TMPDIR:-/tmp}/genesis-progress.XXXXXX")
export GENESIS_PROGRESS_FILE=\$progress
# Task jobs that Nextflow submits from here would inherit this job's SLURM_* settings (CPUs,
# memory, partition). Keep only SLURM_CONF, which the Slurm commands need.
unset \$(compgen -v SLURM_ | grep -vx SLURM_CONF) || true
# The log is a file, so print progress lines rather than redrawing the terminal.
export NXF_ANSI_LOG=false
export GENESIS_LOG_DIR=$(printf '%q' "$log_dir")
if [[ -n "$heap" && " \${NXF_OPTS:-} " != *" $heap "* ]]; then
    export NXF_OPTS="$heap\${NXF_OPTS:+ \$NXF_OPTS}"
fi
$environment
# Submit this script again as a new job, which waits for this one to end and then resumes the
# run, with this many walltime resubmissions left. No line continuations in this script: bash 4.4
# (Perlmutter's) drops the newline of a backslash-newline in a here-document within \$(...).
next=""
function submit_again {
    local options=($(printf '%q ' "${sbatch_options[@]}"))
    # A serial group's singleton already waits for this job to end.
    if ! [[ " \${options[*]} " == *" --dependency=singleton "* ]]; then
        options+=("--dependency=afterany:\$job_id")
    fi
    next=\$(GENESIS_RESUBMITS=\$1 GENESIS_SCRATCH_RESUBMITS=\${2:-\$scratch_resubmits} sbatch --parsable "\${options[@]}" "\$0")
}
# Slurm sets a job's preemption time when it selects the job to be preempted, then ends the job
# after the QOS's grace time (1 minute on Perlmutter) and KillWait (30 s more).
function is_preempted {
    local preempt_time
    preempt_time=\$(squeue -h -j "\$job_id" -O PreemptTime 2> /dev/null || true)
    [[ \$preempt_time =~ [0-9]{4}-[0-9]{2}-[0-9]{2}T ]]
}
# Slurm sends this shell SIGTERM $warning seconds before the walltime (--signal), or when it
# preempts or cancels the job; pass it on to run-pipeline.sh, which passes it on to Nextflow;
# Nextflow then stops its tasks (cancelling their jobs, or on a node killing them) rather than
# leaving them running. Each waits for the next to finish. A preempted job is submitted again at
# once, before the grace time runs out, however many times it is preempted.
$command_line&
pid=\$!
stopped=false
preempted=false
function on_term {
    stopped=true
    kill -TERM "\$pid" 2> /dev/null || true
    if ! \$preempted && [[ -n \$job_id ]] && is_preempted; then
        preempted=true
        if submit_again "\$resubmits"; then
            echo "Preempted: submitted job \$next to resume the run once this one ends."
        else
            echo "Preempted, and could not submit a job to resume the run; submit it again." >&2
        fi
    fi
}
trap on_term TERM
status=0
while :; do
    wait "\$pid" && status=0 || status=\$?
    kill -0 "\$pid" 2> /dev/null || break
done
# A run that finished after all needs no job to resume it.
if ((status == 0)) && [[ -n \$next ]]; then
    if scancel "\$next"; then
        echo "The run finished before the preemption: cancelled job \$next."
    else
        echo "The run finished before the preemption; cancel job \$next, which would rerun it." >&2
    fi
fi
# Stopped at the walltime, rather than cancelled, preempted or failed, when the time left
# (M:SS or H:MM:SS) is about Slurm's warning: submit the job again, to resume the run once this
# one ends. A worker that finished a chunk in this job uses none of its resubmissions.
finished=false
if [[ -s \$progress ]]; then finished=true; fi
rm -f -- "\$progress"
if ((status != 0)) && \$stopped && ! \$preempted && [[ -n \$job_id ]] &&
    { ((resubmits > 0)) || \$finished; }; then
    left=\$(squeue -h -j "\$job_id" -o %L 2> /dev/null || true)
    seconds=\$(awk -F : '/^[0-9]+(:[0-9]+)+\$/ {s = 0; for (i = 1; i <= NF; i++) s = s * 60 + \$i
        print s; exit} {print -1; exit}' <<< "\${left:--}")
    if ((seconds >= 0 && seconds <= $warning + 60)); then
        passed=\$((resubmits - 1))
        if \$finished; then passed=\$resubmits; fi
        if submit_again "\$passed"; then
            echo "Out of time: submitted job \$next to resume the run once this one ends."
        else
            echo "Out of time, and could not submit a job to resume the run; submit it again." >&2
        fi
    fi
fi
# A worker that stopped because scratch stayed full (status 75) gives up its node, and keeps its
# place: it submits itself again (up to scratch_resubmits times without progress; finishing a
# chunk resets the cap).
if ((status == 75)) && \$worker_job && ! \$preempted && [[ -n \$job_id ]]; then
    if \$finished || ((scratch_resubmits > 0)); then
        scratch_passed=\$((scratch_resubmits - 1))
        if \$finished; then scratch_passed=3; fi
        if submit_again "\$resubmits" "\$scratch_passed"; then
            echo "Scratch stayed full: submitted job \$next to continue once this one ends."
            status=0
        else
            echo "Scratch stayed full, and could not submit a job to continue; submit it again." >&2
        fi
    else
        echo "Scratch stayed full with no progress across resubmissions; stopping." >&2
    fi
fi
exit "\$status"
EOF
}

mkdir -p -- "$log_dir"

# Pick $1 least-loaded lanes in 1..simultaneous for whole-node serial group $serial, combining
# live squeue jobs with lanes recorded in GENESIS_SERIAL_LANES_FILE during a submit-series run.
queued=""
queued_loaded=false
chosen_lanes=()
function load_squeue {
    if ! $queued_loaded; then
        queued=$(squeue --me -h -o '%i|%j|%k' 2> /dev/null || true)
        queued_loaded=true
    fi
}

function pick_serial_lanes {
    local count=$1
    chosen_lanes=()
    local lane_counts=()
    local lane
    for ((lane = 1; lane <= simultaneous; lane++)); do
        lane_counts[lane]=0
    done
    local seen_ids=$'\n'
    local qid qname _qcomment suffix
    if [[ -n $queued ]]; then
        while IFS='|' read -r qid qname _qcomment; do
            [[ -n $qid ]] && seen_ids+="$qid"$'\n'
            if [[ $qname == "genesis-serial-$serial"-w* ]]; then
                suffix=${qname#"genesis-serial-$serial-w"}
                if [[ $suffix =~ ^[0-9]+$ ]] && ((10#$suffix >= 1 && 10#$suffix <= simultaneous)); then
                    lane=$((10#$suffix))
                    lane_counts[lane]=$((lane_counts[lane] + 1))
                fi
            fi
        done <<< "$queued"
    fi
    if [[ -n ${GENESIS_SERIAL_LANES_FILE:-} && -f $GENESIS_SERIAL_LANES_FILE ]]; then
        while IFS='|' read -r qid qname; do
            [[ -n $qid && $seen_ids == *$'\n'"$qid"$'\n'* ]] && continue
            [[ -n $qid ]] && seen_ids+="$qid"$'\n'
            if [[ $qname == "genesis-serial-$serial"-w* ]]; then
                suffix=${qname#"genesis-serial-$serial-w"}
                if [[ $suffix =~ ^[0-9]+$ ]] && ((10#$suffix >= 1 && 10#$suffix <= simultaneous)); then
                    lane=$((10#$suffix))
                    lane_counts[lane]=$((lane_counts[lane] + 1))
                fi
            fi
        done < "$GENESIS_SERIAL_LANES_FILE"
    fi
    local pick best best_count
    for ((pick = 0; pick < count; pick++)); do
        best=1
        best_count=${lane_counts[1]}
        for ((lane = 2; lane <= simultaneous; lane++)); do
            if ((lane_counts[lane] < best_count)); then
                best=$lane
                best_count=${lane_counts[lane]}
            fi
        done
        chosen_lanes+=("$best")
        lane_counts[best]=$((lane_counts[best] + 1))
    done
}

# Several chunks at once: split the sheet here, then submit a worker job per remaining chunk, up
# to --simultaneous-chunks, skipping workers already queued or running (by their Slurm comment).
if $node && ((simultaneous > 1)); then
    split=$(GENESIS_IMAGES_PULLED=1 "$script_dir/run-pipeline.sh" --split-only \
        --worker-label "$job_name" "$@")
    count=$(tail -n 1 <<< "$split")
    chunks=$(sed -n 's/^chunks: //p' <<< "$split")
    remaining=$(sed -n 's/^remaining: //p' <<< "$split")
    if [[ ! $count =~ ^[0-9]+$ ]]; then
        printf 'Could not split the sheet into chunks\n' >&2
        exit 1
    fi
    if ((count == 0)); then
        printf 'All samples of %s already have outputs; nothing submitted.\n' "$job_name"
        exit 0
    fi
    if ((count > 1)) || [[ -n $chunks && $remaining == 0 ]]; then
        remaining=${remaining:-$count}
        if ((remaining == 0)); then
            printf 'All %d chunks of %s are already done; nothing submitted.\n' "$count" "$job_name"
            printf '    status: %s %s\n' "$script_dir/run-status.sh" "$chunks"
            exit 0
        fi
        needed=$((remaining > 0 ? remaining : 1))
        workers=$((needed < simultaneous ? needed : simultaneous))
        if [[ -n $serial ]]; then
            simultaneous_env=$simultaneous
        else
            simultaneous_env=$workers
        fi
        load_squeue
        queued_comments=""
        active_workers=()
        while IFS='|' read -r _qid _qname qcomment; do
            [[ -n $qcomment ]] || continue
            queued_comments+="$qcomment"$'\n'
            if [[ $qcomment == "$job_name"-w* ]]; then
                suffix=${qcomment#"$job_name-w"}
                if [[ $suffix =~ ^[0-9]+$ ]]; then
                    active_workers+=("$((10#$suffix))")
                fi
            fi
        done <<< "$queued"
        to_submit=()
        active_count=${#active_workers[@]}
        slots_to_fill=$((workers > active_count ? workers - active_count : 0))
        for ((number = 1; number <= simultaneous && ${#to_submit[@]} < slots_to_fill; number++)); do
            label=$(printf '%s-w%02d' "$job_name" "$number")
            if ! grep -Fxq -- "$label" <<< "$queued_comments"; then
                to_submit+=("$number")
            fi
        done
        if [[ -n $serial ]] && ((${#to_submit[@]} > 0)); then
            pick_serial_lanes "${#to_submit[@]}"
        fi
        worker_job=true
        submitted=()
        newly_submitted=0
        lane_index=0
        for number in ${active_workers[@]+"${active_workers[@]}"}; do
            label=$(printf '%s-w%02d' "$job_name" "$number")
            submitted+=("$(printf '    worker %d: already queued or running (%s)' \
                "$number" "$label")")
        done
        for number in ${to_submit[@]+"${to_submit[@]}"}; do
            label=$(printf '%s-w%02d' "$job_name" "$number")
            serial_worker=""
            if [[ -n $serial ]]; then
                lane=${chosen_lanes[lane_index]}
                lane_index=$((lane_index + 1))
                serial_worker=$(printf 'genesis-serial-%s-w%02d' "$serial" "$lane")
            fi
            set_sbatch_options "$label" "$label" "$serial_worker"
            command_line=$(printf '%q ' "$script_dir/run-pipeline.sh" --worker "$number" \
                --worker-label "$job_name" "$@")
            job_id=$(job_script | sbatch --parsable "${sbatch_options[@]}")
            if [[ -n $serial && -n ${GENESIS_SERIAL_LANES_FILE:-} ]]; then
                printf '%s|%s\n' "$job_id" "$serial_worker" >> "$GENESIS_SERIAL_LANES_FILE"
            fi
            newly_submitted=$((newly_submitted + 1))
            if [[ -n $serial ]]; then
                submitted+=("$(printf '    worker %d: job %s (lane %s), log %s' \
                    "$number" "$job_id" "$serial_worker" "$log_dir/$label-$job_id.out")")
            else
                submitted+=("$(printf '    worker %d: job %s, log %s' "$number" "$job_id" \
                    "$log_dir/$label-$job_id.out")")
            fi
        done
        printf 'Submitted %d of %d workers for %d remaining of %d chunks (%s, %s, a whole node each):\n' \
            "$newly_submitted" "$workers" "$remaining" "$count" "${site_options[*]}" "$time_limit"
        printf '%s\n' "${submitted[@]}"
        printf '    status: %s %s\n' "$script_dir/run-status.sh" "$chunks"
        if [[ -n $serial ]]; then
            printf '    serial: group %s shares %d whole-node lane(s) (genesis-serial-%s-w01..w%02d).\n' \
                "$serial" "$simultaneous" "$serial" "$simultaneous"
        fi
        exit 0
    fi
fi

# One job: in a whole-node serial group, pick the least-loaded lane in 1..simultaneous.
serial_name="genesis-serial-$serial"
simultaneous_env=1
if $node && [[ -n $serial ]]; then
    load_squeue
    pick_serial_lanes 1
    serial_name=$(printf 'genesis-serial-%s-w%02d' "$serial" "${chosen_lanes[0]}")
    simultaneous_env=$simultaneous
fi
set_sbatch_options "$job_name" "" "$serial_name"
command_line=$(printf '%q ' "$script_dir/run-pipeline.sh" "$@")
worker_job=false
job_id=$(job_script | sbatch --parsable "${sbatch_options[@]}")
if $node && [[ -n $serial && -n ${GENESIS_SERIAL_LANES_FILE:-} ]]; then
    printf '%s|%s\n' "$job_id" "$serial_name" >> "$GENESIS_SERIAL_LANES_FILE"
fi

resources="$cpus CPUs, $memory"
if $node; then resources="a whole node"; fi
cat << EOF
Submitted the Nextflow manager as job $job_id (${site_options[*]}, $time_limit, $resources).
    log:    $log_dir/$job_name-$job_id.out
    status: squeue -j $job_id
EOF
if [[ -n $serial ]]; then
    cat << EOF
    serial: group $serial runs one job at a time; this one waits for those queued before it.
            squeue --me -n $serial_name -o '%i %k %T %r'
EOF
fi
