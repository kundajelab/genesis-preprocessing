#!/usr/bin/env bash
set -euo pipefail
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)

# The Nextflow manager mostly waits on Slurm, so it needs a long walltime rather than many CPUs.
manager_queue=""
time_limit="2-00:00:00"
cpus=2
memory="8G"
log_dir="$HOME/logs/genesis"
job_name=""
serial=""
node=false
resources_given=false
resubmit=0
# Samples per chunk in a whole-node run, so that scratch holds one chunk's work at a time.
node_chunk_size=1000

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
  work folder deleted (run-pipeline.sh --keep-work keeps it).

ARGS:
    -h|--help: Show this message and exit.
    -Q|--manager-queue: Where the manager job runs (not the tasks; for those pass --queue to
        Nextflow): the QOS with nersc (default shared, at most 48 hours; workflow, for runs of up
        to 90 days, needs NERSC's approval and may require scrontab instead of sbatch), the
        partition with sherlock (default normal) or slurm (default regular).
    -T|--time: Walltime of the manager job. Default: $time_limit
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
        itself (the node profile, added to the run's), so none waits in the queue. -Q is then
        the node's QOS with nersc (default regular; e.g. preempt or debug, not shared), or its
        partition with sherlock or slurm. A sheet of more than $node_chunk_size samples runs in
        chunks of $node_chunk_size, one after another, each deleting its work folder when it
        succeeds (run-pipeline.sh --chunk-size sets another size). Not with -C or -M.
    --resubmit: When the job reaches its walltime with the run unfinished, submit it again, up
        to this many times, to resume the run once the job ends: for runs longer than a job may
        last. A run that fails, or a job cancelled or preempted, is not resubmitted.
        Default: $resubmit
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
if $node && $resources_given; then
    printf 'A whole-node job (-N) has all of the node: drop -C and -M.\n' >&2
    exit 2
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
            --chunk-size)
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
# A whole-node run adds the node profile to the run's, and chunks a long sheet. The chunk size
# comes first, so that one given to run-pipeline.sh replaces it.
if $node; then
    node_profile=$profile
    if [[ ,$profile, != *,node,* ]]; then node_profile="$profile,node"; fi
    if [[ -n $profile_index ]]; then
        arguments[profile_index]=$node_profile
        set -- --chunk-size "$node_chunk_size" "${arguments[@]}"
    else
        set -- -p "$node_profile" --chunk-size "$node_chunk_size" "${arguments[@]}"
    fi
fi
if [[ -z $job_name ]]; then
    # The sheet's folder as run-pipeline.sh names the run: a relative file's is the current one.
    folder=${sheet:-run}
    if [[ $folder != /* && $folder != http://* && $folder != https://* ]]; then
        folder="$PWD/$folder"
    fi
    job_name="genesis-$(basename -- "$(dirname -- "$folder")")-$(basename -- "${sheet:-run}" .tsv)"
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

# A serial group shares one Slurm name, so that singleton runs its jobs one at a time; the log
# keeps the run's own name. In Slurm's file name patterns a literal % is %%.
slurm_options=("--job-name=$job_name")
if [[ -n $serial ]]; then
    slurm_options=(
        "--job-name=genesis-serial-$serial"
        "--dependency=singleton"
        "--comment=$job_name"
    )
fi
# A whole node, or a few CPUs for a manager that mostly waits on Slurm. Slurm warns the job
# before its walltime, so that Nextflow can stop its tasks; on a node, with time to stop many
# and to resubmit the job.
warning=120
if $node; then
    slurm_options+=(--nodes=1 --exclusive)
    if [[ ,$profile, != *,nersc,* ]]; then
        # All the node's memory, which Perlmutter's whole-node QOSes give anyway.
        slurm_options+=(--mem=0)
    fi
    warning=300
else
    slurm_options+=("--cpus-per-task=$cpus" "--mem=$memory")
fi
# A requeued job would run its script again under the same job ID; --resubmit submits a new job
# instead, which resumes the run.
sbatch_options=(
    "${slurm_options[@]}"
    "--output=$log_dir/${job_name//%/%%}-%j.out"
    "--time=$time_limit"
    "--chdir=$PWD"
    --no-requeue
    "--signal=B:TERM@$warning"
    "${site_options[@]}"
)

command_line=$(printf '%q ' "$script_dir/run-pipeline.sh" "$@")
script=$(
    cat << EOF
#!/usr/bin/env bash
set -euo pipefail
echo "Nextflow manager: job \${SLURM_JOB_ID:-?} on \$(hostname)"
job_id=\${SLURM_JOB_ID:-}
# Jobs this run may still submit to resume itself when it reaches the walltime unfinished; each
# passes on one fewer.
resubmits=\${GENESIS_RESUBMITS:-$resubmit}
# Task jobs that Nextflow submits from here would inherit this job's SLURM_* settings (CPUs,
# memory, partition). Keep only SLURM_CONF, which the Slurm commands need.
unset \$(compgen -v SLURM_ | grep -vx SLURM_CONF) || true
# The log is a file, so print progress lines rather than redrawing the terminal.
export NXF_ANSI_LOG=false
export NXF_OPTS="$heap\${NXF_OPTS:+ \$NXF_OPTS}"
$environment
# Slurm sends this shell SIGTERM $warning seconds before the walltime (--signal); pass it on to
# run-pipeline.sh, which passes it on to Nextflow; Nextflow then stops its tasks (cancelling
# their jobs, or on a node killing them) rather than leaving them running. Each waits for the
# next to finish.
$command_line&
pid=\$!
stopped=false
trap 'stopped=true; kill -TERM "\$pid" 2> /dev/null || true' TERM
status=0
while :; do
    wait "\$pid" && status=0 || status=\$?
    kill -0 "\$pid" 2> /dev/null || break
done
# Stopped at the walltime, rather than cancelled, preempted or failed, when the time left
# (M:SS or H:MM:SS) is about Slurm's warning: submit the job again, to resume the run once this
# one ends.
if ((status != 0)) && \$stopped && ((resubmits > 0)) && [[ -n \$job_id ]]; then
    left=\$(squeue -h -j "\$job_id" -o %L 2> /dev/null || true)
    seconds=\$(awk -F : '/^[0-9]+(:[0-9]+)+\$/ {s = 0; for (i = 1; i <= NF; i++) s = s * 60 + \$i
        print s; exit} {print -1; exit}' <<< "\${left:--}")
    if ((seconds >= 0 && seconds <= $warning + 60)); then
        sbatch_options=($(printf '%q ' "${sbatch_options[@]}"))
        # A serial group's singleton already waits for this job to end.
        if ! [[ " \${sbatch_options[*]} " == *" --dependency=singleton "* ]]; then
            sbatch_options+=("--dependency=afterany:\$job_id")
        fi
        if next=\$(GENESIS_RESUBMITS=\$((resubmits - 1)) \\
            sbatch --parsable "\${sbatch_options[@]}" "\$0"); then
            echo "Out of time: submitted job \$next to resume the run once this one ends."
        else
            echo "Out of time, and could not submit a job to resume the run; submit it again." >&2
        fi
    fi
fi
exit "\$status"
EOF
)

mkdir -p -- "$log_dir"
job_id=$(printf '%s\n' "$script" | sbatch --parsable "${sbatch_options[@]}")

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
            squeue --me -n genesis-serial-$serial -o '%i %k %T %r'
EOF
fi
