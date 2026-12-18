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
chunk_size=1000
clean_work=true

function usage {
    cat << EOF
Usage: $0 [ARGS] [--] INPUT.tsv [NEXTFLOW_ARGS]

Run a pipeline on exactly one sample sheet: a file, or an http(s) URL ending in .tsv, which
Nextflow reads directly. Each run saves the sheet it used beside its trace files.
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
        WORKSPACE/RUN_NAME/chunks/; a chunk that succeeds is marked there part-NNNN.done. The first chunk that fails stops the run; running the command
        again skips the chunks done and resumes the one that failed or was stopped. The same
        sheet and chunk size are then needed, or another run name. A sheet that fits in one
        chunk is an ordinary run; 0 runs the whole sheet as one run. Default: $chunk_size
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
    run_name="$(basename -- "$(dirname -- "$sheet")")/$(basename -- "$sheet" .tsv)"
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

# Run a command in the background and wait for it, passing on SIGTERM and SIGINT: Slurm's
# warning before the walltime, and Ctrl-C, which a background command would otherwise ignore.
# Nextflow then stops its tasks before exiting. Sets status to the command's exit status, and
# stopping once signalled: a run that was finishing may still succeed.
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
    trap - TERM INT
}

run_folder="$workspace/$run_name"
chunks="$run_folder/chunks"
# A local sheet of at most chunk_size lines after its header fits in one chunk, unless the run
# was split before; split-sheet.py then checks the sheet still matches.
if ((chunk_size > 0)) && ! $remote_sheet && [[ ! -e $chunks/plan.tsv ]] &&
    (($(wc -l < "$sheet") <= chunk_size)); then
    chunk_size=0
fi
if ((chunk_size > 0)); then
    count=$(pixi run --manifest-path "$repo_dir" \
        python "$script_dir/split-sheet.py" --chunk-size "$chunk_size" "$sheet" "$chunks" |
        tail -n 1)
    if [[ ! $count =~ ^[0-9]+$ ]]; then
        printf 'Could not split %s into chunks\n' "$sheet" >&2
        exit 1
    fi
    if ((count > 1)); then
        # Each chunk is a run of its own, with these settings, one after another.
        chunk_options=(-p "$profile" -w "$workspace" -R "$references" --workflow "$workflow"
            --chunk-size 0)
        if [[ -n $persist_dir ]]; then chunk_options+=(-P "$persist_dir"); fi
        if ! $clean_work; then chunk_options+=(--no-clean-work); fi
        number=0
        for part in "$chunks"/part-*.tsv; do
            number=$((number + 1))
            name=$(basename -- "$part" .tsv)
            if [[ -e $chunks/$name.done ]]; then
                continue
            fi
            printf 'Chunk %s, %d of %d: %s/%s\n' "$name" "$number" "$count" "$run_name" "$name"
            run_forwarding "$script_dir/run-pipeline.sh" "${chunk_options[@]}" \
                -n "$run_name/$name" -- "$part" "$@"
            if ((status != 0)); then
                printf 'Chunk %s did not finish (exit status %d); run this again to resume it.\n' \
                    "$name" "$status" >&2
                exit "$status"
            fi
            touch -- "$chunks/$name.done"
            if $stopping; then
                printf 'Stopped after chunk %s; run this again to continue.\n' "$name" >&2
                exit 143
            fi
        done
        printf 'All %d chunks of %s are done.\n' "$count" "$run_name"
        exit 0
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
publish_base="${persist_dir:+$persist_dir/$run_name}"
publish_base="${publish_base:-$run_folder}"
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
