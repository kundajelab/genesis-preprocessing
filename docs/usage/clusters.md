# Running on Perlmutter and Sherlock

Submit each run from a login node, in a checkout that compute nodes can read. To run the tss-seq
workflow:

```bash
pixi run submit-pipeline --workflow tss-seq /path/tss.tsv
```

`scripts/submit-pipeline.sh` submits the Nextflow manager as a Slurm job and returns once it is
queued; the manager then submits each task as its own job. It takes its own options first
(`--help` lists them), then passes everything else to `scripts/run-pipeline.sh` unchanged. The
manager job runs from the current folder with 2 CPUs and 8 GB by default, and its log goes to
`~/logs/genesis/` (`-L` to change). `-Q` chooses where the manager runs, not the tasks (with
`-N`, where the whole run is; see [Run on a whole node](#run-on-a-whole-node)): the
`shared` QOS on Perlmutter (at most 48 hours; `-Q workflow` for NERSC's `workflow` QOS, up to 90
days, once your project has access), the `normal` partition on Sherlock. Its walltime (`-T`) caps
the whole run. Two minutes before it, Nextflow is told to stop and cancels its task jobs; the
job then submits itself again, to resume the run once it ends (`--resubmit N` allows up to N such
resubmissions, 1 by default; `--resubmit 0`, none). Otherwise submit again (the config makes
resuming the default) to continue the run. A sheet of more than 250 samples runs in chunks, with
`-N` up to 10 at once, each on its own node; see [Chunks](#chunks). A run that succeeds deletes its `work/` folder, after summarizing its
resources; see [Work folders](#work-folders).

The scripts choose a profile for the host they run on, unless `-p` names one:

| Host | Default profile | Executor | Containers |
| --- | --- | --- | --- |
| Perlmutter (`NERSC_HOST=perlmutter`, or Slurm with `podman-hpc`) | `nersc` | Slurm | podman-hpc |
| Sherlock (Slurm with `apptainer`) | `sherlock` | Slurm | Apptainer |
| Anything else | `local,docker` | local | Docker |

Any other Slurm cluster is assigned `local,docker`, with a note on stderr. Specify the executor and
container system with `-p` (e.g. `slurm,apptainer`). `--queue` chooses where the task jobs go, and means what each site calls it:

| Profile | `--queue` is | Default |
| --- | --- | --- |
| `nersc` | a QOS; Perlmutter picks the partition | `shared` |
| `sherlock` | a partition | `normal` |
| `slurm` | a partition | `regular` |

For a short run you can instead keep the manager on the login node with `pixi run pipeline`
(or another `pipeline-*` task) under `tmux` or `nohup`; it takes the same arguments.

Each run lives in `WORKSPACE/RUN_NAME/`. On both clusters the default workspace is
`$SCRATCH/workspace`, which the site purges, so the outputs to keep, `output/` and `trace/`, go
to `PERSIST_DIR/RUN_NAME/` on project storage instead; `work/` stays on fast scratch.
PERSIST_DIR defaults to `$CFS/PROJECT/$USER/runs` with the `nersc` profile, PROJECT being your
default Slurm account (`sacctmgr show user $USER format=defaultaccount`), and
`$OAK/$USER/genesis/runs` with `sherlock`; pass `-P`/`--persist-dir` to use another folder. Where
there is no default (no `$OAK`), outputs stay in the workspace, with a warning. Elsewhere there
is no persist folder unless you pass one. Set it with `-P`, not in a site config:
`nextflow.config` derives the output paths before reading `-c` files.

References, and the indexes runs publish beside them, default to `references/` beside `runs/`,
since home folders are too small: `$CFS/PROJECT/$USER/references` with `nersc` and
`$OAK/$USER/genesis/references` with `sherlock`. Elsewhere they default to the checkout's
`references/`. Pass `-R`/`--references` to use another folder; either way, `scripts/run-pipeline.sh`
creates it if missing. Put each sheet's FASTAs and annotations there before a run. The templates
in `conf/sites/` show these settings; copy one outside the checkout and pass it with
`-c /path/site.config`.

## Run on a whole node

`-N`/`--node` runs the pipeline in one job on a whole node: Nextflow runs every task on that node
(the `node` profile, added to the run's), so none waits in the Slurm queue, where small tasks
otherwise spend far longer than they run.

```bash
pixi run submit-pipeline -N --resubmit 3 --workflow rna-seq /path/rna.tsv
pixi run submit-pipeline -N -Q preempt --workflow rna-seq /path/rna.tsv  # preemptible
pixi run submit-pipeline -N --simultaneous-chunks 4 --workflow rna-seq /path/rna.tsv
```

A sheet split into [chunks](#chunks) runs as several jobs at once, each on a node of its own:
see [Chunks on several nodes](#chunks-on-several-nodes).

- **Queue.** With `-N`, `-Q` sets the QOS of the node the whole run is on (without `-N`, it sets
  only the manager job's). On Perlmutter:
  - `regular` (the default) runs until the run finishes or the walltime.
  - `-Q preempt` runs preemptibly: the job is safe from preemption for its first 2 hours and is
    charged less after that, but may then be preempted. A preempted job submits itself again
    at once and resumes the run, however many times it is preempted; see **Walltime and
    preemption** below.
  - `-Q debug` gives at most 30 minutes, for trials.
  - `shared` gives at most half a node and is refused.

  On Sherlock or another Slurm cluster, `-Q` sets the node's partition. A whole node is charged
  whether or not its CPUs are busy.
- **Resources.** Tasks share the node's CPUs and memory, less 4 CPUs and 8% of the memory for
  Nextflow, podman-hpc and files in `/tmp`, which is held in memory on Perlmutter's compute
  nodes. Downloads from URLs run 16 at a time rather than 8.
- **Walltime and preemption.** A whole-node job defaults to 12 hours (`-T` overrides it, up to
  48 hours on Perlmutter `regular`; shorter walltimes backfill much faster). Five minutes before
  the walltime,
  Nextflow is told to stop and kills its tasks, and the job submits itself again to resume the
  run once it ends, up to `--resubmit N` times (1 by default). A preempted job (`-Q preempt`)
  gets a minute's notice: it submits itself again at once, however many times it is preempted,
  and Nextflow stops its tasks. Either way the current chunk keeps its work folder, so the new
  job resumes it. A worker job (see [Chunks on several nodes](#chunks-on-several-nodes)) that
  finished a chunk resubmits itself at its walltime without using up `--resubmit`. A job that fails, or that you cancel, is not resubmitted. If a preempted run
  finishes within its notice, the job cancels the resubmitted one.

## Chunks

`run-pipeline.sh`, and so `submit-pipeline`, runs a sheet of more than 250 samples in chunks of
250, each a run of its own, `RUN_NAME/part-NNNN`, with its output in
`PERSIST_DIR/RUN_NAME/part-NNNN/`. Each chunk deletes its work folder when it succeeds, so scratch
holds only the work of the chunks running. That can be a lot: 2.6 TB for 157 Sorghum DAP-seq
libraries (about 17 GB each, in `resources_*.tsv` as `scratch-gb`), and about 3 GB per RNA-seq
sample. A DAP-seq sample stays in its control's chunk, and the rows of a `merge_group` in one
chunk. Pass `--chunk-size N` (a `run-pipeline.sh` option, after `submit-pipeline`'s own) for
another size, or `--chunk-size 0` to run the whole sheet as one run. A smaller sheet is one
ordinary run. The chunks are kept in `WORKSPACE/RUN_NAME/chunks/`, where each chunk that succeeds
is marked `part-NNNN.done`. Before computing chunks, any sample or `merge_group` that already has
completed outputs under `PUBLISH_BASE/output/` or `PUBLISH_BASE/part-*/output/` is skipped (except
DAP-seq controls still referenced by an uncompleted treatment), so rows added to a sheet run in new
chunks without rerunning finished samples even after work folders have been deleted. Running it
again skips the chunks done and resumes the rest.

Without `-N`, or with `--simultaneous-chunks 1`, the chunks run one after another in one job, and
the first that fails stops the run.

### Chunks on several nodes

With `-N`, `submit-pipeline` splits the sheet on the login node and submits a worker job per
chunk, up to `--simultaneous-chunks` (10 by default), each on a whole node: worker K is the job
`NAME-wKK`, its Slurm comment too, with its own log. Each worker claims a chunk, runs it, and
claims the next, until none is left:

- **References first.** The first worker to start builds, or checks, every reference index the
  sheet needs, as the run `RUN_NAME/references` (the workflows' `--references_only`), while the
  others wait for it, so that no two build the same index. If its job stops running first, a
  waiting worker takes over. A failed references run stops every worker.
- **Order of claims.** A worker first resumes a chunk it claimed before (stopped by its walltime
  or preemption), then a chunk whose worker's job is not running (e.g. waiting in the queue
  after preemption), then the next chunk no worker has claimed.
- **Failures.** A chunk that fails is marked `part-NNNN.failed` and stops only its worker; the
  others carry on.
- **Scratch.** A worker claims no new chunk while scratch is at least 80% of your quota full
  (`run-pipeline.sh --scratch-limit`; `lfs quota`, space or inodes). It checks every 5 minutes for
  up to 20 minutes (adopting orphaned chunks meanwhile), then gives up its node and submits itself
  again (up to 3 times without progress; finishing a chunk resets the cap). The check is made when
  claiming: chunks already running keep growing, so leave headroom (see the sizes above), e.g.
  fewer simultaneous chunks, or smaller ones, for DAP-seq.
- **Downloads.** Per-node `DOWNLOAD_URLS` and `DOWNLOAD_SRA` concurrency is scaled down by the
  number of simultaneous workers (`GENESIS_SIMULTANEOUS_CHUNKS`), so external servers are not
  overwhelmed.
- **Preemption** and the walltime resubmit each worker as for one job (see
  [Run on a whole node](#run-on-a-whole-node)); Slurm's own requeue is not used, since Perlmutter
  holds a job requeued more than 5 times.

See how far the run has got, and which workers are queued or running:

```bash
pixi run run-status $SCRATCH/workspace/RUN_NAME   # or the chunks folder submit-pipeline printed
```

To recover, submit the same command again: it submits the workers with no job queued or running
and retries the chunks (and references run) that failed. Do not run `run-pipeline.sh` on the same
run meanwhile.

## Work folders

A run that succeeds is summarized in `resources_TIMESTAMP.tsv` beside its trace files, then its
`work/` folder is deleted, to keep scratch clean. Resuming that run later reruns every task, as
the cache refers to deleted work. Pass `--no-clean-work` to keep the folder, e.g. to inspect
intermediates. A run that fails or is stopped keeps its work folder, so that `-resume` continues
it; delete it yourself if you abandon the run. A work folder named with Nextflow's `-w` is never
deleted.

## Queue runs one at a time

To run many sheets without running them all at once, list them in a tab-separated file, one
`workflow<TAB>sample_sheet` per line (an optional `workflow<TAB>sample_sheet` header, blank lines
and `#` comments are skipped), and queue them as a series:

```bash
pixi run submit-series --dry-run series.tsv   # check every line and show the commands
pixi run submit-series series.tsv -T 1-00:00:00 -P /path/runs
```

`scripts/submit-series.sh` checks the whole file, then submits each run with
`submit-pipeline --serial GROUP` (the group defaults to the file's basename; `-S` sets it), passing
any arguments after the file to every run. It also records the series and its workspace, output and
log folders in `LOG_DIR/series-GROUP.tsv`, so you can watch the whole series in one screen — chunks,
completed/total samples, Slurm jobs, live worker log progress, scratch quota, and failure summaries:

```bash
pixi run series-status series --watch           # by serial group (uses LOG_DIR/series-GROUP.tsv)
pixi run series-status series.tsv --watch 30    # or directly from a series TSV
```

The manager jobs share the Slurm name
`genesis-serial-GROUP` and Slurm's `singleton` dependency, so only one runs at a time: when it ends,
whether it succeeded, failed, ran out of walltime or was cancelled, the next one queued becomes
eligible and waits in the queue like any other job. Runs start in priority order, which on
Perlmutter and Sherlock follows submission order. Each run keeps its own log name, and its name is
the job's comment (Perlmutter's `sacct` does not keep comments, so for a finished job look at its
log name):

```bash
squeue --me -n genesis-serial-series -o '%i %k %T %r'   # the waiting runs show reason Dependency
```

Add runs to a group at any time, with another series or `submit-pipeline -S GROUP`; cancel a waiting
one with `scancel`. A run stopped by its walltime resubmits itself into the group (see
`--resubmit`), so it continues at the end of the line; otherwise submit it again.

With `-N`, the group shares a pool of `--simultaneous-chunks` whole-node lanes (10 by default),
named `genesis-serial-GROUP-w01` through `genesis-serial-GROUP-wKK`, each using Slurm's `singleton`
dependency. Both multi-chunk workers and single-chunk runs are assigned to the least-loaded lanes,
so up to `--simultaneous-chunks` nodes stay busy across the series rather than piling single-chunk
runs onto lane 1. Concurrent whole-node runs in the group serialize reference index checks/builds
through a shared lock in `REFERENCES` and share one download-concurrency pool. Pass
`--simultaneous-chunks 1` to run strictly one whole node at a time.

## Perlmutter (NERSC)

```bash
cd ~/genesis-preprocessing
pixi run submit-pipeline --workflow dap-seq /path/samples.tsv
```

**Images.** Compute nodes only run images that podman-hpc has pulled and squashed into
`$SCRATCH/storage`; a task that pulls for itself runs out of memory. So, for the `nersc`
profile, `scripts/run-pipeline.sh` first runs `podman-hpc pull` for every image pinned in
`conf/genesis-images.lock`, on the login node. That takes about 3 minutes the first time; images
already squashed are skipped, since every pull counts against Docker Hub's unauthenticated
limit, and a pull that was interrupted earlier is completed. A first launch therefore needs
Docker Hub to be reachable. The pins carry no registry and
Perlmutter's Podman only searches `registry.suse.com`, so `podman.registry` is `docker.io`.

**Podman.** Nextflow runs containers with `podman`, but on Perlmutter that must be podman-hpc.
`scripts/run-pipeline.sh` puts `scripts/podman-hpc-bin/` first on `PATH`, whose `podman` runs
`podman-hpc`; Slurm passes `PATH` on to the jobs. Containers run as root (`--user 0:0`), which
podman-hpc maps to you, so task files are yours. `--userns=keep-id` would do the same, but
podman-hpc then copies the whole image into the node's `/tmp`, which is held in memory and
counts against the job (1.7 GB for the SPP image). Rootless containers also drop your
supplementary groups, so `--group-add keep-groups` keeps them: without it, a task cannot read a
file that only your project group may read, such as another member's shared references.

**Account and QOS.** Jobs are charged to your default NERSC project. For another project, or
another QOS for one run, set `SBATCH_ACCOUNT` or `SBATCH_QOS` in your shell; `sbatch` reads them
and they override the job scripts' settings. Avoid setting `process.clusterOptions`: it holds
the profile's QOS and memory settings. Jobs use the `shared` QOS (`--queue`, which is a QOS
here), which is charged only for the cores and memory used and allows at most half a node for 48 hours, so the
profile caps each task at 128 CPUs, 247 GB and 48 hours. Without a QOS, NERSC would use `debug`,
which is limited to 30 minutes.

**Memory.** Each job asks Slurm for 512 MB more than its task, for podman-hpc's own processes;
the container itself stays limited to the task's memory. Files a tool writes to `/tmp` also count
against the job's memory, so a task that writes large temporary files should keep them in its
work folder, as ATAC_FILTER does.

**Scheduling.** As [NERSC recommends](https://docs.nersc.gov/jobs/workflow/nextflow/), the
profile checks Slurm every 5 minutes and submits at most 20 jobs a minute, 15 at a time. Each
pipeline stage therefore waits up to 5 minutes, which matters only for short tasks; the `test`
profile (`-p nersc,test`) checks every minute and caps tasks at 1 CPU, 2 GB and 5 minutes. A
`shared`-QOS manager suits campaigns of up to 48 hours; NERSC's `workflow` QOS (`pixi run
submit-pipeline -Q workflow`) is meant for longer ones. `submit-pipeline` pulls the images on the
login node before submitting, since pulls inside jobs run out of memory.

**Checking a setup.** A stub run starts every task in its container without running the tools.
The scheduler may start it sooner with a shorter walltime:

```bash
pixi run submit-pipeline -T 00:30:00 -p nersc,test --workflow tss-seq /path/samples.tsv -stub-run
```

## Sherlock (Stanford)

```bash
pixi run submit-pipeline --workflow rna-seq /path/samples.tsv
```

The `sherlock` profile submits to the `normal` partition (`--queue`, a partition here, selects
another) and
runs the images with Apptainer. Nextflow pulls each image once, on the login node, into
`$SCRATCH/workspace/apptainer_cache`, where compute nodes read it. Set the Slurm account, if you
need one, with `SBATCH_ACCOUNT`. References default to `$OAK/$USER/genesis/references`, which
needs `$OAK` set (your group has Oak storage); otherwise pass `-R`/`--references`, e.g. a folder on
`$GROUP_HOME`. Outputs are kept in `$OAK/$USER/genesis/runs/RUN_NAME/` by default; without `$OAK`,
pass `-P` with a folder on `$GROUP_HOME`: `$HOME` is small and `$SCRATCH` is purged.
