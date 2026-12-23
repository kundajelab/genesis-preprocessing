# DAP-seq reference guide

Genesis is a Nextflow DSL2 pipeline for single-end and paired-end plant DAP-seq.
It downloads libraries, derives reference indexes and chromosome sizes, aligns
with bwa-mem3, inspects raw reads with FastQC, runs SPP and alignment QC, generates deepTools coverage tracks,
calls MACS3 peaks against each treatment's assigned control, and quantifies peaks.

![Genesis DAP-seq workflow metro map](../../docs/images/genesis_metro_map.svg)

[Diagram source and interpretation](../../docs/diagrams/README.md)

The curated DAP sheets, one per species (`curated-sample-sheets/<Species>/dap-seq-curated.tsv`),
are in the
[Stanford-Genesis Hugging Face bucket](https://huggingface.co/buckets/Stanford-Genesis/genesis-curation).
[`samplesheets/dap-seq-test.tsv`](../../samplesheets/dap-seq-test.tsv) has 27 of their libraries
for testing: 14 Sorghum and A. thaliana treatments from 10 studies, each with its control, SE
and PE, in 11 experiments, 3 of which merge 2 libraries. Use one sheet per analysis; [samplesheets/README.md](../../samplesheets/README.md)
describes the references each needs.

## Install and run

Install [Pixi](https://pixi.sh/), then install the project and its Python tools:

```bash
pixi run install-all
```

Place each sheet's gzipped reference FASTA under `references/`, using the exact
basename in `reference_fasta`. Reference genomes are not downloaded automatically.
The `GET_REFERENCES` subworkflow (`modules/common/get_references.nf`) builds each
reference's chromosome sizes and bwa-mem3 index (in `<id>.bwa-mem2/`) and publishes them
beside the FASTA, with `<fasta>.sha256`. Its first line is the SHA-256 of the compressed FASTA (in
`sha256sum` format); each further line records a product's size in bytes. Every run,
including resume, rehashes each FASTA. It reuses `<id>.chrom.sizes` and
`<id>.bwa-mem2/` only when the hash matches and every product is present at its
recorded size; otherwise it rebuilds both and saves a new record. Replacing or
re-compressing a FASTA, or a replaced or partly copied product, therefore rebuilds
automatically. Stub runs (`-stub-run`) never publish into the references folder. Distinct FASTA basenames
must not collapse to the same reference ID after removing their suffix. The first
resume after generating references can rerun downstream tasks as inputs move to
published paths; subsequent resumes reuse computation.

Run exactly one sheet per invocation. On Perlmutter or Sherlock, submit the run as a Slurm job
([running on Perlmutter and Sherlock](clusters.md)); locally, `pixi run pipeline` runs it with
Docker, which suits debugging on a small sheet. Pixi always runs from the checkout folder, so give
sheets elsewhere as absolute paths:

```bash
# Show wrapper options.
pixi run pipeline --help

# Submit a run on Perlmutter or Sherlock; the cluster profile is chosen automatically.
pixi run submit-pipeline --workflow dap-seq -R /path/references /path/dap.tsv

# Continue a previous run using Nextflow's task cache.
pixi run submit-pipeline --workflow dap-seq -R /path/references /path/dap.tsv -resume

# Debug locally with Docker on the test sheet (27 libraries, 74 GB of FASTQ).
pixi run pipeline --workflow dap-seq samplesheets/dap-seq-test.tsv
```

You can also call `scripts/run-pipeline.sh` directly, from any folder; relative paths
then resolve from your current folder. Either way, Nextflow runs in the checkout's
Pixi environment. Choose the profile with `-p`/`--profile`
rather than Nextflow's `-profile`, which the script already sets. Without `-p`,
`scripts/get-default-profile.sh` chooses `nersc` on Perlmutter, `sherlock` on Sherlock and
`local,docker` elsewhere. A profile names an executor and a software environment together:
`nersc` is Slurm with podman-hpc, and `sherlock` is Slurm with Apptainer, on the `normal`
queue (select another with `--queue`, which is a QOS with `nersc`). Locally built images must be published with
approval before a cluster can use them. Cluster work, cache, reference, and output paths must
be visible to compute nodes and writable by the user; see
[running on Perlmutter and Sherlock](clusters.md).

The sheet can be a file or an `http(s)` URL ending in `.tsv`, which Nextflow reads
directly. Each run lives in `WORKSPACE/RUN_NAME/`, where `RUN_NAME` defaults to the sheet's
folder and basename without `.tsv`, for a URL too (e.g. `Sorghum_bicolor/dap-seq-curated`, so
alike-named sheets of different species get their own folders; override with `-n`/`--run-name`). The default workspace,
from `scripts/get-default-workspace.sh`, is `$SCRATCH/workspace` when `$SCRATCH`
is set and `workspace/` in this repository otherwise; override it with
`-w`/`--workspace`. A run folder contains:

- `work/`: the Nextflow work directory, deleted when the run succeeds (`--no-clean-work` keeps it).
- `output/`: published results.
- `trace/`: timestamped execution report, timeline, trace, and DAG files, and
  `samplesheet_TIMESTAMP.tsv`, the sheet the run read.
- `.nextflow.log` and `.nextflow/`: the wrapper launches Nextflow from the run
  folder, so `-resume` uses that run's history.

With `-P`/`--persist-dir DIR`, `output/` and `trace/` go to `DIR/RUN_NAME/` instead, for storage
that is kept when the workspace is purged; the rest stays in the run folder. It defaults to
project storage on Perlmutter and Sherlock, and to none elsewhere.

Use `-R`/`--references /path` to choose the reference location; the wrapper creates it if
missing. It defaults to project storage on Perlmutter and Sherlock (see
[running on Perlmutter and Sherlock](clusters.md)) and to `references/` in this repository
elsewhere. Like the sheet and `-w`, a relative `-R` resolves from your current folder, whereas
relative paths in Nextflow arguments resolve against the run folder. Nextflow keeps
intermediate FASTQs and BAMs in the work directory, which `-resume` needs. The wrapper deletes it
once a run succeeds, after summarizing the run's resources; a run that fails or is stopped keeps
it, so `-resume` continues where it stopped. Pass `--no-clean-work` to keep it after success too,
e.g. to inspect intermediates; resuming a run whose work was deleted reruns every task. A work
directory that Nextflow arguments name (`-w`) is never deleted. Task scripts run with
`bash -euxo pipefail`, so each task's `.command.log` records the commands it ran.

```bash
# Path to the most recent execution report (optional argument: WORKSPACE).
pixi run get-latest-report
# Follow a task's log by the hash Nextflow prints, hiding `set -x` lines.
pixi run watch-log ab/123456
# Totals for a run (hours, disk, utilization) in PERSIST_DIR/RUN_NAME/resources_TIMESTAMP.tsv,
# TIMESTAMP that of its latest trace files, with any executor, from its trace files and work
# folder. scripts/run-pipeline.sh runs it when a run succeeds, before deleting the work folder;
# run it yourself for a run that failed, while its work folder exists.
pixi run summarize-resources PERSIST_DIR/RUN_NAME
```

## Sample sheet

The header and column order are fixed:

```tsv
sample_id	species	read1_url	read2_url	control_sample	reference_fasta	merge_group
tf_rep1	Arabidopsis_thaliana	https://example.org/tf_rep1.fastq.gz	-	control	TAIR10.fa.gz	tf
tf_rep2	Arabidopsis_thaliana	https://example.org/tf_rep2.fastq.gz	-	control	TAIR10.fa.gz	tf
control	Arabidopsis_thaliana	https://example.org/control.fastq.gz	-	-	TAIR10.fa.gz	control
```

Use `-` for an absent mate or control. A mate URL selects paired-end processing.
Sample IDs must be unique within the sheet. Every assigned control must appear
in the same sheet, have `control_sample = -`, and match the treatment's species,
reference, and layout. Controls receive alignment, QC, and tracks; treatments
also receive peaks and quantification. Multiple treatments can share a control.
The whole sheet is validated before any task starts: nf-schema checks it against
`assets/dap-seq.samples.schema.json` (required values, patterns, unique sample IDs), then
`workflows/dap-seq.nf` checks the exact header, the reference FASTAs, reference IDs, control
assignments and merge groups.

### Merged experiments

Treatments that share a `merge_group` are one experiment (a TF in one study: its replicates and
re-sequenced runs), whose peaks are called once. A blank `merge_group` is the row's own
`sample_id`, and a group of one row is analysed as before. Each library is downloaded, aligned
and checked on its own (FastQC, metadata, SPP and alignment QC, MultiQC); then the experiment's
main BAMs, and for paired-end libraries their read 1 BAMs, are merged (`MERGE_SAMPLE_BAM`,
`samtools merge`), and the merged sample gets the tracks, peaks and scores, published under the
`merge_group`. Its libraries get no tracks or peaks of their own.

Peaks are called against the controls the experiment's rows name in `control_sample`: that
control as it is, when they name one, or else all of them merged, as `<merge_group>_control`,
which is used only for peak calling. Controls keep their own `merge_group` (blank, or their
`sample_id`), and are tracked on their own as before. An experiment's treatments must share a
species, reference and layout; a control may not share a `merge_group`, and a `merge_group` of
several rows, or its merged control's name, may not be any row's `sample_id`.
`scripts/split-sheet.py` keeps an experiment's rows, and their controls, in one chunk.

A library skipped at download (below) is left out of its experiment's merge, with a warning in
the log, and the rest are merged. Every experiment's `<merge_group>.merge.tsv` records its
libraries, one per row: `sample_id`, `role` (`treatment` or `control`), `status` (`included`,
`skipped`, or `missing` when the run stopped before the library was aligned) and the skip
`reason`. An experiment with no treatment left is not merged, and one with no control left gets
no peaks; both are warned about.

For interspecies DAP, distinguish the TF-source organism from the organism whose DNA
was assayed. The alignment reference must describe that DNA. Preserve the original
sheet labels, and record the separate biological identities in the curation metadata
([genesis-curation](https://github.com/kundajelab/genesis-curation));
do not infer both from a single species label.

Reference names are gzipped FASTA basenames ending in `.fa.gz`, `.fasta.gz`, or
`.fna.gz`. Identifiers and filenames may contain letters, digits, underscores,
periods, and hyphens, with a letter, digit, or underscore first. Read URLs must
be HTTP or HTTPS. Each sample is downloaded by its own task. When a sample's URLs
are ENA's FASTQs of one whole SRA run (`.../RUN/RUN.fastq.gz`, or `RUN_1` and
`RUN_2`), `DOWNLOAD_SRA` fetches the run's `.sra` file from NCBI's AWS copy
instead, up to 32 samples at once, checks it against NCBI's MD5, and converts it
with `fastq-dump`, slices of its spots in parallel streamed straight into gzip,
into FASTQs whose decompressed bytes are ENA's, read names included. Like ENA's `RUN_1` and
`RUN_2`, they hold only the spots with both mates; the task's log counts the others. Runs loaded
from BAM, which store aligned reads, are converted by `fasterq-dump` through an uncompressed FASTQ
instead, which takes more disk and up to about 4 GB of memory. A transfer that stays under
2 MB/s for 5 minutes is abandoned. If the run is unavailable (an HTTP failure, a
stalled transfer, an MD5 mismatch) or converts to another layout (other reads, or no
complete spot), the sample is
fetched from its URLs instead, with a warning and the reason in the run's log;
any other conversion failure stops the run. `DOWNLOAD_URLS` fetches those samples,
and all others, from their URLs as given, up to eight samples at once, since ENA
refuses clients with too many connections; mates with matching basenames are fine.
`--sra_locate_url` sets NCBI's locator. If the locator itself fails, the run is fetched from
NCBI's public bucket on AWS (`https://sra-pub-run-odp.s3.amazonaws.com/sra/RUN/RUN`, or the
`SRA_DIRECT_URL` environment variable's prefix) and checked against the bucket's size instead of
NCBI's MD5. A URL that fails is fetched from its alternatives in
`--url_alternatives`, comma-separated `PREFIX=ALTERNATIVE` pairs; by default CNCB's FTP server
for its HTTPS one (`download.cncb.ac.cn` and `download.big.ac.cn`), the same files. A mate's URLs
are tried in turn, in rounds, for up to an hour without progress per attempt, so a server that
recovers is used again; a transfer that drops or crawls (under 256 KB/s for 5 minutes) is
resumed where it stopped.

A sample that still cannot be fetched on its last attempt (the server is unreachable, or the
file is not a complete gzip file of whole FASTQ records) is skipped rather than stopping the run:
the run's log warns, and the sample's output folder holds only `SAMPLE.failure-reason.txt`, one
line starting `Download failed:`, `SAMPLE.download-errors.log`, every failed try, and
`SAMPLE.download-last-failure.txt`, the timestamp of the run that failed (as in its trace file
names). A treatment whose control was skipped gets no peaks, with a warning, and MultiQC reports
only the samples downloaded. On `-resume`, skipped samples are fetched again; once one is, the
reason and the log are deleted. The timestamp file stays: later runs read it to reuse that
download rather than the cached failure, so keep it with the sample's outputs. A local failure (a
file that could not be written) still stops the run.

## Analysis choices

The main workflow uses bwa-mem3 for alignment. With these options its records match bwa-mem2's,
except for a few repeat reads where bwa-mem3 fixes bwa-mem2's inconsistent scores, and for
the `MQ` and `HN` tags it adds; it is about four times as fast.

Main and first-read QC alignments use **full reads**; only SPP's input is cut
(see below). Read length is inferred
from up to the first 100 reads per mate and recorded as metadata; it is not a
trimming instruction. Inspected reads must be nonempty, structurally valid, and
uniform in length across mates. Reads fetched from their URLs are fully
decompressed, which checks gzip integrity; first-read
line counts must be divisible by four, and paired FASTQs must have equal line
counts. Genome size is the sum of chromosome sizes derived from the FASTA.

The main BAM retains primary mapped alignments, including **MAPQ 0**.
`samtools view -F 2308` excludes unmapped, secondary, and supplementary records.
There is no MAPQ threshold, NH weighting, or separate deduplication step in the
alignment. QC aligns full first reads as an unpaired library, used for
first-read statistics and tracks; for a single-end library that is the main
alignment, reused rather than repeated. A third alignment, for SPP only, uses first
reads cut to their first 50 bases (`--spp_read_length`). Each sample's alignment
provenance records the bwa-mem3 version, layout, read length, flag exclusion,
options, and the QC and SPP read policies.

The currently pinned alignment image contains bwa-mem3 **0.16.0**, the newest bioconda build
for all four platforms the environment locks.

BWA defaults are `-K 10000000 -k 19 -c 500 -T 30`. Override them with
`--bwa_batch_size`, `--bwa_seed_length`, `--bwa_max_seed_occurrences`, and
`--bwa_score_threshold`; each must be a positive integer.
Parameters are validated against `assets/dap-seq.params.schema.json` (nf-schema) before any
task runs, and parameters that differ from the defaults are logged at startup.

SPP uses the unmodified, vendored upstream `run_spp.R` revision
[`6984a713aba0218b76bacc63f2fb5087425fd6a3`](https://github.com/kundajelab/phantompeakqualtools/blob/6984a713aba0218b76bacc63f2fb5087425fd6a3/run_spp.R),
with shift range `-s=-0:2:400`, GNU awk, and first reads cut to 50 bases
before alignment, as in ENCODE's cross-correlation QC. With full-length reads as
long as the fragments (e.g. 151-base reads of ~140-base DAP-seq fragments), the
read-length phantom peak hides the fragment peak and SPP cannot estimate a
fragment length. Cutting before alignment, not after, puts the phantom peak at
the cut length, so NSC and RSC keep their usual meaning. If SPP still finds no
fragment peak, QC records a row with `NA` estimates instead of failing.
The provenance and differences from the historical Sherlock script are explained
in [vendor/phantompeakqualtools/README.md](../../vendor/phantompeakqualtools/README.md).
SPP scores can differ from the old workflow because of the aligner, read lengths,
and upstream correlation-baseline changes.

MACS3 uses `BAM` for SE and `BAMPE` for PE, the assigned control, inferred genome
size, and its remaining defaults. In particular, MACS3's default `--keep-dup=1`
limits identical-position/strand SE tags or identical PE fragments during peak
calling. It still reads alignments carrying the BAM duplicate flag; marking a
BAM is not the same as excluding those records. Thus retaining duplicates in the
alignment BAM does not mean peak calling retains every duplicate observation.

For an SE sample, MACS3 builds its fragment-size model from paired + and - strand
peaks, and stops when it finds fewer than 100 (`MACS3 needs at least 100 paired
peaks at + and - strand to build the model, but can only find 88!`), as weakly
enriched libraries can. Such a sample gets no peaks and no quantification, but the
run continues: `CALL_PEAKS` publishes `<sample_id>.failure-reason.txt` with MACS3's
message, instead of its MACS3 outputs, and the run's log warns about it. PE samples
(`BAMPE`) take fragment sizes from their pairs and build no model. Any other MACS3
failure stops the run.

Tracks and primary-weighted quantification use the retained BAM, without a
separate duplicate filter; paired read ends count independently in quantification.
Consequently, excluding duplicate records can change coverage and quantification
even when peak calls remain unchanged. These behaviors describe the current
implementation, not a recommendation to remove duplicates from DAP-seq libraries.

deepTools produces total and strand-specific
CPM coverage and strand-specific 5-prime counts at one-base resolution. PE
libraries additionally receive first-read tracks. Tracks have no MAPQ filter.
Strand CPM uses the total alignment count as its shared scaling denominator.

Peak RPM counts overlapping retained primary **read ends**, dividing by all
retained mapped read ends and multiplying by one million; paired ends count
independently. Mean RPKM is the length-weighted average of deepTools' RPKM
bedGraph over each peak, including uncovered bases as zero. Both score files
preserve the narrowPeak rows and append one value. Mean coverage RPKM is a
coverage statistic and differs from read-end RPM divided by peak length in kb.
A single `QUANTIFY` task reads the BAM with pysam and the bgzipped bedGraph
directly, with no SAM or BED intermediates; overlaps follow `bedtools intersect` (at least
one shared base). The standalone `genesis-tools peak-rpm` command also supports
explicit NH fractional weighting when input alignments have valid NH tags.

## Outputs and resources

Published results live at `WORKSPACE/RUN_NAME/output/<species>/<sample_id>/`, or for a merged
experiment's tracks, peaks and scores, and its `<merge_group>.merge.tsv`, at
`WORKSPACE/RUN_NAME/output/<species>/<merge_group>/`:

- FASTQ line counts, metadata, and alignment provenance TSVs.
- Raw-read FastQC HTML/ZIP pairs and version files in `qc/fastqc/`, named
  `<sample_id>.read1_fastqc.*` (SE and PE) and `<sample_id>.read2_fastqc.*` (PE).
- SPP TSV/PDF, samtools flagstat, idxstats, and alignment statistics; PE insert-length distributions.
- CPM and 5-prime count bigWigs, including PE first-read tracks.
- Treatment MACS3 outputs, including gzipped narrowPeak files.
- Treatment `.peaks.RPM.tsv` and `.peaks.mean_RPKM.tsv` scores.
- Instead of those two, `<sample_id>.failure-reason.txt` for a treatment MACS3 could not
  model.

A single run-level aggregate is published at
`WORKSPACE/RUN_NAME/output/multiqc/multiqc_report.html`, with the complete
`multiqc_data/` directory beside it. MultiQC 1.35 consumes FastQC ZIPs, samtools
flagstat, both main/read1 samtools stats, idxstats, and Genesis metadata directly
from completed workflow channels. Full report identifiers are preserved: main and
read1 statistics, and R1/R2 FastQC, never share an entry. The aggregation fails if
any required parser or expected sample is absent, even if MultiQC exits zero.

The Genesis table and header include sample/control associations, species,
reference ID, run name, Git SHA, source-tree status and pipeline version. Read SPP
results in each library's TSV/PDF files. They are not aggregated into MultiQC
because its native phantompeakqualtools parser cannot handle Genesis's valid `NA`
fallback rows. Missing optional SPP/insert-size companion files do not prevent
aggregation; PE insert-size metrics are included in samtools stats.

`multiqc_data/` retains native JSON/parquet, source records, logs and configuration,
plus `genesis_{fastqc,stats,flagstat,idxstats}.json` and `genesis_provenance.json`.
MultiQC's idxstats parser exports mapped counts and reference lengths; original
per-library TSVs also retain unmapped counts. No biological thresholds are imposed.
The committed `multiqc_config.yaml` disables broad name cleaning and keeps
positive-count contigs visible. Three renderer-only fields (gzip timestamp, UUID,
and embedded creation date) are canonicalized for reproducible HTML; native JSON
retains generation metadata. A stable resume caches the complete report/data set.

### Run records

Each run writes two records to its output folder when it starts:

- `genesis-images.lock`: a copy of `conf/genesis-images.lock`, the container image pins
  (by digest) used by container profiles.
- `git-status.txt`: the pipeline checkout's branch and commit, the container
  engine (`docker`, `apptainer`, … or `none` for stub runs without one), and every uncommitted or
  untracked file reported by `git status --porcelain` (`dirty files: none` for a
  clean checkout).

Together with the Nextflow trace and report, these files record how the run was made.

Per-sample `*.alignment.tsv` files record the aligner version and options, and
the MultiQC report's provenance records the run name, Git commit and clean/dirty
status. Use the run's Nextflow traces for measured task runtime and memory.

Full byte/format scans, scientific QC review and eligibility review are separate from
successful execution.

**FASTQs, BAMs, BAM indexes, and bedGraphs are excluded from published results.** Derived reference files
are published separately under the reference directory.

FastQC 0.12.1 reads each raw downloaded mate once on an independent branch,
with one CPU, 1 GB task memory and a 512 MB Java heap. It
neither trims nor changes reads and does not gate alignment on its quality labels.
FastQC WARN/FAIL labels remain in the reports and do **not** reject a dataset:
plant/assay-specific acceptance thresholds are UNSPECIFIED. Execution errors or
missing reports still fail the workflow. Empty/corrupt gzip libraries are rejected
by DOWNLOAD; FastQC itself is not a comprehensive FASTQ validator (for example,
v0.12.1 accepts a short quality string). A successful report is not evidence of
biological suitability.

bwa-mem3 indexing and alignment size their own requests. Indexing reads the
gzipped FASTA directly on four CPUs (more barely help), with 1 GB plus 16 bytes per
reference base (it peaks near 14.5) and one hour plus an hour per Gbp. It writes no
`.0123`, so a record from bwa-mem2, which listed it, makes the index rebuild once.
Alignment uses 16 CPUs, memory from the genome size and CPUs, and time from the size
of the compressed reads. Like every DAP-seq task, both retry only when they run out of
memory or of time, with twice what ran out, or when the system cancels them, with the same
resources. QC uses two CPUs, and memory and time from the size of SPP's BAM. Tracks use
four CPUs (1.7 times as fast as two), 2.0 GB, and time from the genome size and the size
of the BAMs they cover. bamCoverage writes its temporary files in the task's folder,
since a compute node's `/tmp` may be held in memory. It waits for
workers killed for memory until the time limit, so a task that times out after Slurm
logged an out-of-memory kill retries with twice the memory, not the time. Every module
declares its own resources. The `local` profile caps requests at the machine's CPUs and
memory.

The `test` profile caps every task at one CPU, 2 GB, and five minutes; it does
not select a sample subset or replace tools. On clusters, run computation on
allocated compute nodes within your site's resource limits.

## Environments and Docker builds

Pure tool environments are defined in `environments/*.yaml`; their matching
Pixi manifests and locks support container builds. `genesis_tools/` is a typed
Python 3.14.5 uv project that reads BAMs with pysam, built with the dedicated uv Dockerfile.
Each Nextflow module reads its image from `conf/genesis-images.lock` using nf-dotenv.

Build tool images through Pixi:

```bash
pixi run build-dockers --no-push
pixi run build-dockers --no-push -- genesis_alignment genesis_tools
```

Every build targets `linux/amd64` and `linux/arm64`. The build scripts default
to pushing: always pass `--no-push` for local builds. Tags default to the latest
Git tag (`0.1.0`); use `--tag` to override. The scripts update `conf/genesis-images.lock` with image
digests and preserve unrelated entries. Publishing images requires approval.
The Dockerfiles specify pinned base images.

FastQC and MultiQC use separate environments. Docker defaults pin publicly
available Biocontainers images by registry digest: FastQC 0.12.1 and MultiQC 1.35.
They can be pulled on a fresh Linux server without rebuilding or publishing an
image. Use the committed environment locks for local builds.
The FastQC/MultiQC integration has been validated with Linux amd64 Docker.

## Verification

Run the default checks, then use Docker validation to exercise the scientific tools:

```bash
pixi run checks
# Real-tool Docker validation:
pixi run validate-docker
# Retain fixtures, full logs, traces, and intermediate outputs for inspection:
pixi run validate-docker --keep
```

The default suite runs ShellCheck, Ruff, ty, quantification and mocked Docker
build regressions, sample-sheet and metadata cases, and actual Nextflow SE/PE
stub workflows. It checks control fan-out, per-reference generation and reuse,
`-resume`, invalid sheets and references, and publication boundaries. Mock builds cover
both architectures and `--no-push` without contacting Docker or a registry.

Docker validation runs the real download/staging, indexing, bwa-mem3, samtools,
FastQC, SPP, deepTools, MACS3, and Python tools on deterministic 75-base SE/PE
fixtures with enriched regions and duplicated sequence. It checks nonempty peaks,
finite positive scores, provenance, read lengths (full, and 50 bases for SPP),
outputs, and resume.
FastQC coverage requires seven mate tasks, seven HTML/ZIP pairs, report contents,
unchanged raw-read bytes, publication and cached reports on resume. Additional
real-module cases cover advisory quality FAIL labels, empty input, a known
short-quality parser limitation, malformed records and corrupt gzip. Run these
focused cases independently with:

```bash
pixi run uv run --frozen --project genesis_tools python tests/verify_fastqc.py --keep
```

The five-library fixture expects 41 initial tasks and 37 tasks after reference
reuse, including exactly one MULTIQC aggregation.
Task counts depend on the workflow revision; inspect the trace for completion and
cache status. Tool warnings are retained for inspection. MultiQC regressions require seven
FastQC, ten samtools stats, five flagstat and five idxstats identities, with
numerical read-count checks and report sections. They cover shared controls,
optional missing SPP, duplicate identities, collision-prone names, missing required
modules despite a zero tool exit, fresh deterministic HTML/metrics, and cached
full output directories.

These small synthetic Docker runs test integration, not biological performance
on full public datasets.
Native macOS stub traces do not include task runtime metrics; Docker traces do.

See [docs/nextflow-style.md](../../docs/nextflow-style.md) for module conventions.
