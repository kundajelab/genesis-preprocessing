# Nextflow contributor guide

Use this guide when changing pipeline modules. For running an analysis, start with
the [DAP](usage/dapseq-reference.md) or [bulk ATAC](usage/bulk-atac.md) guide.

## Module structure

Each workflow has a script, a config and a parameter schema:

- `workflows/<name>.nf`; `conf/<name>.config`, which includes the shared root `nextflow.config`
  and adds the workflow's own params; and `assets/<name>.params.schema.json`. nf-schema cannot
  reference another schema file, so the shared sections are repeated in each schema and
  `tests/verify_nextflow_style.py` checks that they stay identical.
- Modules used by more than one workflow are in `modules/common/`; the others are in
  `modules/dap-seq/`, `modules/atac-seq/`, `modules/scatac-seq/` or `modules/rna-seq/`.
  Move a module to `common/` when a second workflow needs it unchanged.
- Shell scripts that processes share are in `workflows/bin/` (e.g. `sra-fetch`, `sra-split`):
  Nextflow puts the main script's `bin/` on each task's PATH and mounts it into the container,
  so the images need not have them. Say so where a process calls one. Nextflow does not hash
  them, so editing one reruns no cached task on `-resume`. Tests that run a harness from
  `tests/` put `workflows/bin/` on PATH themselves.

The DAP scaffold follows igvf_pseudobulking_pipeline:

- Each process declares its resources and its nf-dotenv container image.
- DAP-seq's QC, tracks, and bwa-mem3 indexing and alignment size their own resources from the
  genome, BAM and read sizes; QC still takes a resources input, unused, to keep its cache keys.
- BWA options and the pinned SPP script are also explicit inputs.
- Pure tool environments live in environments/*.yaml. Docker builds derive matching
  *.toml/*.lock files with Pixi and use dockers/pixi-yaml.Dockerfile.
- Environments and images are named `genesis_` plus their contents, not the assay, since
  workflows share them: genesis_alignment (bwa-mem3, bowtie, samtools, aria2), genesis_fastqc,
  genesis_multiqc, genesis_macs3, genesis_spp (SPP and R QC), genesis_deeptools,
  genesis_cutadapt (bulk ATAC trimming), genesis_star (STAR and samtools; other aligners get
  their own environments) and genesis_rna_counts (featureCounts, gffread and samtools).
- genesis_tools/ is a Python 3.14.5 uv project on standard, not free-threaded, CPython:
  pysam has no free-threaded wheels and re-enables the GIL. .python-version pins
  3.14.5+gil so uv never selects an installed free-threaded build; uv cannot download
  for +gil, so install-projects.sh and the Dockerfile install plain 3.14.5 first. It is
  containerized with
  dockers/uv-project.Dockerfile.
- Run Docker build/discovery scripts through Pixi, whose Nextflow dependency
  supplies GNU coreutils on macOS, including mktemp.
- The Dockerfiles use pinned base images. The uv recipe copies
  .python-version before dependency installation to select the Python version.
- `conf/genesis-images.lock` records public image pins for nf-dotenv.

QUANTIFY (genesis_tools) reads the BAM with pysam and the bgzipped RPKM bedGraph
in one pass each, with no intermediate files, and publishes the two score files.
The standalone peak-rpm and peak-rpkm commands use the same code.

## Build and check changes

```bash
pixi run install-all
pixi run build-dockers --no-push
pixi run build-dockers --no-push -- genesis_alignment genesis_tools
pixi run pipeline /path/INPUT.tsv
```

Every Docker build targets both linux/amd64 and linux/arm64. The build scripts
default to pushing, so explicitly pass --no-push for local builds. They derive
image tags from the latest Git tag, with --tag available to
override it. Image names match project/environment names without an extra prefix.
The scripts update `conf/genesis-images.lock` using image digests. Publishing images requires user
approval; local images alone are not available to Sherlock's Apptainer.

Without a supplied profile, the pipeline wrapper uses scripts/get-default-profile.sh. `scripts/run-pipeline.sh` (and `pixi run pipeline`) runs Nextflow in the checkout's Pixi environment. The default follows the host: `nersc` on Perlmutter, `sherlock` on Sherlock and
`local,docker` elsewhere (see [running on Perlmutter and Sherlock](usage/clusters.md)). Input TSV and references are staged
inputs, so container tasks do not depend on undeclared host source paths.

The four sample sheets use the six-column schema. The [DAP reference guide](usage/dapseq-reference.md)
describes the workflow and analysis policies. tests/verify_pipeline.py exercises actual Nextflow wiring,
reference generation and reuse, resume, sheet and reference failures, and publication boundaries.
The DOWNLOAD subworkflow converts SRA runs from NCBI's AWS copy (DOWNLOAD_SRA, maxForks 32)
and fetches other HTTP(S) FASTQs, and runs DOWNLOAD_SRA could not use, from their URLs
(DOWNLOAD_URLS, maxForks 8); the regression tests serve their fixtures from a local HTTP server.

Style verification uses pixi run checks: ShellCheck, Ruff lint/format, ty,
quantification cases, and mocked Docker builds. The mock build checks cover both
architectures, explicit --no-push, project selection, Git tags, and failure handling.
Synthetic Nextflow stub runs check workflow wiring without biological workloads.
pixi run validate-docker runs the complete real-tool workflow on deterministic
SE/PE fixtures, including the pinned upstream SPP script. Full public dataset
comparisons are still needed to validate biological outputs.
