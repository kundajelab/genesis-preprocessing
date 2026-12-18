# scATAC pseudobulks from fragments

Complete the [one-time installation](../../README.md#install-and-check-your-environment)
first. scATAC runs like DAP-seq and bulk ATAC: the same launcher, profiles, workspace
layout, reference folder and image pins, with `workflows/scatac-seq.nf` as the workflow
and `conf/scatac-seq.config` for its settings.

![Genesis scATAC pseudobulk workflow metro map](../../docs/images/genesis_scatac_metro_map.svg)

[Diagram source and interpretation](../../docs/diagrams/README.md)

It starts from published single-cell fragment files, such as the 10x Cell Ranger ATAC
`fragments.tsv.gz`; [another workflow](#from-raw-10x-reads) starts from raw 10x reads. Each library's cells are grouped into pseudobulks,
for example one per cell type, and each pseudobulk gets peaks, a cut-site track and QC.

```bash
# On Perlmutter or Sherlock: submit the run as a Slurm job.
pixi run submit-pipeline --workflow scatac-seq -n scatac-A /path/scatac.tsv
# To debug locally with Docker, on a small sheet.
pixi run pipeline-scatac -w /tmp/genesis -n scatac-A -R /data/references /data/scatac.tsv
```

Add `-resume` to either command to continue a run that stopped. `pixi run pipeline-scatac` is
`scripts/run-pipeline.sh --workflow scatac-seq`; run either script with `--help` for the options, and see
[running on Perlmutter and Sherlock](clusters.md). Pixi runs from the checkout folder, so give
absolute paths.

## Sample sheet

One row per library, with this exact tab-separated header:

```tsv
sample_id	species	fragments_url	cells_url	reference_fasta	reference_genes	organelle_contigs	merge_group
root_rep1	Arabidopsis_thaliana	https://example.org/rep1.fragments.tsv.gz	https://example.org/rep1.cells.tsv	TAIR10.fa.gz	TAIR10.genes.bed	Mt,Pt	root_rep1
```

| Column | Meaning |
| --- | --- |
| `sample_id`, `species` | Library identifier and output folder, as for DAP-seq |
| `fragments_url` | HTTP(S) URL of the library's gzipped fragment file |
| `cells_url` | HTTP(S) URL of the library's cell list (below) |
| `reference_fasta` | Gzipped FASTA in the references folder, cached as for DAP-seq; the fragments must be on this assembly |
| `reference_genes` | BED6 gene or transcript intervals in the references folder, or `-` to skip TSS enrichment |
| `organelle_contigs` | Comma-separated mitochondrial and plastid contig names, or `-` for none |
| `merge_group` | Blank, or a name rows share to be merged into one sample; this workflow does not merge samples yet, so it refuses a name shared by several rows |

Rows that share a reference must give the same `reference_genes` and
`organelle_contigs`, as in bulk ATAC. Each row is one library: libraries, and so
biological replicates, are never pooled.

The cell list is tab-separated with a `barcode	group` header and one row per cell; a
barcode listed twice stops the library. Barcodes must match the fragment file exactly,
including any `-1` suffix. Groups are
names such as cell types (letters, digits, `_`, `.` and `-`); use one group, for
example `all`, for a single pseudobulk of every cell.

```tsv
barcode	group
AAACGAAAGAAACGCC-1	epidermis
AAACGAAAGACATTGG-1	cortex
```

## Analysis and metrics

Each pseudobulk is processed like a bulk ATAC library, with the differences from
single-cell tools listed below:

1. **Fragments.** Every row must be on a reference contig and inside its length, so
   fragments from another assembly stop the run. Rows of unlisted barcodes and of
   organelle contigs are counted and dropped. Coordinates are kept exactly as written; 10x files are BED0
   half-open with the Tn5 offsets already applied.
2. **Pseudobulks.** Each group's fragments in each library, one row per fragment
   whatever its read-pair count.
3. **Peaks.** MACS3 BEDPE on the pseudobulk's fragments, `-q 0.01 --keep-dup all`,
   with the summed nuclear contig lengths as the genome size.
4. **Cut sites.** Bases `s` and `e` of each fragment `[s, e)`, whose ends carry the 10x
   +4/−5 offsets: +4/−4 overall, the same Tn5 insertion bases bulk ATAC counts; the
   bigWig holds raw per-base counts.

The library table, `qc/*.scatac_library_mqc.tsv`, counts source fragments, those of
unlisted barcodes and of organelles, the listed cells and their kept fragments.
`qc/*.cells.tsv` has, per cell, its group, nuclear fragments, their read-pair support
and the organelle fraction. The pseudobulk table, also shown in MultiQC, reports:

| Metric | Definition |
| --- | --- |
| `cells`, `fragments` | Cells with a kept fragment, and their fragments |
| `insertions`, `FRiP` | Tn5 insertions (two per fragment), and the fraction inside a peak |
| `TSS_enrichment` | As in bulk ATAC: mean cut count at the TSS over the mean of the outer 100 bases at each end of the ±2 kb profile; `NA` without a gene file |

No cell filtering or plant QC thresholds are applied; the cell list decides which
barcodes count.

### Differences from single-cell tools

These follow bulk ATAC and are not yet compared with single-cell tools on plant data.
ArchR is the example here:

- **Cells.** The cell list is taken as given; ArchR filters cells by TSS enrichment
  and fragment count (by default at least 4 and 1,000).
- **Peaks.** MACS3 `-q 0.01` in BEDPE mode on whole fragments, as in bulk ATAC; ArchR
  runs MACS2 on Tn5 insertions extended around each cut site.
- **Peak sets.** Each pseudobulk keeps its own peaks; there is no merged peak set
  across groups and no pseudo-replicates within a group.
- **TSS enrichment.** One value per pseudobulk, as in bulk ATAC; ArchR scores each cell.

## Outputs

Under `WORKSPACE/RUN_NAME/output/<species>/<sample_id>/`:

- `*.fragments.tsv.gz` and its `.tbi` index: the kept fragments of listed cells;
- `qc/`: the library table and the per-cell table;
- `groups/<group>/`: the pseudobulk's MACS3 outputs, `*.cuts.counts.bw` and its QC
  table and TSS profile.

`output/multiqc/` has the run's MultiQC report. As for DAP-seq, `output/` also holds
`genesis-images.lock` and `git-status.txt`, and `trace/` the Nextflow trace, report,
timeline and DAG, and the sample sheet the run read.

## From raw 10x reads

Most plant scATAC studies publish only reads. `workflows/scatac-reads.nf` (`pixi run
pipeline-scatac-reads`, `conf/scatac-reads.config`) makes each library's fragments from its
10x reads on NCBI SRA, calls cells, then runs the steps above unchanged.

![Genesis scATAC from 10x reads workflow metro map](../../docs/images/genesis_scatac_reads_metro_map.svg)

```bash
pixi run submit-pipeline --workflow scatac-reads -n scatac-B /path/scatac-reads.tsv
```

```tsv
sample_id	species	sra_runs	chemistry	cells_url	reference_fasta	reference_genes	organelle_contigs	barcode_whitelist	merge_group
root_rep1	Arabidopsis_thaliana	SRR12340627,SRR12340628	10x-atac-v1	-	Athaliana_447_TAIR10.fa.gz	Athaliana_447_Araport11.genes.bed	ChrC,ChrM	737K-cratac-v1.txt	root_rep1
```

| Column | Meaning |
| --- | --- |
| `sra_runs` | The library's SRA runs (its lanes), comma-separated; they are mapped together |
| `chemistry` | `10x-atac-v1` or `10x-atac-v2` (16-base barcode read), `10x-multiome-atac` (24 bases: an 8-base spacer, then the barcode), or `sci-atac` (28-base index read: a fixed sample index, then the combinatorial cell index; used whole) |
| `cells_url` | The authors' `barcode<TAB>group` cell list, or `-` to call cells |
| `barcode_whitelist` | The 10x barcode list's name in the references folder (`737K-cratac-v1.txt` and `737K-arc-v1.txt` are downloaded there when missing), or `-` for no barcode correction (always `-` for `sci-atac`, whose barcodes are combinatorial) |

The other columns are as above. A run may be listed for one library only.

1. **Download.** `DOWNLOAD_SCATAC_READS` fetches each run's `.sra` file from NCBI's AWS copy,
   checks it against NCBI's MD5 and converts it with `fastq-dump`, which keeps the barcode read
   (SRA marks it technical); ENA's FASTQs drop it, so there is no fallback to them. Submitters
   order the reads differently, so the barcode read is the one of the chemistry's length and
   the genomic reads are the two longest. A run without such a barcode read, or with a spot
   missing one of the three reads, stops the library; an unavailable run (a failed or stalled
   transfer, an MD5 mismatch) is tried again. Each run is one task, up to 32 at once: slices of
   its spots are converted in parallel and streamed straight into gzip, so the task holds only
   the `.sra` file and the compressed FASTQs, and the `.sra` file is deleted once converted.
2. **Fragments.** chromap `--preset atac` trims adapters, maps the pairs, corrects barcodes
   against the whitelist and removes duplicates per cell. It writes 10x fragments: BED0, Tn5
   offsets applied (start + 4, end − 5). Sequencers read the barcode on either strand; the
   strand that matches the whitelist for most of the first 200,000 barcodes is used, and a
   library where neither matches half of them stops. The chromap index, about 5 bytes per
   reference base, is built once per reference and published beside the FASTA as
   `<id>.chromap/`, with `<id>.chromap.sha256` recording the FASTA's SHA-256, the chromap
   release and the index's size. Later runs reuse it only while that record matches the FASTA,
   the release pinned in `environments/GENESIS_CHROMAP.yaml` and the index file; otherwise it
   is rebuilt.
3. **Cells.** With `cells_url`, the authors' list is used, after removing Cell Ranger's `-1`
   suffix, which chromap does not write. Otherwise barcodes with at least
   `--scatac_min_fragments` nuclear fragments (default 1000, as in ArchR) are cells, at most
   `--scatac_max_cells` of them (0, the default, for no limit), all in one group, `all`.
   `qc/<sample>.barcodes.tsv` lists every barcode's nuclear and organelle fragments, and
   `<sample>.all_barcodes.fragments.tsv.gz` keeps every barcode's fragments for calling cells
   again with other tools.

10x does not allow its barcode lists to be redistributed, so they are not in this
repository. For 10x ATAC v1 and v2, the workflow downloads `737K-cratac-v1.txt` into the
references folder when it is missing. It comes from 10x's public cellranger-atac repository,
pinned to a commit and checked against its SHA256. The references folder is git-ignored, and
the list is only used to correct barcodes. For 10x multiome ATAC, the workflow downloads
`737K-arc-v1.txt`, the ATAC side of Cell Ranger ARC's list, the same way from a versioned Zenodo
record, which serves it gzipped as `737K-arc-v1.snATAC.txt.gz`; it is stored decompressed, under
the sheet's name.

Differences from Cell Ranger ATAC and ArchR:

- **Cell calling.** A fragment-count threshold only; Cell Ranger fits a model to the barcode
  counts and removes gel bead doublets, and ArchR also requires a TSS enrichment, which is
  not tuned for plants. Use the authors' cell list when one is published.
- **Barcodes.** chromap corrects barcodes one mismatch away from the list; Cell Ranger also
  uses base qualities.
- **Plate-based designs** (sci-ATAC-seq) have no 10x barcode read and are not supported.
