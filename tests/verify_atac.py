"""Bulk ATAC Nextflow regressions and optional real-tool validation; no test framework."""

from __future__ import annotations

import argparse
import csv
import functools
import gzip
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

import pysam
from verify_pipeline import (
    executor_limits,
    in_parallel,
    launch_folder,
    run_folder,
    run_logged,
    saved_sheets,
    serve,
    served_sheet,
    trace_rows,
    write_reads,
)

ROOT = Path(__file__).resolve().parents[1]
HEADER = [
    "sample_id",
    "species",
    "read1_url",
    "read2_url",
    "reference_fasta",
    "reference_genes",
    "organelle_contigs",
    "merge_group",
]
ADAPTER = "CTGTCTCTTATACACATCT"
READ_LENGTH = 50
# Planted accessible sites; genes start at each, alternating strands.
PEAKS = [50000 + 40000 * index for index in range(10)]
# Reads inside the first copy of this block also match its second copy, so they get MAPQ 0.
REPEAT = (300000, 301000, 600000)
ATAC_CUTS = ROOT / "workflows" / "bin" / "atac-cuts"


def write_sheet(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, HEADER, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def create_fixture(work: Path, base_url: str, *, docker: bool) -> Path:
    """Paired libraries with planted peaks, organelle reads, duplicates, repeats and adapters."""
    generator = random.Random(4105)
    chromosome = "".join(generator.choices("ACGT", k=1000000))
    start, end, copy = REPEAT
    chromosome = chromosome[:copy] + chromosome[start:end] + chromosome[copy + end - start :]
    contigs = {
        "chr1": chromosome,
        "ChrC": "".join(generator.choices("ACGT", k=20000)),
        "ChrM": "".join(generator.choices("ACGT", k=20000)),
    }
    references = work / "references"
    references.mkdir()
    for name in ("atac.fa.gz", "bare.fa.gz"):
        with gzip.open(references / name, "wt") as stream:
            stream.writelines(f">{contig}\n{sequence}\n" for contig, sequence in contigs.items())
    (references / "genes.bed").write_text(
        "".join(
            f"chr1\t{peak}\t{peak + 2000}\tgene{index}\t0\t+\n"
            if index % 2 == 0
            else f"chr1\t{peak - 2000}\t{peak}\tgene{index}\t0\t-\n"
            for index, peak in enumerate(PEAKS)
        )
    )
    filler = "".join(generator.choices("ACGT", k=READ_LENGTH))
    rows = []
    for sample, reference in (("rep1", "atac"), ("rep2", "atac"), ("bare", "bare")):
        first, second = [], []
        fragments: list[tuple[str, int, int]] = []
        for _ in range(12000):
            roll = generator.random()
            if fragments and roll < 0.05:
                fragments.append(fragments[generator.randrange(len(fragments))])
                continue
            length = generator.randrange(30, 45) if roll < 0.1 else generator.randrange(80, 300)
            if roll < 0.55:
                contig, position = "chr1", generator.choice(PEAKS) + generator.randrange(-150, 150)
            elif roll < 0.65:
                contig, position = generator.choice(["ChrC", "ChrM"]), generator.randrange(19000)
            elif roll < 0.7:
                contig, position = "chr1", start + generator.randrange(end - start - 400)
            else:
                contig, position = "chr1", generator.randrange(1000, 990000)
            fragments.append((contig, position - length // 2 if roll < 0.55 else position, length))
        for index, (contig, position, length) in enumerate(fragments):
            insert = contigs[contig][position : position + length]
            # Short inserts read through into the adapter, as Tn5 libraries do.
            read1 = (insert + ADAPTER + filler)[:READ_LENGTH]
            read2 = (reverse_complement(insert) + ADAPTER + filler)[:READ_LENGTH]
            if index % 2:
                read1, read2 = read2, read1
            first.append(read1)
            second.append(read2)
        folder = work / "inputs" / sample
        (folder / "mate").mkdir(parents=True)
        write_reads(folder / "reads.fastq.gz", first)
        write_reads(folder / "mate" / "reads.fastq.gz", second)
        rows.append(
            {
                "sample_id": sample,
                "species": "Plant_synthetic",
                "read1_url": f"{base_url}/{sample}/reads.fastq.gz",
                "read2_url": f"{base_url}/{sample}/mate/reads.fastq.gz",
                "reference_fasta": f"{reference}.fa.gz",
                "reference_genes": "genes.bed" if reference == "atac" else "-",
                "organelle_contigs": "ChrC,ChrM" if reference == "atac" else "-",
            }
        )
    sheet = work / "samples.tsv"
    write_sheet(sheet, rows)
    limits = executor_limits(docker=docker)
    if docker:
        # Linux Docker only resolves host.docker.internal with an explicit host-gateway mapping.
        limits += (
            "docker.runOptions = '-u $(id -u):$(id -g) "
            "--add-host=host.docker.internal:host-gateway'\n"
        )
    (work / "limits.config").write_text(limits)
    return sheet


def run_atac(
    work: Path,
    sheet: Path | str,
    *,
    docker: bool = False,
    resume: bool = False,
    suffix: str | None = None,
    expect_failure: bool = False,
) -> subprocess.CompletedProcess[str]:
    """Run the actual workflow; write full logs for actionable failure diagnostics."""
    suffix = suffix or ("resume" if resume else "run")
    command = [
        "nextflow",
        "-log",
        str(work / f"nextflow-{suffix}.log"),
        "run",
        str(ROOT / "workflows/atac-seq.nf"),
        "-c",
        str(ROOT / "conf/atac-seq.config"),
        "-profile",
        "local,test,docker" if docker else "local,test",
        "--input",
        str(sheet),
        "--references",
        str(work / "references"),
        "--workspace",
        str(work / "published"),
        "-work-dir",
        str(work / "work"),
        "-c",
        str(work / "limits.config"),
        "-with-trace",
        str(work / f"trace-{suffix}.tsv"),
        "-ansi-log",
        "false",
    ]
    if not docker:
        command.append("-stub-run")
    if resume:
        command.append("-resume")
    print(f"Running {'docker' if docker else 'stub'} bulk ATAC ({suffix}) in {work}", flush=True)
    environment = {
        **os.environ,
        "PATH": f"{Path(sys.executable).parent}:{os.environ['PATH']}",
        "NXF_OFFLINE": "true",
        "NXF_DISABLE_CHECK_LATEST": "true",
    }
    return run_logged(
        command,
        cwd=work,
        env=environment,
        log=work / f"output-{suffix}.log",
        timeout=3600 if docker else 300,
        expect_failure=expect_failure,
    )


def task_folder(work: Path, row: dict[str, str]) -> Path:
    folder = work / "work" / row["hash"]
    # Trace hashes abbreviate the task directory's second component.
    folders = list(folder.parent.glob(folder.name + "*"))
    assert len(folders) == 1, folders
    return folders[0]


def check_outputs(work: Path, *, docker: bool) -> None:
    """Assert the process wiring, publication and recorded provenance."""
    rows = trace_rows(work)
    assert all(row["status"] == "COMPLETED" for row in rows), rows
    counts = Counter(row["name"].split(" ")[0] for row in rows)
    assert counts == {
        "GET_REFERENCES:CHROM_SIZES": 2,
        "GET_REFERENCES:BWA_MEM3_INDEX": 2,
        "DOWNLOAD:DOWNLOAD_URLS": 3,
        "FASTQC": 6,
        "ATAC_TRIM": 3,
        "ATAC_ALIGN": 3,
        "ATAC_FILTER": 3,
        "ATAC_PEAKS": 3,
        "ATAC_TRACKS": 3,
        "ATAC_QC": 3,
        "MULTIQC_REPORT": 1,
    }, counts
    published = run_folder(work) / "output"
    for path in published.rglob("*"):
        assert not path.name.endswith((".fastq", ".fastq.gz", ".bam", ".bai")), path
    for sample in ("rep1", "rep2", "bare"):
        library = published / "Plant_synthetic" / sample
        for name in (
            f"{sample}.fragments.bed.gz",
            f"{sample}.fragments.bed.gz.tbi",
            f"{sample}.macs3_peaks.narrowPeak.gz",
            f"{sample}.cuts.counts.bw",
            f"qc/{sample}.cutadapt.log",
            f"qc/{sample}.marked.stats.txt",
            f"qc/{sample}.usable.flagstat.txt",
            f"qc/{sample}.complexity.tsv",
            f"qc/{sample}.atac_qc_mqc.tsv",
            f"qc/fastqc/{sample}.read1_fastqc.zip",
            f"qc/fastqc/{sample}.read2_fastqc.zip",
        ):
            assert (library / name).is_file(), library / name
    assert (published / "multiqc/multiqc_report.html").stat().st_size > 0
    assert (published / "genesis-images.lock").read_bytes() == (
        ROOT / "conf/genesis-images.lock"
    ).read_bytes()
    status = (published / "git-status.txt").read_text().splitlines()
    assert status[0].startswith("branch: ") and status[1].startswith("commit: "), status
    assert status[2] == f"container engine: {'docker' if docker else 'none'}", status
    log = (work / "output-run.log").read_text()
    assert "PIPELINE SUCCEEDED" in log, log[-2000:]
    if docker:
        check_results(work, published)


def check_results(work: Path, published: Path) -> None:
    """Known answers from the synthetic libraries, through the real tools."""
    for sample in ("rep1", "rep2", "bare"):
        library = published / "Plant_synthetic" / sample
        lines = [
            line
            for line in (library / f"qc/{sample}.atac_qc_mqc.tsv").read_text().splitlines()
            if not line.startswith("#")
        ]
        summary = dict(zip(lines[0].split("\t"), lines[1].split("\t"), strict=True))
        # Short inserts were trimmed back to the insert, not dropped.
        log = (library / f"qc/{sample}.cutadapt.log").read_text()
        assert "Read 1 with adapter:" in log and "Pairs written (passing filters):" in log, log
        with gzip.open(library / f"{sample}.fragments.bed.gz", "rt") as stream:
            fragments = [line.split("\t") for line in stream]
        contigs = Counter(fields[0] for fields in fragments)
        if sample == "bare":
            # No organelles declared: their fragments stay.
            assert contigs["ChrC"] and contigs["ChrM"], contigs
            assert summary["TSS_enrichment"] == "NA", summary
        else:
            assert set(contigs) == {"chr1"}, contigs
            assert float(summary["TSS_enrichment"]) > 5, summary
        # Each usable pair gives one fragment, and planted duplicates lower NRF below one.
        assert int(summary["usable_reads"]) == 2 * len(fragments), (summary, len(fragments))
        assert 0.5 < float(summary["NRF"]) < 1, summary
        assert float(summary["FRiP"]) > 0.4, summary
        with gzip.open(library / f"{sample}.macs3_peaks.narrowPeak.gz", "rt") as stream:
            peaks = [line.split("\t") for line in stream]
        found = {
            planted
            for planted in PEAKS
            for fields in peaks
            if fields[0] == "chr1" and int(fields[1]) <= planted < int(fields[2])
        }
        assert len(found) >= 9, (sample, sorted(found))
    check_cut_sites(work)
    for row in trace_rows(work):
        if not row["name"].startswith("ATAC_FILTER "):
            continue
        folder = task_folder(work, row)
        (bam,) = folder.glob("*.usable.bam")
        names: Counter[str] = Counter()
        with pysam.AlignmentFile(str(bam)) as stream:
            for read in stream:
                assert read.is_proper_pair and not read.is_duplicate, read
                assert not (read.is_secondary or read.is_supplementary or read.is_qcfail), read
                assert read.mapping_quality >= 30, read
                names[read.query_name] += 1
        # Both mates of every pair, or neither: fixmate removed mates whose partner failed.
        assert names and set(names.values()) == {2}, Counter(names.values())


def expected_cut(read: pysam.AlignedSegment) -> int:
    """BED0 Tn5 cut of a read, +4/-4: forward start + 4, reverse end - 5 on the reference."""
    end = read.reference_end
    assert end is not None, read
    return end - 5 if read.is_reverse else read.reference_start + 4


def run_atac_cuts(sam: str) -> list[tuple[str, str, int]]:
    """Run atac-cuts on SAM text; return each cut's (read name, contig, BED0 position)."""
    output = subprocess.run(
        [str(ATAC_CUTS)], input=sam, capture_output=True, text=True, check=True
    ).stdout
    cuts = []
    for line in output.splitlines():
        if line.startswith("@"):
            assert line.startswith("@SQ\t"), line
            continue
        fields = line.split("\t")
        assert fields[1] == "0" and fields[4] == "255" and fields[5] == "1M", fields
        cuts.append((fields[0], fields[2], int(fields[3]) - 1))
    return cuts


def check_atac_cuts() -> None:
    """atac-cuts gives +4/-4 cuts from each alignment's reference span, clips and indels too."""
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 5000}, {"SN": "chr2", "LN": 100}]}
    )

    def record(name: str, flag: int, contig: str, start: int, cigar: str) -> pysam.AlignedSegment:
        read = pysam.AlignedSegment(header)
        read.query_name, read.flag, read.reference_name = name, flag, contig
        read.reference_start, read.cigarstring, read.mapping_quality = start, cigar, 60
        return read

    # Reverse reads: deepTools alignmentSieve 3.5.6 moved the cuts of the clipped, deletion and
    # insertion ones by +5, -3 and +3, using a position within the read for the end (#69).
    reverse = [
        ("plain", 300, "50M", 345),
        ("clip", 1300, "5S45M", 1340),
        ("deletion", 2300, "20M3D30M", 2348),
        ("insertion", 3300, "20M3I27M", 3342),
        ("clips", 4000, "3S40M7S", 4035),
    ]
    reads = [
        record(name, 16 | 1 | 2 | 64, "chr1", start, cigar) for name, start, cigar, _ in reverse
    ]
    expected = [(name, "chr1", cut) for name, _, _, cut in reverse]
    # Forward reads: the start is the first aligned base, whatever is clipped; either mate.
    for name, flag, start, cigar in (
        ("forward1", 1 | 2 | 32 | 64, 100, "5S45M"),
        ("forward2", 1 | 2 | 32 | 128, 200, "45M5S"),
        ("reverse2", 1 | 2 | 16 | 128, 500, "10M2N40M"),
    ):
        reads.append(record(name, flag, "chr1", start, cigar))
        expected.append((name, "chr1", expected_cut(reads[-1])))
    # Cuts off a contig's ends are skipped, as are unmapped reads.
    reads += [record("off-start", 16, "chr2", 0, "3M"), record("off-end", 0, "chr2", 97, "3M")]
    # chr2's @SQ line lists LN before SN below; its cuts inside the contig stay.
    reads.append(record("chr2", 0, "chr2", 10, "20M"))
    expected.append(("chr2", "chr2", 14))
    unmapped = pysam.AlignedSegment(header)
    unmapped.query_name, unmapped.flag = "unmapped", 4 | 1 | 8
    # A mapped read whose CIGAR is unavailable ("*") has no span to cut from.
    no_cigar = record("no-cigar", 0, "chr1", 100, "*")
    sam = str(header) + "".join(read.to_string() + "\n" for read in reads + [unmapped, no_cigar])
    # @SQ fields in any order.
    sam = sam.replace("@SQ\tSN:chr2\tLN:100", "@SQ\tLN:100\tSN:chr2")
    assert "@SQ\tLN:100\tSN:chr2" in sam, sam
    assert run_atac_cuts(sam) == expected, run_atac_cuts(sam)

    # Random alignments against the pysam reference span.
    generator = random.Random(469)
    reads, expected = [], []
    for index in range(3000):
        parts = []
        if generator.random() < 0.3:
            parts.append(f"{generator.randint(1, 20)}S")
        parts.append(f"{generator.randint(1, 30)}M")
        for _ in range(generator.randint(0, 3)):
            parts.append(f"{generator.randint(1, 5)}{generator.choice('IDN')}")
            parts.append(f"{generator.randint(1, 30)}{generator.choice('M=X')}")
        if generator.random() < 0.3:
            parts.append(f"{generator.randint(1, 20)}S")
        flag = generator.choice([0, 16]) | generator.choice([1 | 2 | 64, 1 | 2 | 128])
        read = record(f"r{index}", flag, "chr1", generator.randint(10, 4800), "".join(parts))
        reads.append(read)
        cut = expected_cut(read)
        if 0 <= cut < 5000:
            expected.append((read.query_name, "chr1", cut))
    sam = str(header) + "".join(read.to_string() + "\n" for read in reads)
    assert run_atac_cuts(sam) == expected


def check_cut_sites(work: Path) -> None:
    """Each usable read gives one cut in the bigWig, where expected_cut puts it."""
    images = dict(
        line.split("=", 1)
        for line in (ROOT / "conf/genesis-images.lock").read_text().splitlines()
        if "=" in line
    )
    dump_bigwig = (
        "import json, sys, pyBigWig; bw = pyBigWig.open(sys.argv[1]); "
        "print(json.dumps([[c, s, e, v] "
        "for c in bw.chroms() for s, e, v in (bw.intervals(c) or ())]))"
    )
    tasks = [row for row in trace_rows(work) if row["name"].startswith("ATAC_TRACKS ")]
    assert len(tasks) == 3, tasks
    for row in tasks:
        folder = task_folder(work, row)
        (usable,) = folder.glob("*.usable.bam")
        expected: Counter[tuple[str, int]] = Counter()
        with pysam.AlignmentFile(str(usable)) as stream:
            lengths = dict(zip(stream.references, stream.lengths, strict=True))
            for read in stream:
                cut = expected_cut(read)
                if 0 <= cut < lengths[read.reference_name]:
                    expected[(read.reference_name, cut)] += 1
        assert not list(folder.glob("*.cuts.bam*")), list(folder.glob("*.cuts.bam*"))
        (bigwig,) = folder.glob("*.cuts.counts.bw")
        result = subprocess.run(
            [
                "docker",
                "run",
                "--rm",
                "--user",
                f"{os.getuid()}:{os.getgid()}",
                "--network",
                "none",
                "-v",
                f"{work}:{work}:ro",
                images["GENESIS_DEEPTOOLS_IMAGE"],
                "python",
                "-c",
                dump_bigwig,
                str(bigwig),
            ],
            capture_output=True,
            text=True,
            check=True,
        )
        cuts: Counter[tuple[str, int]] = Counter()
        for contig, start, end, value in json.loads(result.stdout):
            count = int(value)
            assert value == count and count >= 0, (contig, start, end, value)
            if count == 0:
                continue
            for position in range(start, end):
                cuts[(contig, position)] += count
        assert expected and cuts == expected, row["name"]


def check_resume(work: Path, sheet: Path | str, *, docker: bool) -> None:
    """Resumed runs reuse the downloads, and then every task."""
    assert run_atac(work, sheet, docker=docker, resume=True).returncode == 0
    rows = trace_rows(work, "resume")
    for process in ("DOWNLOAD:DOWNLOAD_URLS", "FASTQC", "ATAC_TRIM"):
        tasks = [row for row in rows if row["name"].split(" ")[0] == process]
        assert tasks and all(row["status"] == "CACHED" for row in tasks), tasks
    # Newly published references change staged input paths on the first resume.
    # A second resume must cache all downstream computation at those stable paths.
    assert run_atac(work, sheet, docker=docker, resume=True, suffix="stable").returncode == 0
    rows = trace_rows(work, "stable")
    assert rows and all(row["status"] == "CACHED" for row in rows), rows


def check_failures(work: Path, sheet: Path) -> None:
    """A rejected sheet stops before any task."""
    with sheet.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    lines = sheet.read_text().splitlines(keepends=True)
    cases: list[tuple[str, str, str]] = []
    for suffix, changed, diagnostic in (
        ("single-end", [{**rows[0], "read2_url": "-"}], "bulk ATAC libraries are paired-end"),
        ("missing-genes", [{**rows[0], "reference_genes": "absent.bed"}], "annotation missing"),
        # Both rows use atac.fa.gz but name different organelles.
        ("organelles", [rows[0], {**rows[1], "organelle_contigs": "ChrM"}], "disagree on"),
        # This workflow does not merge samples yet.
        (
            "merge-group",
            [{**rows[0], "merge_group": "pair"}, {**rows[1], "merge_group": "pair"}],
            "does not merge samples yet",
        ),
    ):
        candidate = work / f"{suffix}.tsv"
        write_sheet(candidate, changed)
        cases.append((suffix, str(candidate), diagnostic))
    extra = work / "extra-column.tsv"
    extra.write_text("".join(line.rstrip("\n") + "\tnote\n" for line in lines))
    cases.append(("extra-column", str(extra), "expected header"))

    def reject(suffix: str, candidate: str, diagnostic: str) -> None:
        case = launch_folder(work, suffix)
        assert run_atac(case, Path(candidate), expect_failure=True).returncode != 0
        assert trace_rows(case) == [], suffix
        log = (case / "output-run.log").read_text()
        assert diagnostic in log, (suffix, log[-2000:])

    in_parallel([functools.partial(reject, *case) for case in cases])


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--docker", action="store_true", help="Use real tools in the pinned Docker images"
    )
    parser.add_argument(
        "--keep", action="store_true", help="Retain fixtures, logs, and work directories"
    )
    args = parser.parse_args()
    docker = args.docker
    runs = ROOT / "tests" / ".runs"
    runs.mkdir(exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=f"atac-{'docker' if docker else 'regression'}-", dir=runs))
    passed = False
    try:
        (work / "inputs").mkdir()
        check_atac_cuts()
        with serve(work / "inputs", docker=docker) as base_url:
            sheet = create_fixture(work, base_url, docker=docker)
            # The main run and its resumes read the sheet from a URL, as runs from the curation
            # bucket do; the other runs read local sheets. Each run saves what it read.
            url = served_sheet(sheet, work / "inputs", base_url)
            assert run_atac(work, url, docker=docker).returncode == 0
            (saved,) = saved_sheets(work)
            assert saved.read_bytes() == sheet.read_bytes(), saved
            check_outputs(work, docker=docker)
            if docker:
                check_resume(work, url, docker=docker)
            else:
                # Independent of each other, each in its own launch folder.
                in_parallel(
                    [
                        functools.partial(check_resume, work, url, docker=docker),
                        functools.partial(check_failures, work, sheet),
                    ]
                )
                # Stub runs never publish into the references folder.
                assert sorted(p.name for p in (work / "references").iterdir()) == [
                    "atac.fa.gz",
                    "bare.fa.gz",
                    "genes.bed",
                ]
        label = "Real-tool (docker) bulk ATAC" if docker else "Bulk ATAC Nextflow regression"
        print(f"{label} validation passed.", flush=True)
        passed = True
    finally:
        if args.keep or not passed:
            print(f"Artifacts retained: {work}", flush=True)
        else:
            shutil.rmtree(work)


if __name__ == "__main__":
    main()
