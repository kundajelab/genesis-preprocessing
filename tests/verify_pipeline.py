"""Nextflow regressions and optional real-tool Docker validation; no test framework."""

from __future__ import annotations

import argparse
import csv
import functools
import gzip
import hashlib
import http.server
import json
import math
import os
import random
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import threading
import zipfile
from collections import Counter
from collections.abc import Callable, Iterator
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from pathlib import Path

import pysam
from genesis_tools.metadata import chromosome_sizes, infer_metadata, inspect_read_length
from genesis_tools.samples import SAMPLE_HEADER, load_samples

ROOT = Path(__file__).resolve().parents[1]
TEST_SHEETS = ("dap-seq", "atac-seq", "rna-seq", "tss-seq", "scatac-reads")
TEST_SPECIES = {"Arabidopsis_thaliana", "Sorghum_bicolor"}
SAMPLES = {
    "se_treatment": "SE",
    "se_second": "SE",
    "se_control": "SE",
    "pe_treatment": "PE",
    "pe_control": "PE",
}

# Independent Nextflow runs at once; set GENESIS_CHECK_JOBS=1 on shared machines.
JOBS = int(os.environ.get("GENESIS_CHECK_JOBS", "4"))
assert JOBS >= 1, "GENESIS_CHECK_JOBS must be a positive integer"


def in_parallel(jobs: list[Callable[[], object]]) -> None:
    """Run independent checks, up to JOBS at once; any failure is raised."""
    with ThreadPoolExecutor(max_workers=JOBS) as pool:
        for future in [pool.submit(job) for job in jobs]:
            future.result()


@functools.cache
def available_resources(*, docker: bool) -> tuple[int, int]:
    """CPUs and bytes of memory for tasks: the host's, and within Docker's VM when used."""
    cpus = os.cpu_count() or 2
    memory = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    if docker:
        info = subprocess.run(
            ["docker", "info", "--format", "{{.NCPU}} {{.MemTotal}}"],
            capture_output=True,
            text=True,
            check=True,
            timeout=60,
        ).stdout.split()
        cpus, memory = min(cpus, int(info[0])), min(memory, int(info[1]))
    return cpus, memory


def executor_limits(*, docker: bool) -> str:
    """Nextflow settings giving each run half the CPUs and half the memory.

    Test tasks request at most 1 CPU and 2 GB each, so this sets how many run at once.
    """
    cpus, memory = available_resources(docker=docker)
    megabytes = max(2048, memory // 2 // 2**20)
    return f"executor.cpus = {max(2, cpus // 2)}\nexecutor.memory = '{megabytes} MB'\n"


def launch_folder(work: Path, name: str) -> Path:
    """A separate launch folder for a concurrent run, sharing the fixture's references.

    Each Nextflow run keeps its own .nextflow history, logs and trace there.
    """
    case = work / "cases" / name
    case.mkdir(parents=True)
    (case / "references").symlink_to(work / "references", target_is_directory=True)
    shutil.copy2(work / "limits.config", case / "limits.config")
    return case


def rejected(function: Callable[[], object], message: str) -> None:
    """Require a validation failure with an actionable diagnostic."""
    try:
        function()
    except ValueError as error:
        assert message in str(error), str(error)
    else:
        raise AssertionError(f"Expected rejection: {message}")


def write_sheet(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, SAMPLE_HEADER, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_reads(path: Path, sequences: list[str]) -> None:
    with gzip.open(path, "wt") as stream:
        for index, sequence in enumerate(sequences):
            stream.write(f"@read{index}\n{sequence}\n+\n{'I' * len(sequence)}\n")


def schema_accepts(value: str, rule: dict) -> bool:
    """Check one cell against the schema keywords the sample-sheet schemas use."""
    if "anyOf" in rule:
        return any(schema_accepts(value, option) for option in rule["anyOf"])
    if "const" in rule:
        return value == rule["const"]
    if rule.get("type") == "integer":
        return value.isdigit() and rule.get("minimum", 0) <= int(value) <= rule.get(
            "maximum", math.inf
        )
    if "enum" in rule:
        return value in rule["enum"]
    return re.search(rule.get("pattern", ""), value) is not None


def check_sheets(work: Path) -> None:
    """Check the in-repo test sheets without requiring real reference downloads."""
    sheets = {
        path.name.removesuffix("-test.tsv"): path for path in (ROOT / "samplesheets").glob("*.tsv")
    }
    assert sorted(sheets) == sorted(TEST_SHEETS), sorted(sheets)
    for workflow, sheet in sheets.items():
        schema = json.loads((ROOT / "assets" / f"{workflow}.samples.schema.json").read_text())
        required = schema["items"]["required"]
        with sheet.open() as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            # Every column but merge_group, the last, must have a value.
            assert reader.fieldnames == [*required, "merge_group"], sheet.name
            assert reader.fieldnames == list(schema["items"]["properties"]), sheet.name
            rows = list(reader)
        assert rows, sheet.name
        assert len({row["sample_id"] for row in rows}) == len(rows), sheet.name
        # A sheet may hold one species: where Sorghum has no or few libraries, A. thaliana fills in.
        assert {row["species"] for row in rows} <= TEST_SPECIES, sheet.name
        for row in rows:
            for column, rule in schema["items"]["properties"].items():
                if column in required or row[column]:
                    assert schema_accepts(row[column], rule), (sheet.name, row["sample_id"], column)
        # Only DAP-seq merges samples; the other workflows refuse a merge_group of several rows.
        groups = Counter(row["merge_group"] or row["sample_id"] for row in rows)
        assert (max(groups.values()) > 1) == (workflow == "dap-seq"), sheet.name
    references = work / "sheet-references"
    references.mkdir()
    with sheets["dap-seq"].open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            (references / row["reference_fasta"]).touch()
    samples = load_samples(sheets["dap-seq"], references)
    assert {row["read2_url"] == "-" for row in samples} == {True, False}
    # At least one treatment, and every control it names is in the sheet.
    controls = {row["control_sample"] for row in samples} - {"-"}
    assert controls, sheets["dap-seq"].name
    assert controls <= {row["sample_id"] for row in samples}, sheets["dap-seq"].name
    # Merged experiments with one control and with several, which are merged too.
    experiments: dict[str, set[str]] = {}
    for row in samples:
        if row["merge_group"] and row["merge_group"] != row["sample_id"]:
            experiments.setdefault(row["merge_group"], set()).add(row["control_sample"])
    assert {len(names) for names in experiments.values()} >= {1, 2}, experiments
    # Exercise control validation independently of the real sheets.
    good = {
        "sample_id": "sample",
        "species": "Plant",
        "read1_url": "https://example.org/a.gz",
        "read2_url": "-",
        "control_sample": "control",
        "reference_fasta": "ref.fa.gz",
    }
    control = {**good, "sample_id": "control", "control_sample": "-"}
    (references / "ref.fa.gz").touch()
    (references / "ref.fna.gz").touch()
    (references / "ref.fasta.gz").touch()
    sheet = work / "invalid.tsv"
    cases = [
        ([good], "invalid control"),
        ([good, good, control], "duplicate sample_id"),
        ([{**good, "control_sample": "sample"}, control], "invalid control"),
        ([good, {**control, "species": "Other"}], "invalid control"),
        (
            [good, {**control, "read2_url": "https://example.org/b.gz"}],
            "invalid control",
        ),
        ([good, {**control, "reference_fasta": "missing.fa.gz"}], "reference missing"),
        ([{**control, "read1_url": "https://example.org/a'bad"}], "invalid read1_url"),
        ([{**control, "read1_url": "file:///tmp/a.gz"}], "invalid read1_url"),
        ([{**control, "sample_id": "bad;id"}], "unsafe sample_id"),
        (
            [control, {**control, "sample_id": "other", "reference_fasta": "ref.fna.gz"}],
            "reference ID collision",
        ),
        (
            [control, {**control, "sample_id": "other", "reference_fasta": "ref.fasta.gz"}],
            "reference ID collision",
        ),
        ([], "no samples"),
        ([{**good, "merge_group": "bad;group"}, control], "unsafe merge_group"),
        ([{**good, "merge_group": "pair"}, {**control, "merge_group": "pair"}], "includes"),
        ([good, {**good, "sample_id": "other", "merge_group": "sample"}, control], "also a"),
        (
            [
                {**good, "merge_group": "exp"},
                {
                    **good,
                    "sample_id": "other",
                    "read2_url": "https://e/b",
                    "control_sample": "pe_control",
                    "merge_group": "exp",
                },
                control,
                {**control, "sample_id": "pe_control", "read2_url": "https://e/b"},
            ],
            "mixes species, references or layouts",
        ),
        (
            [
                {**good, "merge_group": "exp"},
                {
                    **good,
                    "sample_id": "other",
                    "control_sample": "exp_control",
                    "merge_group": "exp",
                },
                control,
                {**control, "sample_id": "exp_control"},
            ],
            "merged control would be exp_control",
        ),
    ]
    for rows, diagnostic in cases:
        write_sheet(sheet, rows)
        rejected(lambda: load_samples(sheet, references), diagnostic)
    sheet.write_text("old\theader\n")
    rejected(lambda: load_samples(sheet, references), "expected header")


def check_metadata(work: Path) -> None:
    """Retain bounded sampling, malformed input, and atomic-output regressions."""
    sizes, reads, mate, output = [
        work / name for name in ("sizes.tsv", "reads.gz", "mate.gz", "metadata.tsv")
    ]
    sizes.write_text("chr1\t100\nchr2\t250\n")
    write_reads(reads, ["A" * 75] * 100 + ["A" * 76])
    assert inspect_read_length(reads) == (75, 100)
    write_reads(mate, ["T" * 75] * 3)
    infer_metadata(
        sample_id="sample",
        species="Plant",
        reference_fasta="ref.fa.gz",
        chrom_sizes=sizes,
        read1=reads,
        read2=mate,
        output=output,
    )
    with output.open() as stream:
        metadata = next(csv.DictReader(stream, delimiter="\t"))
    assert (
        metadata["layout"],
        metadata["genome_size"],
        metadata["analysis_read_length"],
        metadata["read2_reads_checked"],
    ) == ("PE", "350", "75", "3")
    before = output.read_bytes()
    write_reads(mate, ["T" * 76])
    rejected(
        lambda: infer_metadata(
            sample_id="sample",
            species="Plant",
            reference_fasta="ref.fa.gz",
            chrom_sizes=sizes,
            read1=reads,
            read2=mate,
            output=output,
        ),
        "mate length",
    )
    assert output.read_bytes() == before and not list(work.glob("*.partial"))
    write_reads(reads, [])
    rejected(lambda: inspect_read_length(reads), "no reads")
    write_reads(reads, ["A" * 75, "A" * 74])
    rejected(lambda: inspect_read_length(reads), "identical lengths")
    with gzip.open(reads, "wt") as stream:
        stream.write("@read\nACGT\n+\nIII\n")
    rejected(lambda: inspect_read_length(reads), "malformed FASTQ")
    for contents, diagnostic in [
        ("", "empty"),
        ("chr1\t0\n", "positive"),
        ("chr1\t1.5\n", "integer size"),
        ("chr1\t100\nchr1\t10\n", "names unique"),
    ]:
        sizes.write_text(contents)
        rejected(lambda: chromosome_sizes(sizes), diagnostic)


class QuietHandler(http.server.SimpleHTTPRequestHandler):
    def log_message(self, format: str, *args: object) -> None:
        pass


class _HighBacklogHTTPServer(http.server.ThreadingHTTPServer):
    request_queue_size = 64


@contextmanager
def serve(folder: Path, *, docker: bool) -> Iterator[str]:
    """Serve fixture reads over HTTP; yield the base URL that tasks should use."""
    # Docker Desktop forwards host.docker.internal to the host's loopback, but on Linux it maps
    # to the bridge gateway, so the server must listen beyond loopback there.
    host = "0.0.0.0" if docker and sys.platform.startswith("linux") else "127.0.0.1"
    handler = functools.partial(QuietHandler, directory=str(folder))
    server = _HighBacklogHTTPServer((host, 0), handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        name = "host.docker.internal" if docker else "127.0.0.1"
        yield f"http://{name}:{server.server_address[1]}"
    finally:
        server.shutdown()
        server.server_close()


def served_sheet(sheet: Path, folder: Path, base_url: str) -> str:
    """Serve a copy of sheet from folder, which serve() serves at base_url; return its URL.

    Nextflow reads the sheet itself, on the host, so the URL names the host's loopback even when
    tasks reach the server through Docker's host.docker.internal. The URL ends in the sheet's
    folder and name, which name the run, so runs of either share one run folder.
    """
    (folder / sheet.parent.name).mkdir(exist_ok=True)
    shutil.copyfile(sheet, folder / sheet.parent.name / sheet.name)
    url = base_url.replace("host.docker.internal", "127.0.0.1")
    return f"{url}/{sheet.parent.name}/{sheet.name}"


def run_folder(work: Path, sheet_name: str = "samples") -> Path:
    """The run folder under work/published of work/SHEET_NAME.tsv: its folder and basename."""
    return work / "published" / work.name / sheet_name


def saved_sheets(work: Path) -> list[Path]:
    """The copies of the sample sheet that the runs launched in work saved beside their traces."""
    return sorted((work / "published").glob("*/*/trace/samplesheet_*.tsv"))


def create_fixture(work: Path, base_url: str, *, docker: bool) -> Path:
    """Make deterministic full-length SE/PE libraries with enrichment and multimappers."""
    generator = random.Random(60141)
    sequence = "".join(generator.choices("ACGT", k=2000000))
    # An exact duplicated block ensures genuine MAPQ-zero primary alignments.
    sequence = sequence[:1750000] + sequence[1700000:1700800] + sequence[1750800:]
    references = work / "references"
    references.mkdir()
    for name in ("se.fa.gz", "pe.fa.gz"):
        with gzip.open(references / name, "wt") as stream:
            stream.write(">chr1\n" + sequence + "\n")
    rows = []
    complement = str.maketrans("ACGT", "TGCA")
    for sample, layout in SAMPLES.items():
        folder = work / "inputs" / sample
        folder.mkdir(parents=True)
        control = sample.endswith("control")
        first, second = [], []
        for index in range(6000 if control else 32000):
            if index < 100:
                start = 1700000 + generator.randrange(500)
            elif not control and index < 30100:
                peak = (index - 100) // 150
                start = 20000 + peak * 8000 + generator.randrange(150)
            else:
                start = generator.randrange(500, len(sequence) - 500)
            fragment = 180 + generator.randrange(-20, 21)
            read1 = sequence[start : start + 75]
            read2 = sequence[start + fragment - 75 : start + fragment].translate(complement)[::-1]
            if index % 2:
                read1, read2 = read2, read1
            first.append(read1)
            second.append(read2)
        write_reads(folder / "reads.fastq.gz", first)
        mate_folder = folder / "mate"
        mate_folder.mkdir()
        write_reads(mate_folder / "reads.fastq.gz", second)
        prefix = layout.lower()
        rows.append(
            {
                "sample_id": sample,
                "species": f"Plant_{layout}",
                "read1_url": f"{base_url}/{sample}/reads.fastq.gz",
                "read2_url": f"{base_url}/{sample}/mate/reads.fastq.gz" if layout == "PE" else "-",
                "control_sample": "-" if control else f"{prefix}_control",
                "reference_fasta": f"{prefix}.fa.gz",
            }
        )
    sheet = work / "samples.tsv"
    write_sheet(sheet, rows)
    config = work / "limits.config"
    limits = executor_limits(docker=docker)
    if docker:
        # Linux Docker only resolves host.docker.internal with an explicit host-gateway mapping.
        limits += (
            "docker.runOptions = '-u $(id -u):$(id -g) "
            "--add-host=host.docker.internal:host-gateway'\n"
        )
    config.write_text(limits)
    return sheet


def run_pipeline(
    work: Path,
    sheet: Path,
    *,
    docker: bool = False,
    resume: bool = False,
    suffix: str | None = None,
    extra: list[str] | None = None,
    expect_failure: bool = False,
) -> subprocess.CompletedProcess[str]:
    """Run the actual workflow; write full logs for actionable failure diagnostics."""
    suffix = suffix or ("resume" if resume else "run")
    command = [
        "nextflow",
        "-log",
        str(work / f"nextflow-{suffix}.log"),
        "run",
        str(ROOT / "workflows/dap-seq.nf"),
        # The workflow lives in workflows/, so pass its config explicitly, as the launcher does.
        "-c",
        str(ROOT / "conf/dap-seq.config"),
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
    command.extend(extra or [])
    print(
        f"Running {'Docker tools' if docker else 'Nextflow stubs'} ({suffix}) in {work}",
        flush=True,
    )
    environment = {
        **os.environ,
        "PATH": f"{Path(sys.executable).parent}:{os.environ['PATH']}",
        "NXF_OFFLINE": "true",
        "NXF_DISABLE_CHECK_LATEST": "true",
    }
    environment.pop("FTP_PROXY", None)
    environment.pop("ftp_proxy", None)
    return run_logged(
        command,
        cwd=work,
        env=environment,
        log=work / f"output-{suffix}.log",
        timeout=900 if docker else 300,
        expect_failure=expect_failure,
    )


def run_logged(
    command: list[str],
    *,
    cwd: Path,
    env: dict[str, str],
    log: Path,
    timeout: float,
    expect_failure: bool = False,
) -> subprocess.CompletedProcess[str]:
    """Run Nextflow, its output in log. A run past timeout is stopped and fails with its output.

    Stub runs take seconds, so a timeout well below CI's job limit reports a hung run instead of
    leaving the job to be cancelled without output. Before stopping it, SIGQUIT makes Nextflow's
    JVM print every thread's stack into the output, to show where the run is stuck.
    """
    with subprocess.Popen(
        command,
        cwd=cwd,
        # Nextflow's default strict parser, even where the shell selects the legacy one.
        env={**env, "NXF_SYNTAX_PARSER": "v2"},
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    ) as process:
        try:
            output, _ = process.communicate(timeout=timeout)
            return_code = process.returncode
        except subprocess.TimeoutExpired:
            process.send_signal(signal.SIGQUIT)
            try:
                output, _ = process.communicate(timeout=10)
            except subprocess.TimeoutExpired:
                process.kill()
                output, _ = process.communicate()
            output += f"\nStopped after {timeout:.0f} s: the run did not finish.\n"
            return_code = -9
    result = subprocess.CompletedProcess(command, return_code, output)
    log.write_text(result.stdout)
    if result.returncode and not expect_failure:
        before, marker, dump = output.partition("Full thread dump")
        if marker:
            # The whole dump is in log; show the run's output and the threads doing something.
            print(before[-8000:] + active_threads(dump) + f"Full thread dump: {log}", flush=True)
        else:
            print(output[-12000:], flush=True)
    return result


def active_threads(dump: str) -> str:
    """A JVM thread dump without the idle threads: pool workers waiting for work, GC and VM."""
    idle = ("ThreadPoolExecutor.getTask", "ScheduledThreadPoolExecutor$DelayedWorkQueue.take")

    def active(thread: str) -> bool:
        named = thread.lstrip().startswith('"') and "\tat " in thread
        return named and not any(marker in thread for marker in idle)

    return "".join(f"{thread}\n\n" for thread in dump.split("\n\n") if active(thread))


def trace_rows(work: Path, suffix: str = "run") -> list[dict[str, str]]:
    trace = work / f"trace-{suffix}.tsv"
    if not trace.exists():  # A run rejected before any task may not write a trace.
        return []
    with trace.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    # When a short task's submit event is handled after its completion, Nextflow writes the task
    # again at shutdown, as submitted or completed. Keep one row per task (a retry is a new task),
    # its final one if it has one.
    final = {"COMPLETED", "CACHED", "FAILED", "ABORTED"}
    tasks: dict[str, dict[str, str]] = {}
    for row in rows:
        if row["task_id"] not in tasks or tasks[row["task_id"]]["status"] not in final:
            tasks[row["task_id"]] = row
    return list(tasks.values())


def failed_task_errors(work_dir: Path) -> str:
    """The whole stderr of each task in work_dir that failed.

    Nextflow's error report shows only the last lines of a failed task's stderr, as read when the
    task ended, so a task's own message can be missing from it. Read after the run, .command.err
    holds all of it.
    """
    errors = []
    for exitcode in sorted(work_dir.glob("*/*/.exitcode")):
        if exitcode.read_text().strip() != "0":
            errors.append((exitcode.parent / ".command.err").read_text())
    return "\n".join(errors)


def check_outputs(work: Path, *, docker: bool) -> None:
    """Assert treatment/control wiring, numerical scores, and safe publication."""
    rows = trace_rows(work)
    counts = Counter(row["name"].split(" ")[0] for row in rows)
    assert all(row["status"] == "COMPLETED" for row in rows), rows
    assert counts == {
        "GET_REFERENCES:CHROM_SIZES": 2,
        "GET_REFERENCES:BWA_MEM3_INDEX": 2,
        "DOWNLOAD:DOWNLOAD_URLS": 5,
        "FASTQC": 7,
        "MULTIQC": 1,
        "METADATA": 5,
        "BWA_MEM3_ALIGN": 5,
        "QC": 5,
        "TRACKS": 5,
        "CALL_PEAKS": 3,
        "QUANTIFY": 3,
    }, counts
    reports = list((run_folder(work) / "trace").glob("execution_report_*.html"))
    assert len(reports) == 1, reports
    latest = subprocess.run(
        [str(ROOT / "scripts/get-latest-report.sh"), str(work / "published")],
        capture_output=True,
        text=True,
        check=True,
        timeout=10,
    ).stdout.strip()
    assert latest == str(reports[0]), latest
    published = run_folder(work) / "output"
    for path in published.rglob("*"):
        assert not path.name.endswith(
            (".fastq", ".fastq.gz", ".bam", ".bai", ".sam", ".bedGraph", ".bedGraph.gz")
        ), path
        assert path.name not in (
            "quantification.json",
            "alignments.bed",
            "indexed_peaks.bed",
        ), path
    aggregate = published / "multiqc"
    assert (aggregate / "multiqc_report.html").stat().st_size > 0
    assert len(list(aggregate.glob("*.html"))) == 1
    provenance = json.loads((aggregate / "multiqc_data/genesis_provenance.json").read_text())
    assert provenance["run"]["name"] == "samples"
    assert provenance["run"]["pipeline_version"] == "0.1.0"
    assert len(provenance["run"]["git_sha"]) == 40
    # The run records its image pins and source checkout beside its outputs, not task receipts.
    assert (published / "genesis-images.lock").read_bytes() == (
        ROOT / "conf/genesis-images.lock"
    ).read_bytes()
    status = (published / "git-status.txt").read_text().splitlines()
    assert (
        status[0].startswith("branch: ") and status[1] == "commit: " + provenance["run"]["git_sha"]
    )
    assert status[2] == "container engine: " + ("docker" if docker else "none"), status
    assert status[3] in ("dirty files: none", "dirty files:"), status
    # Porcelain lines keep their two positional status columns, e.g. " M path" or "?? path".
    assert all(re.fullmatch(r"[ MADRCU?!]{2} .+", line) for line in status[4:]), status
    assert (
        not list(published.rglob("*.genesis-task.json")) and not (published / "provenance").exists()
    )
    identities = {sample["id"]: sample for sample in provenance["samples"]}
    assert set(identities) == set(SAMPLES)
    assert (
        identities["se_treatment"]["control"] == identities["se_second"]["control"] == "se_control"
    )
    if docker:
        html = (aggregate / "multiqc_report.html").read_text()
        assert provenance["run"]["git_sha"] in html
        for section in ("fastqc", "samtools-stats", "samtools-flagstat", "samtools-idxstats"):
            assert f'id="{section}"' in html, section
        data = json.loads((aggregate / "multiqc_data/multiqc_data.json").read_text())
        parsed = data["report_saved_raw_data"]
        assert len(parsed["multiqc_fastqc"]) == 7
        assert len(parsed["multiqc_samtools_stats"]) == 10
        assert len(parsed["multiqc_samtools_flagstat"]) == 5
        assert len(parsed["multiqc_samtools_idxstats"]) == 5
        assert set(parsed["multiqc_genesis_metadata"]) == set(SAMPLES)
        for sample, layout in SAMPLES.items():
            reads = 6000 if sample.endswith("control") else 32000
            assert parsed["multiqc_samtools_stats"][f"{sample}.qc.report.main.stats.txt"][
                "raw_total_sequences"
            ] == reads * (2 if layout == "PE" else 1)
            assert (
                parsed["multiqc_samtools_stats"][f"{sample}.qc.report.read1.stats.txt"][
                    "raw_total_sequences"
                ]
                == reads
            )
            assert parsed["multiqc_samtools_flagstat"][f"{sample}.qc.report.flagstat.txt"][
                "flagstat_total"
            ] == reads * (2 if layout == "PE" else 1)
            assert "chr1" in parsed["multiqc_samtools_idxstats"][f"{sample}.qc.report.idxstats.tsv"]
    for sample, layout in SAMPLES.items():
        folder = published / f"Plant_{layout}" / sample
        assert folder.is_dir(), folder
        with (folder / f"{sample}.metadata.tsv").open() as stream:
            meta = next(csv.DictReader(stream, delimiter="\t"))
        assert (meta["layout"], meta["analysis_read_length"], meta["genome_size"]) == (
            layout,
            "75" if docker else "50",
            "2000000" if docker else "1000",
        )
        assert (folder / f"{sample}.fastq.lines").read_text().strip() == (
            ("24000" if sample.endswith("control") else "128000") if docker else "4"
        )
        assert len(list(folder.glob("*.bw"))) == (10 if docker and layout == "PE" else 5)
        assert (folder / f"{sample}.qc.report.spp.tsv").stat().st_size > 0
        if docker:
            assert (folder / f"{sample}.qc.report.spp.pdf").stat().st_size > 0
            with (folder / f"{sample}.alignment.tsv").open() as stream:
                provenance = next(csv.DictReader(stream, delimiter="\t"))
            assert provenance["read_length"] == "75"
            assert (provenance["aligner"], provenance["version"]) == ("bwa-mem3", "0.16.0")
            assert provenance["mapq_filter"] == "none" and provenance["flag_exclude"] == "2308"
            assert provenance["qc_reads"] == "full_read1_unpaired"
            assert provenance["spp_reads"] == "read1_first_50bp_unpaired"
            assert provenance["bwa_options"] == "-K 10000000 -k 19 -c 500 -T 30"
        mates = ("read1", "read2") if layout == "PE" else ("read1",)
        fastqc = folder / "qc" / "fastqc"
        assert len(list(fastqc.glob("*_fastqc.html"))) == len(mates)
        assert len(list(fastqc.glob("*_fastqc.zip"))) == len(mates)
        assert len(list(fastqc.iterdir())) == 3 * len(mates)
        for mate in mates:
            stem = f"{sample}.{mate}_fastqc"
            assert (fastqc / f"{stem}.html").stat().st_size > 0
            assert (fastqc / f"{stem}.zip").stat().st_size > 0
            if docker:
                assert (fastqc / f"{sample}.{mate}.fastqc.version.txt").read_text().strip() == (
                    "FastQC v0.12.1"
                )
                with zipfile.ZipFile(fastqc / f"{stem}.zip") as archive:
                    assert archive.testzip() is None
                    data = archive.read(f"{stem}/fastqc_data.txt").decode()
                    assert data.startswith("##FastQC\t0.12.1")
                    assert f"Filename\t{sample}.{mate}.fastq.gz" in data
                    expected_reads = 6000 if sample.endswith("control") else 32000
                    assert f"Total Sequences\t{expected_reads}\n" in data
                    assert "Sequence length\t75\n" in data
                    assert archive.read(f"{stem}/summary.txt")
        if sample.endswith("control"):
            assert not list(folder.glob("*.macs3*")) and not list(folder.glob("*.peaks.*.tsv"))
            continue
        with gzip.open(folder / f"{sample}.macs3_peaks.narrowPeak.gz", "rt") as stream:
            peaks = stream.read().splitlines()
        assert peaks, f"Expected enriched peaks for {sample}"
        for metric in ("RPM", "mean_RPKM"):
            scores = (folder / f"{sample}.peaks.{metric}.tsv").read_text().splitlines()
            assert [line.rsplit("\t", 1)[0] for line in scores] == peaks
            assert all(math.isfinite(float(line.rsplit("\t", 1)[1])) for line in scores)
            assert any(float(line.rsplit("\t", 1)[1]) > 0 for line in scores) if docker else True
    fastqc_tasks = [row for row in rows if row["name"].startswith("FASTQC ")]
    expected_tags = {
        f"FASTQC ({sample}:{mate})"
        for sample, layout in SAMPLES.items()
        for mate in (("read1", "read2") if layout == "PE" else ("read1",))
    }
    assert {row["name"] for row in fastqc_tasks} == expected_tags
    if docker:
        # Verify compressed bytes through serving, downloading, and FastQC staging.
        for row in fastqc_tasks:
            prefix = work / "work" / row["hash"]
            folders = list(prefix.parent.glob(prefix.name + "*"))
            assert len(folders) == 1
            reads = list(folders[0].glob("*.fastq.gz"))
            assert len(reads) == 1
            read = reads[0]
            sample, mate = read.name.removesuffix(".fastq.gz").rsplit(".", 1)
            original = work / "inputs" / sample
            if mate == "read2":
                original /= "mate"
            original /= "reads.fastq.gz"
            assert (
                hashlib.sha256(read.read_bytes()).digest()
                == hashlib.sha256(original.read_bytes()).digest()
            ), read
    # Inspect executed commands, so changes to workflow wiring cannot bypass assertions.
    for command in (work / "work").glob("*/*/.command.sh"):
        source = command.read_text()
        assert "bowtie " not in source and "--sam-nh" not in source
        assert "--minMappingQuality" not in source
        if "bwa-mem3 mem" in source:
            # Main and QC/track alignments use full reads; only the SPP input is cut, to 50 bp. A
            # single-end sample's QC alignment is its main one, linked rather than aligned again
            # (check_bams checks which branch ran).
            assert source.count("bwa-mem3 mem") == 3, command
            assert source.count("samtools view -u -F 2308 -") == 3 and " -q " not in source
            files = 2 if ".read2.fastq.gz" in source else 1
            assert f"if [ {files} -eq 1 ]; then" in source, command
            assert re.search(
                r"^\s*ln '[^']*\.primary\.bam' '[^']*\.qc\.bam'$", source, re.MULTILINE
            )
            assert "trimfastq" not in source and "head " not in source
            assert source.count("substr($0, 1, bases)") == 1 and "-v bases=50 " in source
        if docker and "bamCoverage " in source:
            assert (
                "Matplotlib created a temporary cache directory"
                not in (command.parent / ".command.err").read_text()
            )
        assert "macs3_launch" not in source, command
        if "macs3 callpeak" in source:
            # MACS3 is invoked directly, bounded by the task's CPUs.
            assert "_control.primary.bam" in source
            assert re.search(r"--threads [0-9]+\b", source), source
        if "Rscript" in source:
            assert "-s=-0:2:400" in source and "qc-bin/awk" in source
            assert ".spp.bam'" in source


def check_resume(work: Path, sheet: Path, *, docker: bool) -> None:
    """Ensure complete reference caches are reused and task caching is effective."""
    references = work / "references"
    before = {
        path: (path.stat().st_mtime_ns, path.read_bytes())
        for path in references.rglob("*")
        if path.is_file()
    }
    fastqc_before = {
        path: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in run_folder(work).glob("output/*/*/qc/fastqc/*")
    }
    assert len(fastqc_before) == 21
    assert run_pipeline(work, sheet, docker=docker, resume=True).returncode == 0
    rows = trace_rows(work, "resume")
    reference_tasks = [
        row
        for row in rows
        if row["name"].split(" ")[0]
        in {"GET_REFERENCES:CHROM_SIZES", "GET_REFERENCES:BWA_MEM3_INDEX"}
    ]
    if docker:
        # Published references are reused from disk without any reference task.
        assert not reference_tasks, reference_tasks
    else:
        # Stub runs publish no references, so they are rebuilt, from Nextflow's task cache.
        assert len(reference_tasks) == 4, reference_tasks
        assert all(row["status"] == "CACHED" for row in reference_tasks), reference_tasks
        assert sorted(p.name for p in references.iterdir()) == ["pe.fa.gz", "se.fa.gz"]
    fastqc_tasks = [row for row in rows if row["name"].split(" ")[0] == "FASTQC"]
    assert len(fastqc_tasks) == 7 and all(row["status"] == "CACHED" for row in fastqc_tasks)
    # Newly published references change staged input paths on the first resume.
    # A second resume must cache all downstream computation at those stable paths.
    downloads = [row for row in rows if row["name"].split(" ")[0] == "DOWNLOAD:DOWNLOAD_URLS"]
    assert len(downloads) == 5 and all(row["status"] == "CACHED" for row in downloads)
    multiqc_before = {
        str(path.relative_to(work / "published")): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in (run_folder(work) / "output/multiqc").rglob("*")
        if path.is_file()
    }
    assert multiqc_before, run_folder(work) / "output/multiqc"
    assert run_pipeline(work, sheet, docker=docker, resume=True, suffix="stable").returncode == 0
    rows = trace_rows(work, "stable")
    for process in (
        "DOWNLOAD:DOWNLOAD_URLS",
        "FASTQC",
        "MULTIQC",
        "BWA_MEM3_ALIGN",
        "QUANTIFY",
    ):
        tasks = [row for row in rows if row["name"].split(" ")[0] == process]
        assert tasks and all(row["status"] == "CACHED" for row in tasks), tasks
    assert multiqc_before == {
        str(path.relative_to(work / "published")): hashlib.sha256(path.read_bytes()).hexdigest()
        for path in (run_folder(work) / "output/multiqc").rglob("*")
        if path.is_file()
    }
    assert before == {path: (path.stat().st_mtime_ns, path.read_bytes()) for path in before}
    assert fastqc_before == {
        path: hashlib.sha256(path.read_bytes()).hexdigest() for path in fastqc_before
    }


def check_failures(work: Path, sheet: Path) -> None:
    """A rejected sheet must stop before download; invalid parameters fail early."""
    with sheet.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    bad = work / "bad.tsv"
    write_sheet(bad, [{**rows[0], "control_sample": "missing"}])
    schema = work / "schema-invalid.tsv"
    write_sheet(
        schema,
        [
            rows[0],
            {**rows[1], "sample_id": rows[0]["sample_id"]},
            {**rows[2], "read1_url": "ftp://example.org/reads.fastq.gz"},
        ],
    )
    lines = sheet.read_text().splitlines(keepends=True)
    texts = {
        "extra-column": "".join(line.rstrip("\n") + "\tnote\n" for line in lines),
        "reordered-columns": "".join(
            "\t".join(f[1:2] + f[:1] + f[2:]) + "\n"
            for f in (line.rstrip("\n").split("\t") for line in lines)
        ),
        "missing-column": sheet.read_text().replace("control_sample", "control", 1),
    }
    sheets = {"invalid-sheet": bad, "schema-sheet": schema}
    for suffix, text in texts.items():
        sheets[suffix] = work / f"{suffix}.tsv"
        sheets[suffix].write_text(text)

    def reject(suffix: str, candidate: Path, diagnostics: list[str], extra: list[str]) -> None:
        case = launch_folder(work, suffix)
        assert run_pipeline(case, candidate, expect_failure=True, extra=extra).returncode != 0
        # The whole sheet is checked before any task starts, so a rejected sheet runs nothing.
        assert trace_rows(case) == [], suffix
        log = (case / "output-run.log").read_text()
        for diagnostic in diagnostics:
            assert diagnostic in log, (suffix, diagnostic, log[-2000:])

    cases: list[tuple[str, Path, list[str], list[str]]] = [
        ("invalid-sheet", bad, ["invalid control missing"], []),
        (
            "schema-sheet",
            schema,
            [
                "Validation of samplesheet failed",
                "duplicate entries",
                "read1_url must be an HTTP or HTTPS URL",
            ],
            [],
        ),
        # nf-schema reports a missing column; the header check rejects what it allows.
        (
            "missing-column",
            sheets["missing-column"],
            ["Missing required field(s): control_sample"],
            [],
        ),
        ("extra-column", sheets["extra-column"], ["expected header"], []),
        ("reordered-columns", sheets["reordered-columns"], ["expected header"], []),
        ("invalid-bwa", sheet, ["must be a positive integer"], ["--bwa_seed_length", "0"]),
        ("multiple-sheets", sheet, ["Supply exactly one"], ["--input", f"{sheet},{bad}"]),
    ]
    in_parallel([functools.partial(reject, *case) for case in cases])


def check_download_failures(work: Path, base_url: str) -> None:
    """Empty or corrupt raw libraries never reach FastQC or alignment: on the last attempt the
    sample is skipped, with its one-line reason and its log published, and the run goes on. A
    treatment of the skipped control is aligned but gets no peaks, with a warning, and MultiQC
    reports the samples that were downloaded."""
    for name, contents in {
        "empty": gzip.compress(b"", mtime=0),
        "corrupt": b"\x1f\x8b\x08\x00truncated",
    }.items():
        raw = work / "inputs" / f"{name}.fastq.gz"
        raw.write_bytes(contents)
        case = work / f"download-{name}"
        case.mkdir()
        (case / "references").symlink_to(work / "references", target_is_directory=True)
        shutil.copyfile(work / "limits.config", case / "limits.config")
        sheet = case / "samples.tsv"
        shared = {"species": "Plant_SE", "read2_url": "-", "reference_fasta": "se.fa.gz"}
        url = f"{base_url}/{raw.name}"
        rows = [{"sample_id": "bad_control", "read1_url": url, "control_sample": "-", **shared}]
        # One case is enough for the treatment, which takes the longest.
        if name == "corrupt":
            rows.append(
                {
                    "sample_id": "orphan",
                    "read1_url": f"{base_url}/se_control/reads.fastq.gz",
                    "control_sample": "bad_control",
                    **shared,
                }
            )
        write_sheet(sheet, rows)
        assert run_pipeline(case, sheet, docker=True).returncode == 0
        rows = trace_rows(case)
        statuses = [row["status"] for row in rows if row["name"].endswith(" (bad_control)")]
        assert statuses == ["FAILED", "FAILED", "COMPLETED"], rows
        assert not any(
            row["name"].split(" ")[0] in {"FASTQC", "BWA_MEM3_ALIGN"}
            and row["name"].endswith(" (bad_control)")
            for row in rows
        ), rows
        published = run_folder(case) / "output" / "Plant_SE" / "bad_control"
        reason = (published / "bad_control.failure-reason.txt").read_text()
        expected = (
            "Download failed: read1 has 0 lines, not whole FASTQ records\n"
            if name == "empty"
            else f"Download failed: read1: {url} is not a complete gzip file\n"
        )
        assert reason == expected, reason
        assert expected.strip() in (published / "bad_control.download-errors.log").read_text()
        assert sorted(path.name for path in published.iterdir()) == [
            "bad_control.download-errors.log",
            "bad_control.download-last-failure.txt",
            "bad_control.failure-reason.txt",
        ], list(published.iterdir())
        log = (case / "nextflow-run.log").read_text()
        assert f"bad_control: skipped: {reason.strip()}" in log, log[-3000:]
        names = {row["name"].split(" ")[0] for row in rows}
        if name == "corrupt":
            assert "orphan: no peaks called: its control bad_control was skipped" in log
            assert "CALL_PEAKS" not in names and "BWA_MEM3_ALIGN" in names, names
            provenance = json.loads(
                (
                    run_folder(case) / "output/multiqc/multiqc_data/genesis_provenance.json"
                ).read_text()
            )
            assert [sample["id"] for sample in provenance["samples"]] == ["orphan"], provenance
        else:
            assert "MULTIQC" not in names, names
        assert raw.read_bytes() == contents


def check_peak_model_failure(work: Path, base_url: str) -> None:
    """An SE treatment without enrichment: MACS3 cannot build its fragment-size model, so the
    sample gets no peaks or scores, only its failure reason, and the run still succeeds."""
    with gzip.open(work / "references" / "se.fa.gz", "rt") as stream:
        sequence = "".join(stream.read().splitlines()[1:])
    generator = random.Random(88)
    complement = str.maketrans("ACGT", "TGCA")
    reads = []
    for _ in range(32000):
        start = generator.randrange(500, len(sequence) - 575)
        read = sequence[start : start + 75]
        reads.append(read.translate(complement)[::-1] if generator.random() < 0.5 else read)
    folder = work / "inputs" / "se_flat"
    folder.mkdir()
    write_reads(folder / "reads.fastq.gz", reads)
    case = work / "peak-model"
    case.mkdir()
    (case / "references").symlink_to(work / "references", target_is_directory=True)
    shutil.copyfile(work / "limits.config", case / "limits.config")
    sheet = case / "samples.tsv"
    shared = {"species": "Plant_SE", "read2_url": "-", "reference_fasta": "se.fa.gz"}
    write_sheet(
        sheet,
        [
            {
                "sample_id": "se_control",
                "read1_url": f"{base_url}/se_control/reads.fastq.gz",
                "control_sample": "-",
                **shared,
            },
            {
                "sample_id": "se_flat",
                "read1_url": f"{base_url}/se_flat/reads.fastq.gz",
                "control_sample": "se_control",
                **shared,
            },
        ],
    )
    assert run_pipeline(case, sheet, docker=True).returncode == 0
    rows = trace_rows(case)
    assert [row["status"] for row in rows if row["name"] == "CALL_PEAKS (se_flat)"] == [
        "COMPLETED"
    ], rows
    assert not any(row["name"].startswith("QUANTIFY") for row in rows), rows
    published = run_folder(case) / "output" / "Plant_SE" / "se_flat"
    reason = (published / "se_flat.failure-reason.txt").read_text()
    assert re.fullmatch(
        r"MACS3 needs at least 100 paired peaks at \+ and - strand to build the model, "
        r"but can only find [0-9]+!\n",
        reason,
    ), reason
    assert not list(published.glob("*.macs3*")) and not list(published.glob("*.peaks.*.tsv"))
    # Steps that do not depend on peaks publish as usual.
    assert (published / "se_flat.metadata.tsv").is_file() and list(published.glob("*.bw"))
    log = (case / "nextflow-run.log").read_text()
    assert f"se_flat: no peaks called ({reason.strip()})" in log, log[-3000:]


def task_folder(work: Path, row: dict[str, str]) -> Path:
    """The work folder of a trace row's task; trace hashes abbreviate its second component."""
    folder = work / "work" / row["hash"]
    folders = list(folder.parent.glob(folder.name + "*"))
    assert len(folders) == 1, folders
    return folders[0]


def check_merge_groups(work: Path, base_url: str, *, docker: bool) -> None:
    """Rows sharing a merge_group are merged after alignment: the experiment's tracks, peaks and
    scores are published under its name, called against its one control, or against its several
    merged; its libraries keep their own QC, and its record lists them. With real tools, a
    library whose download fails is left out of the merge, with a warning and its reason in the
    record."""
    case = work / "merge-groups"
    case.mkdir()
    (case / "references").symlink_to(work / "references", target_is_directory=True)
    shutil.copyfile(work / "limits.config", case / "limits.config")
    se = {"species": "Plant_SE", "read2_url": "-", "reference_fasta": "se.fa.gz"}
    pe = {"species": "Plant_PE", "reference_fasta": "pe.fa.gz"}

    def reads(sample: str) -> dict[str, str]:
        return {"read1_url": f"{base_url}/{sample}/reads.fastq.gz"}

    def mates(sample: str) -> dict[str, str]:
        return {**reads(sample), "read2_url": f"{base_url}/{sample}/mate/reads.fastq.gz"}

    rows = [
        # Two SE treatments with different controls: their controls are merged too. The second
        # control reuses the first's reads.
        {"sample_id": "se_treatment", "control_sample": "se_control", "merge_group": "se_pair"},
        {"sample_id": "se_second", "control_sample": "se_control_b", "merge_group": "se_pair"},
        {"sample_id": "se_control", "control_sample": "-", **reads("se_control")},
        {"sample_id": "se_control_b", "control_sample": "-", **reads("se_control")},
        # Two PE treatments (the same reads) with one control, which is used as it is.
        {"sample_id": "pe_treatment", "control_sample": "pe_control", "merge_group": "pe_pair"},
        {"sample_id": "pe_again", "control_sample": "pe_control", "merge_group": "pe_pair"},
        {"sample_id": "pe_control", "control_sample": "-", "merge_group": "pe_control"},
    ]
    for row in rows:
        layout = se if row["sample_id"].startswith("se_") else pe
        source = "pe_treatment" if row["sample_id"] == "pe_again" else row["sample_id"]
        defaults = reads(source) if layout is se else mates(source)
        row.update({**layout, **defaults, **row})
    reason = ""
    if docker:
        corrupt = work / "inputs" / "merge-corrupt.fastq.gz"
        corrupt.write_bytes(b"\x1f\x8b\x08\x00truncated")
        url = f"{base_url}/{corrupt.name}"
        reason = f"Download failed: read1: {url} is not a complete gzip file"
        rows.append(
            {
                "sample_id": "se_bad",
                "control_sample": "se_control",
                "merge_group": "se_pair",
                **se,
                "read1_url": url,
            }
        )
    sheet = case / "samples.tsv"
    write_sheet(sheet, rows)
    assert run_pipeline(case, sheet, docker=docker).returncode == 0
    trace = trace_rows(case)
    assert all(row["status"] == "COMPLETED" for row in trace if "(se_bad)" not in row["name"])
    counts = Counter(row["name"].split(" ")[0] for row in trace if row["status"] == "COMPLETED")
    # Libraries are aligned and checked on their own; experiments are tracked, peak-called and
    # scored as one. Controls are tracked on their own; a merged control is only peak calling's.
    assert counts["BWA_MEM3_ALIGN"] == counts["QC"] == 7, counts
    assert counts["MERGE_SAMPLE_BAM"] == 4 and counts["TRACKS"] == 5, counts
    assert counts["CALL_PEAKS"] == counts["QUANTIFY"] == 2, counts
    names = {row["name"] for row in trace}
    assert {f"TRACKS ({name})" for name in ("se_pair", "pe_pair", "se_control", "se_control_b",
            "pe_control")} <= names, names  # fmt: skip
    assert {"CALL_PEAKS (se_pair)", "CALL_PEAKS (pe_pair)"} <= names, names
    merges = [task_folder(case, row) for row in trace if "MERGE_SAMPLE_BAM" in row["name"]]
    expected = {
        "pe_pair.primary.bam": ["pe_treatment.primary.bam", "pe_again.primary.bam"],
        "pe_pair.qc.bam": ["pe_treatment.qc.bam", "pe_again.qc.bam"],
        "se_pair.primary.bam": ["se_treatment.primary.bam", "se_second.primary.bam"],
        "se_pair_control.primary.bam": ["se_control.primary.bam", "se_control_b.primary.bam"],
    }
    merged = {}
    for folder in merges:
        name = next(path.name for path in folder.glob("*.bam"))
        merged[name] = folder
        libraries = sorted(path.name for path in (folder / "libraries").iterdir())
        assert libraries == sorted(expected[name]), (name, libraries)
        if docker:
            # In the sheet's order, which keeps the task's cache key from run to run.
            inputs = " ".join(f"'libraries/{bam}'" for bam in expected[name])
            command = (folder / ".command.sh").read_text()
            assert f"-o '{name}##idx##{name}.bai' {inputs}" in command, command
    assert sorted(merged) == sorted(expected), merged
    for row in trace:
        if row["name"].startswith("CALL_PEAKS "):
            # The experiment and the control it is called against.
            sample, control = {
                "CALL_PEAKS (se_pair)": ("se_pair", "se_pair_control"),
                "CALL_PEAKS (pe_pair)": ("pe_pair", "pe_control"),
            }[row["name"]]
            staged = sorted(path.name for path in task_folder(case, row).glob("*.bam"))
            assert staged == sorted([f"{sample}.primary.bam", f"{control}.primary.bam"]), staged
    output = run_folder(case) / "output"
    for species, name, members, controls in (
        ("Plant_SE", "se_pair", ["se_treatment", "se_second"], ["se_control", "se_control_b"]),
        ("Plant_PE", "pe_pair", ["pe_treatment", "pe_again"], ["pe_control"]),
    ):
        folder = output / species / name
        lines = [f"{member}\ttreatment\tincluded\t-" for member in members]
        if docker and name == "se_pair":
            lines.append(f"se_bad\ttreatment\tskipped\t{reason}")
        lines += [f"{control}\tcontrol\tincluded\t-" for control in controls]
        record = (folder / f"{name}.merge.tsv").read_text()
        assert record == "sample_id\trole\tstatus\treason\n" + "".join(
            f"{line}\n" for line in lines
        )
        assert (folder / f"{name}.macs3_peaks.narrowPeak.gz").is_file(), list(folder.iterdir())
        assert (folder / f"{name}.peaks.RPM.tsv").is_file() and list(folder.glob("*.bw"))
        for member in members:
            # Each library keeps its own metadata and QC, but has no tracks or peaks of its own.
            library = output / species / member
            assert (library / f"{member}.metadata.tsv").is_file(), list(library.iterdir())
            assert (library / f"{member}.qc.report.spp.tsv").is_file()
            assert not list(library.glob("*.bw")) and not list(library.glob("*.macs3*"))
    assert not (output / "Plant_SE" / "se_pair_control").exists()
    log = (case / "nextflow-run.log").read_text()
    if docker:
        warning = f"se_pair: merged without its treatment se_bad: skipped ({reason})"
        assert warning in log, log[-3000:]
        # The merged BAMs hold every included library's reads, with their read groups.
        for name, folder in merged.items():
            bam = folder / name
            sources = sorted(
                path for path in (folder / "libraries").iterdir() if path.suffix == ".bam"
            )
            with pysam.AlignmentFile(str(bam)) as stream:
                groups = sorted(group["ID"] for group in stream.header.to_dict()["RG"])
                total = sum(1 for _ in stream)
            expected_groups: list[str] = []
            expected_total = 0
            for path in sources:
                with pysam.AlignmentFile(str(path)) as library:
                    expected_groups += [group["ID"] for group in library.header.to_dict()["RG"]]
                    expected_total += sum(1 for _ in library)
            assert (groups, total) == (sorted(expected_groups), expected_total), name
            assert total > 0 and (folder / f"{bam.name}.bai").stat().st_size > 0, name
    else:
        assert "merged without" not in log, log[-3000:]
        # A resumed run merges nothing again: each experiment's libraries keep the sheet's order.
        assert run_pipeline(case, sheet, resume=True).returncode == 0
        resumed = trace_rows(case, "resume")
        assert resumed and all(row["status"] == "CACHED" for row in resumed), resumed


def check_bams(work: Path) -> None:
    """Read real BAMs to verify MAPQ-zero retention, flags, and untrimmed sequences."""
    images = dict(
        line.split("=", 1)
        for line in (ROOT / "conf/genesis-images.lock").read_text().splitlines()
        if "=" in line
    )
    for row in trace_rows(work):
        if not row["name"].startswith("BWA_MEM3_ALIGN "):
            continue
        folder = work / "work" / row["hash"]
        # Trace hashes abbreviate the task directory's second component.
        folders = list(folder.parent.glob(folder.name + "*"))
        assert len(folders) == 1, folders
        stem = next(folders[0].glob("*.primary.bam")).name.removesuffix(".primary.bam")
        single_end = not (folders[0] / f"{stem}.read2.fastq.gz").exists()
        for suffix in ("bam", "bam.bai"):
            primary, qc = (folders[0] / f"{stem}.{kind}.{suffix}" for kind in ("primary", "qc"))
            # A single-end sample's QC alignment is its main one; a paired one's is read 1 alone.
            assert primary.samefile(qc) == single_end, qc
            assert primary.stat().st_size > 0 and qc.stat().st_size > 0, qc
        assert (folders[0] / "qc.bwa.log").exists() != single_end, folders[0]
        for bam in folders[0].glob("*.bam"):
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
                    images["GENESIS_ALIGNMENT_IMAGE"],
                    "samtools",
                    "view",
                    str(bam),
                ],
                capture_output=True,
                text=True,
                check=True,
                timeout=60,
            )
            records = [line.split("\t") for line in result.stdout.splitlines()]
            assert records and any(fields[4] == "0" for fields in records), bam
            assert all(not int(fields[1]) & 2308 for fields in records), bam
            # Only the SPP alignment uses read 1 cut to 50 bp; the others keep all 75 bases.
            length = 50 if bam.name.endswith(".spp.bam") else 75
            assert all(len(fields[9]) == length for fields in records), bam
            if bam.name.endswith((".qc.bam", ".spp.bam")):
                assert all(not int(fields[1]) & 1 for fields in records), bam


def check_reference_failures(work: Path, sheet: Path, *, docker: bool) -> None:
    """Reject sheets with unusable references before any task, using copied references."""
    parent = work / "reference-failures"
    parent.mkdir()
    original = {
        p.relative_to(work / "references"): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in (work / "references").rglob("*")
        if p.is_file()
    }

    def reject(scenario: str, diagnostic: str) -> None:
        case = parent / scenario
        case.mkdir()
        references = case / "references"
        shutil.copytree(work / "references", references)
        shutil.copy2(work / "limits.config", case / "limits.config")
        samples = list(csv.DictReader(sheet.open(), delimiter="\t"))
        control = next(row for row in samples if row["sample_id"] == "se_control")
        if scenario == "id-collision":
            shutil.copy2(references / "se.fa.gz", references / "se.fna.gz")
            samples.append({**control, "sample_id": "collision", "reference_fasta": "se.fna.gz"})
        else:
            samples.append({**control, "sample_id": "orphan", "reference_fasta": "absent.fa.gz"})
        candidate = case / "samples.tsv"
        write_sheet(candidate, samples)
        assert run_pipeline(case, candidate, docker=docker, expect_failure=True).returncode != 0
        assert diagnostic in (case / "output-run.log").read_text()
        assert trace_rows(case) == []

    in_parallel(
        [
            functools.partial(reject, "id-collision", "reference ID collision"),
            functools.partial(reject, "missing-reference", "reference missing: absent.fa.gz"),
        ]
    )
    assert original == {
        p.relative_to(work / "references"): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in (work / "references").rglob("*")
        if p.is_file()
    }


# bwa-mem3 writes no .0123, the unpacked reference bwa-mem2 also wrote and loaded.
INDEX_SUFFIXES = (".amb", ".ann", ".bwt.2bit.64", ".pac")


def reference_record(references: Path, ref_id: str, fasta: str) -> str:
    """The <fasta>.sha256 content BWA_MEM3_INDEX writes: FASTA hash, then product sizes."""
    lines = [f"{hashlib.sha256((references / fasta).read_bytes()).hexdigest()}  {fasta}"]
    for relative in [f"{ref_id}.chrom.sizes"] + [
        f"{ref_id}.bwa-mem2/genome{s}" for s in INDEX_SUFFIXES
    ]:
        lines.append(f"{(references / relative).stat().st_size}  {relative}")
    return "\n".join(lines) + "\n"


def reference_products(references: Path, ref_id: str, built: Path | None) -> None:
    """Products for <ref_id>.fa.gz with a valid record, as a real run would publish.

    Copied from the SE reference in built, or stand-ins when built is None (stub runs).
    """
    if built:
        shutil.copy2(built / "se.chrom.sizes", references / f"{ref_id}.chrom.sizes")
        shutil.copytree(built / "se.bwa-mem2", references / f"{ref_id}.bwa-mem2")
    else:
        (references / f"{ref_id}.chrom.sizes").write_text("chr1\t2000000\n")
        (references / f"{ref_id}.bwa-mem2").mkdir()
        for suffix in INDEX_SUFFIXES:
            (references / f"{ref_id}.bwa-mem2/genome{suffix}").write_text(f"{ref_id}{suffix}\n")
    (references / f"{ref_id}.fa.gz.sha256").write_text(
        reference_record(references, ref_id, f"{ref_id}.fa.gz")
    )


def check_persist_dir(work: Path, sheet: Path) -> None:
    """With --persist_dir, output and trace files go to persist_dir/run_name; work stays put."""
    case = launch_folder(work, "persist")
    persist = case / "persistent"
    assert run_pipeline(case, sheet, extra=["--persist_dir", str(persist)]).returncode == 0
    published = persist / sheet.parent.name / sheet.stem
    for name in ("genesis-images.lock", "git-status.txt", "multiqc/multiqc_report.html"):
        assert (published / "output" / name).is_file(), name
    assert any((published / "output").glob("*/*/*.metadata.tsv")), "no per-sample output"
    assert list((published / "trace").glob("execution_report_*.html")), "no execution report"
    workspace_run = case / "published" / sheet.parent.name / sheet.stem
    assert not (workspace_run / "output").exists() and not (workspace_run / "trace").exists()
    assert any((case / "work").iterdir()), "no work directory"


def check_gzipped_sheet(work: Path, sheet: Path) -> None:
    """A gzipped sample sheet (.tsv.gz) is accepted, decompressed into trace/, and strips .tsv.gz
    from its default run_name."""
    case = work / "cases" / "gzipped-sheet"
    case.mkdir(parents=True)
    shutil.copy2(work / "limits.config", case / "limits.config")
    references = case / "references"
    references.mkdir()
    for name in sorted(
        {row["reference_fasta"] for row in csv.DictReader(sheet.open(), delimiter="\t")}
    ):
        shutil.copy2(work / "references" / name, references / name)
    gz_sheet = case / "samples.tsv.gz"
    plain = sheet.read_bytes()
    gz_sheet.write_bytes(gzip.compress(plain))
    assert run_pipeline(case, gz_sheet, extra=["--references_only", "true"]).returncode == 0
    saved = saved_sheets(case)
    assert len(saved) == 1 and saved[0].read_bytes() == plain, saved
    assert saved[0].parent.parent == case / "published" / "gzipped-sheet" / "samples", saved


def check_references_only(work: Path, sheet: Path) -> None:
    """--references_only builds each reference the sheet needs, once, and processes no samples;
    then, with every product current, it runs nothing. Chunk workers run it before any chunk."""
    case = work / "cases" / "references-only"
    case.mkdir(parents=True)
    shutil.copy2(work / "limits.config", case / "limits.config")
    references = case / "references"
    references.mkdir()
    # The sheet's own: other phases add FASTAs to the fixture's folder meanwhile.
    fastas = sorted(
        {row["reference_fasta"] for row in csv.DictReader(sheet.open(), delimiter="\t")}
    )
    for name in fastas:
        shutil.copy2(work / "references" / name, references / name)
    assert run_pipeline(case, sheet, extra=["--references_only", "true"]).returncode == 0
    processes = sorted(row["name"].split(" (")[0] for row in trace_rows(case))
    built = [f"GET_REFERENCES:{name}" for name in ("BWA_MEM3_INDEX", "CHROM_SIZES")]
    assert processes == sorted(built * len(fastas)), processes
    assert not list((case / "published").rglob("*.metadata.tsv")), "samples were processed"
    # Stub runs publish no products; with valid ones there, as a real run leaves, nothing runs.
    for name in fastas:
        reference_products(references, name.removesuffix(".fa.gz"), None)
    assert (
        run_pipeline(case, sheet, suffix="again", extra=["--references_only", "true"]).returncode
        == 0
    )
    assert trace_rows(case, "again") == [], trace_rows(case, "again")


def check_reference_rebuild(work: Path, sheet: Path, *, docker: bool) -> None:
    """Rebuild a reference only when its FASTA hash or a recorded product size is off.

    Each scenario is its own copy of the SE reference with one library, so a single run
    checks them all: exactly the altered references are rebuilt, the rest are reused.
    """
    built = work / "references"
    if docker:
        # The real run published products and a record the reader must accept.
        assert (built / "se.fa.gz.sha256").read_text() == reference_record(built, "se", "se.fa.gz")

    def changed_fasta(references: Path, ref_id: str) -> None:
        fasta = references / f"{ref_id}.fa.gz"
        content = gzip.decompress(fasta.read_bytes())
        fasta.write_bytes(gzip.compress(content.replace(b"A", b"T", 1), mtime=0))

    def empty_index(references: Path, ref_id: str) -> None:
        (references / f"{ref_id}.bwa-mem2/genome.ann").write_bytes(b"")

    def resized_index(references: Path, ref_id: str) -> None:
        index = references / f"{ref_id}.bwa-mem2/genome.ann"
        index.write_bytes(index.read_bytes() + b"x")  # e.g. replaced or partly copied

    def hash_only(references: Path, ref_id: str) -> None:
        record = references / f"{ref_id}.fa.gz.sha256"
        record.write_text(record.read_text().splitlines()[0] + "\n")  # earlier one-line format

    def stale_hash(references: Path, ref_id: str) -> None:
        record = references / f"{ref_id}.fa.gz.sha256"
        record.write_text("0" * 64 + record.read_text()[64:])

    def bwa_mem2_record(references: Path, ref_id: str) -> None:
        # Products of bwa-mem2, which also wrote and recorded genome.0123.
        unpacked = references / f"{ref_id}.bwa-mem2/genome.0123"
        unpacked.write_bytes(b"unpacked reference\n")
        record = references / f"{ref_id}.fa.gz.sha256"
        line = f"{unpacked.stat().st_size}  {ref_id}.bwa-mem2/genome.0123\n"
        record.write_text(record.read_text() + line)

    cases: dict[str, Callable[[Path, str], object] | None] = {
        "unchanged": None,
        "changed_fasta": changed_fasta,
        "missing_record": lambda r, ref_id: (r / f"{ref_id}.fa.gz.sha256").unlink(),
        "empty_index": empty_index,
        "resized_index": resized_index,
        "hash_only_record": hash_only,
        "stale_hash": stale_hash,
        "bwa_mem2_record": bwa_mem2_record,
    }
    case = work / "reference-rebuild"
    references = case / "references"
    references.mkdir(parents=True)
    shutil.copy2(work / "limits.config", case / "limits.config")
    with sheet.open() as stream:
        control = next(
            row
            for row in csv.DictReader(stream, delimiter="\t")
            if row["sample_id"] == "se_control"
        )
    rows = []
    for ref_id, change in cases.items():
        shutil.copy2(built / "se.fa.gz", references / f"{ref_id}.fa.gz")
        reference_products(references, ref_id, built if docker else None)
        if change:
            change(references, ref_id)
        rows.append({**control, "sample_id": ref_id, "reference_fasta": f"{ref_id}.fa.gz"})
    candidate = case / "samples.tsv"
    write_sheet(candidate, rows)
    before = {path: path.read_bytes() for path in sorted(references.rglob("*")) if path.is_file()}
    assert run_pipeline(case, candidate, docker=docker).returncode == 0
    names = [row["name"] for row in trace_rows(case)]
    rebuilt = {ref_id for ref_id, change in cases.items() if change}
    for process in ("GET_REFERENCES:CHROM_SIZES", "GET_REFERENCES:BWA_MEM3_INDEX"):
        tags = {
            name.removeprefix(f"{process} (").removesuffix(")")
            for name in names
            if name.startswith(f"{process} (")
        }
        assert tags == rebuilt, (process, sorted(tags))
    after = {path: path.read_bytes() for path in sorted(references.rglob("*")) if path.is_file()}
    if docker:
        # A rebuild publishes fresh products and a record matching them; reuse changes nothing.
        for ref_id in rebuilt:
            record = (references / f"{ref_id}.fa.gz.sha256").read_text()
            assert record == reference_record(references, ref_id, f"{ref_id}.fa.gz"), ref_id
        unchanged = {
            path: data
            for path, data in before.items()
            if path.name.startswith("unchanged.") or path.parent.name.startswith("unchanged.")
        }
        assert all(after[path] == data for path, data in unchanged.items())
    else:
        # Stub runs never publish into the references folder.
        assert after == before


def check_resume_repair(work: Path, sheet: Path) -> None:
    """A resumed run repairs a damaged published product, though its rebuild comes from the cache.

    Runs resume by default, and publishDir keeps existing files on resume unless overwrite is set.
    """
    references = work / "references"
    index = references / "se.bwa-mem2/genome.ann"
    intact = index.read_bytes()
    index.write_bytes(intact + b"x")  # e.g. partly copied over
    assert run_pipeline(work, sheet, docker=True, resume=True, suffix="repair").returncode == 0
    rebuilt = [
        row
        for row in trace_rows(work, "repair")
        if row["name"] in {"GET_REFERENCES:CHROM_SIZES (se)", "GET_REFERENCES:BWA_MEM3_INDEX (se)"}
    ]
    # The rebuild is taken from the task cache, as its inputs did not change.
    assert len(rebuilt) == 2 and all(row["status"] == "CACHED" for row in rebuilt), rebuilt
    assert index.read_bytes() == intact
    assert (references / "se.fa.gz.sha256").read_text() == reference_record(
        references, "se", "se.fa.gz"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--docker", action="store_true", help="Use real tools in existing Docker images"
    )
    parser.add_argument(
        "--keep",
        action="store_true",
        help="Retain fixtures, logs, and work directories",
    )
    args = parser.parse_args()
    runs = ROOT / "tests" / ".runs"
    runs.mkdir(exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="docker-" if args.docker else "regression-", dir=runs))
    passed = False
    try:
        assert (
            hashlib.sha256(
                (ROOT / "vendor/phantompeakqualtools/run_spp.R").read_bytes()
            ).hexdigest()
            == "778511418f32602383da97526a8f56033fa136577372dff14d014bef57866aaa"
        )
        if not args.docker:
            check_sheets(work)
            check_metadata(work)
        (work / "inputs").mkdir()
        with serve(work / "inputs", docker=args.docker) as base_url:
            sheet = create_fixture(work, base_url, docker=args.docker)
            raw_before = {
                str(path): hashlib.sha256(path.read_bytes()).hexdigest()
                for path in (work / "inputs").rglob("*.fastq.gz")
            }
            (work / "raw-input-sha256.json").write_text(json.dumps(raw_before, indent=2) + "\n")
            assert run_pipeline(work, sheet, docker=args.docker).returncode == 0
            check_outputs(work, docker=args.docker)
            if args.docker:
                check_bams(work)

            def resume_and_report() -> None:
                check_resume(work, sheet, docker=args.docker)
                # The report cases read the published output that resuming republishes.
                if args.docker:
                    subprocess.run(
                        [
                            sys.executable,
                            str(ROOT / "tests/verify_multiqc.py"),
                            "--source",
                            str(run_folder(work) / "output"),
                            "--manifest",
                            str(
                                run_folder(work)
                                / "output/multiqc/multiqc_data/genesis_provenance.json"
                            ),
                            "--work",
                            str(work / "multiqc-cases"),
                        ],
                        check=True,
                        timeout=900,
                    )

            # Independent of each other, each in its own launch folder, so they run at once.
            phases: list[Callable[[], object]] = [
                resume_and_report,
                functools.partial(check_merge_groups, work, base_url, docker=args.docker),
                functools.partial(check_reference_failures, work, sheet, docker=args.docker),
                functools.partial(check_reference_rebuild, work, sheet, docker=args.docker),
            ]
            if args.docker:
                phases += [
                    functools.partial(check_download_failures, work, base_url),
                    functools.partial(check_peak_model_failure, work, base_url),
                    functools.partial(
                        subprocess.run,
                        [
                            sys.executable,
                            str(ROOT / "tests/verify_fastqc.py"),
                            "--work",
                            str(work / "fastqc-cases"),
                        ],
                        check=True,
                        timeout=900,
                    ),
                ]
            else:
                phases.append(functools.partial(check_failures, work, sheet))
                phases.append(functools.partial(check_persist_dir, work, sheet))
                phases.append(functools.partial(check_references_only, work, sheet))
                phases.append(functools.partial(check_gzipped_sheet, work, sheet))
            in_parallel(phases)
            if args.docker:
                # After the phases above, which read the references folder this changes.
                check_resume_repair(work, sheet)
            assert raw_before == {
                path: hashlib.sha256(Path(path).read_bytes()).hexdigest() for path in raw_before
            }
        label = "Real-tool Docker end-to-end" if args.docker else "Nextflow regression"
        print(f"{label} validation passed.", flush=True)
        passed = True
    finally:
        if args.keep or not passed:
            print(f"Artifacts retained: {work}", flush=True)
        else:
            shutil.rmtree(work)


if __name__ == "__main__":
    main()
