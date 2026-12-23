"""Offline checks of DOWNLOAD (modules/common/download.nf), run through tests/download_harness.nf.

A local server stands in for NCBI's SRA locator, AWS and ENA, and stand-in fastq-dump,
fasterq-dump, vdb-dump and pigz go first on PATH, then workflows/bin (sra-fetch, sra-split).
DOWNLOAD_SRA must convert SRA runs with ENA's read names, aligned ones too, keeping only the spots
with every mate, and record a sample for DOWNLOAD_URLS to fetch from its FASTQ URLs when its SRA
run is unavailable, corrupt, or of another layout; a conversion that fails otherwise stops the run.
"""

from __future__ import annotations

import csv
import functools
import gzip
import hashlib
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import tempfile
from pathlib import Path

from verify_pipeline import (
    ROOT,
    executor_limits,
    failed_task_errors,
    in_parallel,
    run_logged,
    serve,
)

# Streams FASTQ records as fastq-dump -N FIRST -X LAST --split-spot -Z does from the stand-in .sra
# file (JSON: the run and each mate's reads as [name, sequence, quality]): each spot's reads in
# turn, headers formatted with --defline-seq and --defline-qual, and its count on stderr. An empty
# read has no record. Appends its arguments to fastq-dump.args. Fails, as on a corrupt file, when
# the file has "crash" set.
FAKE_FASTQ_DUMP = """#!{python}
import json, sys
from pathlib import Path
args = sys.argv[1:]
with open("fastq-dump.args", "a") as log:
    log.write(json.dumps(args) + "\\n")
option = lambda name: args[args.index(name) + 1]
run = json.loads(Path(args[-1]).read_text())
if run.get("crash"):
    sys.exit("fastq-dump stand-in: crashed")
accession, mates = run["run"], run["mates"]
first, last = int(option("-N")), int(option("-X"))
for spot in range(first, last + 1):
    for mate, reads in enumerate(mates, 1):
        read, sequence, quality = reads[spot - 1]
        if not sequence:
            continue
        fields = {{"$ac": accession, "$si": str(spot), "$sn": read, "$ri": str(mate)}}
        lines = [option("--defline-seq"), sequence, option("--defline-qual"), quality]
        for key, value in fields.items():
            lines[0] = lines[0].replace(key, value)
            lines[2] = lines[2].replace(key, value)
        sys.stdout.write("\\n".join(lines) + "\\n")
print(f"Read {{last - first + 1}} spots for {{accession}}", file=sys.stderr)
"""
# fasterq-dump --split-spot -o FILE, as sra-split calls it on aligned runs: every spot's reads to
# FILE, headers formatted with --seq-defline and --qual-defline, an empty read as an empty record
# (sra-split drops it), and the count on stderr. Appends its arguments to fasterq-dump.args.
FAKE_FASTERQ_DUMP = """#!{python}
import json, sys
from pathlib import Path
args = sys.argv[1:]
log_path = Path("fasterq-dump.args")
with log_path.open("a") as log:
    log.write(json.dumps(args) + "\\n")
attempt = len(log_path.read_text().splitlines())
option = lambda name: args[args.index(name) + 1]
run = json.loads(Path(args[-1]).read_text())
if attempt <= run.get("vfs_fail_tries", 0):
    print(
        "2026-12-21T15:43:53 fasterq-dump.3.4.1 err: error unexpected while resolving query "
        "within virtual file system module - The server encountered an error while executing a "
        "command ( 500 )\\n"
        "2026-12-21T15:43:53 fasterq-dump.3.4.1 warn: can't open NC_003074.8 as a RefSeq\\n"
        "fasterq-dump quit with error code 3",
        file=sys.stderr,
    )
    sys.exit(3)
accession, mates = run["run"], run["mates"]
with open(option("-o"), "w") as output:
    for spot in range(1, len(mates[0]) + 1):
        for mate, reads in enumerate(mates, 1):
            read, sequence, quality = reads[spot - 1]
            fields = {{"$ac": accession, "$si": str(spot), "$sn": read, "$ri": str(mate)}}
            lines = [option("--seq-defline"), sequence, option("--qual-defline"), quality]
            for key, value in fields.items():
                lines[0] = lines[0].replace(key, value)
                lines[2] = lines[2].replace(key, value)
            output.write("\\n".join(lines) + "\\n")
print(f"spots read      : {{len(mates[0]):,}}", file=sys.stderr)
"""
# vdb-dump --info FILE: the stand-in .sra file's spot count, as SEQ. vdb-dump --table_enum FILE:
# its tables, with PRIMARY_ALIGNMENT when it has "aligned" set.
FAKE_VDB_DUMP = """#!{python}
import json, sys
from pathlib import Path
run = json.loads(Path(sys.argv[-1]).read_text())
if "--table_enum" in sys.argv:
    print("tbl : PRIMARY_ALIGNMENT" if run.get("aligned") else "tbl : SEQUENCE")
else:
    print(f"SEQ    : {{len(run['mates'][0]):,}}")
"""
# pigz -p N -4 (stdin to stdout, as sra-split calls it) and pigz -dc FILE (as DOWNLOAD_URLS
# does); each call's arguments are appended to pigz.args.
FAKE_PIGZ = """#!{python}
import gzip, json, shutil, sys
args = sys.argv[1:]
with open("pigz.args", "a") as log:
    log.write(json.dumps(args) + "\\n")
if "-dc" in args:
    with gzip.open(args[-1], "rb") as stream:
        shutil.copyfileobj(stream, sys.stdout.buffer)
else:
    sys.stdout.buffer.write(gzip.compress(sys.stdin.buffer.read(), mtime=0))
"""
# md5sum < FILE, for hosts without it (macOS).
FAKE_MD5SUM = """#!{python}
import hashlib, sys
print(hashlib.md5(sys.stdin.buffer.read()).hexdigest() + "  -")
"""

LAYOUTS = {"PE": 2, "SE": 1}


def reads(prefix: str, count: int = 3) -> list[list[str]]:
    """Reads as [name, sequence, quality]."""
    return [
        [f"{prefix}:{index}", "ACGT" * (5 + index), "I" * (20 + 4 * index)]
        for index in range(count)
    ]


def ena_fastq(run: str, mate: int, mate_reads: list[list[str]]) -> str:
    """A mate's reads as ENA writes them."""
    return "".join(
        f"@{run}.{spot} {name}/{mate}\n{sequence}\n+\n{quality}\n"
        for spot, (name, sequence, quality) in enumerate(mate_reads, 1)
    )


def complete_fastqs(run: str, mates: list[list[list[str]]]) -> list[bytes]:
    """Each mate's FASTQ as ENA writes RUN_1 and RUN_2: only the spots with every mate, an empty
    sequence marking a missing read."""
    spots = [
        (number, spot)
        for number, spot in enumerate(zip(*mates, strict=True), 1)
        if all(sequence for _name, sequence, _quality in spot)
    ]
    return [
        "".join(
            f"@{run}.{number} {spot[mate][0]}/{mate + 1}\n{spot[mate][1]}\n+\n{spot[mate][2]}\n"
            for number, spot in spots
        ).encode()
        for mate in range(len(mates))
    ]


def ena_urls(base: str, run: str, layout: str) -> list[str]:
    folder = f"{base}/vol1/fastq/{run[:6]}/00{run[-1]}/{run}"
    if layout == "SE":
        return [f"{folder}/{run}.fastq.gz"]
    return [f"{folder}/{run}_1.fastq.gz", f"{folder}/{run}_2.fastq.gz"]


def publish(root: Path, base: str, url: str, contents: bytes) -> None:
    """Serve contents at url."""
    path = root / url.removeprefix(base + "/")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(contents)


def add_sra_run(
    root: Path,
    base: str,
    run: str,
    mates: list[list[list[str]]],
    *,
    md5: str = "",
    crash: bool = False,
    aligned: bool = False,
    vfs_fail_tries: int = 0,
    locator: bool = True,
) -> None:
    """Serve a stand-in .sra file for run, and, unless locator is false, the locator's answer for
    it, with md5 if given."""
    contents = json.dumps(
        {
            "run": run,
            "mates": mates,
            "crash": crash,
            "aligned": aligned,
            "vfs_fail_tries": vfs_fail_tries,
        }
    ).encode()
    link = f"{base}/sra/{run}/{run}"
    publish(root, base, link, contents)
    located = {
        "version": "2",
        "result": [
            {
                "bundle": run,
                "status": 200,
                "msg": "ok",
                "files": [
                    {
                        "accession": run,
                        "type": "sra",
                        "name": run,
                        "size": len(contents),
                        "md5": md5 or hashlib.md5(contents).hexdigest(),
                        "locations": [{"service": "s3", "region": "us-east-1", "link": link}],
                    }
                ],
            }
        ],
    }
    if locator:
        publish(root, base, f"{base}/sdl/{run}", json.dumps(located).encode())


def run_harness(
    folder: Path,
    tools: Path,
    base: str,
    samples: list[dict[str, str]],
    alternatives: str = "",
    settings: str = "",
    *,
    resume: bool = False,
    resume_suffix: str = "-resume",
) -> int:
    """Run the harness on samples in folder, with extra Nextflow settings if given. A resumed
    run reuses the folder's sheet and settings, and writes its trace and logs with a suffix,
    -resume unless given (trace-resume.tsv)."""
    suffix = resume_suffix if resume else ""
    sheet = folder / "samples.tsv"
    limits = folder / "limits.config"
    if not resume:
        folder.mkdir()
        columns = ["sample_id", "layout", "read1_url", "read2_url"]
        sheet.write_text(
            "\t".join(columns)
            + "\n"
            + "".join("\t".join(row[c] for c in columns) + "\n" for row in samples)
        )
        limits.write_text(executor_limits(docker=False) + settings)
    command = [
        "nextflow",
        "-log",
        str(folder / f"nextflow{suffix}.log"),
        "run",
        str(ROOT / "tests/download_harness.nf"),
        # The profiles are defined with each workflow's settings; DOWNLOAD uses none of the rest.
        "-c",
        str(ROOT / "conf/dap-seq.config"),
        "-profile",
        "local,test",
        "-c",
        str(limits),
        "--input",
        str(sheet),
        "--run_dir",
        str(folder / "published"),
        "--sra_locate_url",
        f"{base}/sdl/",
        "-with-trace",
        str(folder / f"trace{suffix}.tsv"),
        "-work-dir",
        str(folder / "work"),
        "-ansi-log",
        "false",
    ]
    if alternatives:
        command += ["--url_alternatives", alternatives]
    if resume:
        command.append("-resume")
    environment = {
        **os.environ,
        # Nextflow adds the main script's bin/ to PATH, and the harness is in tests/.
        "PATH": ":".join(
            [str(tools), str(ROOT / "workflows/bin"), str(Path(sys.executable).parent)]
            + [os.environ["PATH"]]
        ),
        "NXF_OFFLINE": "true",
        "NXF_DISABLE_CHECK_LATEST": "true",
        # sra-fetch's fallback when the locator fails: the stand-in bucket, as add_sra_run serves.
        "SRA_DIRECT_URL": f"{base}/sra/",
        "SRA_SPLIT_RETRY_DELAY": "0",
    }
    print(f"Running DOWNLOAD harness in {folder}", flush=True)
    result = run_logged(
        command,
        cwd=folder,
        env=environment,
        log=folder / f"output{suffix}.log",
        timeout=300,
        expect_failure=True,
    )
    return result.returncode


def task_folders(folder: Path, trace: str = "trace.tsv") -> dict[tuple[str, str], list[Path]]:
    """Each attempt's task folder, from the harness's trace, by process and sample: the process
    is DOWNLOAD_SRA or DOWNLOAD_URLS, and the sample its task's tag. A resumed run's trace lists
    its cached tasks too."""
    with (folder / trace).open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    tasks: dict[tuple[str, str], list[Path]] = {}
    for row in rows:
        process, tag = row["name"].split(" ", 1)
        (path,) = (folder / "work").glob(f"{row['hash']}*")
        key = (process.removeprefix("DOWNLOAD:"), tag.strip("()"))
        tasks.setdefault(key, []).append(path)
    return tasks


def trace_hashes(folder: Path, trace: str) -> dict[str, str]:
    """Each task's hash in a trace (the last attempt's), by its name."""
    with (folder / trace).open() as stream:
        return {row["name"]: row["hash"] for row in csv.DictReader(stream, delimiter="\t")}


def main() -> None:
    runs = ROOT / "tests" / ".runs"
    runs.mkdir(exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="download-", dir=runs))
    tools = work / "tools"
    tools.mkdir()
    stand_ins = {
        "fastq-dump": FAKE_FASTQ_DUMP,
        "fasterq-dump": FAKE_FASTERQ_DUMP,
        "vdb-dump": FAKE_VDB_DUMP,
        "pigz": FAKE_PIGZ,
    }
    if shutil.which("md5sum") is None:
        stand_ins["md5sum"] = FAKE_MD5SUM
    for name, text in stand_ins.items():
        (tools / name).write_text(text.format(python=sys.executable))
        (tools / name).chmod(0o755)
    root = work / "server"
    root.mkdir()
    passed = False
    try:
        with serve(root, docker=False) as base:
            in_parallel(
                [
                    functools.partial(check_downloads, work, tools, root, base),
                    functools.partial(check_failure, work, tools, root, base),
                    functools.partial(check_crash, work, tools, root, base),
                    functools.partial(check_fetch_scripts, work, tools, root, base),
                ]
            )
        passed = True
        print("DOWNLOAD SRA and URL checks passed.")
    finally:
        if passed:
            shutil.rmtree(work)


def sample(sample_id: str, layout: str, urls: list[str]) -> dict[str, str]:
    return {
        "sample_id": sample_id,
        "layout": layout,
        "read1_url": urls[0],
        "read2_url": urls[1] if layout == "PE" else "-",
    }


def closed_port() -> int:
    """A local port nothing listens on, so connections to it are refused."""
    with socket.socket() as listener:
        listener.bind(("127.0.0.1", 0))
        return listener.getsockname()[1]


def check_downloads(work: Path, tools: Path, root: Path, base: str) -> None:
    """SRA runs converted, samples whose SRA run fails fetched from their URLs, and URLs that
    fail fetched from their alternatives."""
    expected: dict[str, list[bytes]] = {}
    samples = []
    # Converted from SRA. Their ENA FASTQs are not served: using them would fail. A run with a
    # spot missing a mate keeps only its complete spots, as ENA's RUN_1 and RUN_2 do; a run that
    # stores aligned reads is converted by fasterq-dump, here with spot 2 missing its first read.
    # locator_down_sra: its locator fails, so it is fetched from the bucket (no NCBI MD5).
    converted = {
        "locator_down_sra": ("SRR0000011", "PE", None, False),
        "pe_sra": ("SRR0000001", "PE", None, False),
        "se_sra": ("SRR0000002", "SE", None, False),
        "singleton_sra": ("SRR0000010", "PE", (1, 2), False),
        "aligned_sra": ("SRR0000009", "PE", (0, 1), True),
    }
    lines = {}
    for sample_id, (run, layout, missing, aligned) in converted.items():
        mates = [reads(f"{sample_id}{mate}") for mate in range(LAYOUTS[layout])]
        if missing is not None:
            mate, spot = missing
            mates[mate][spot][1:] = ["", ""]
        add_sra_run(
            root, base, run, mates, aligned=aligned, locator=sample_id != "locator_down_sra"
        )
        expected[sample_id] = complete_fastqs(run, mates)
        lines[sample_id] = 8 if missing else 12
        samples.append(sample(sample_id, layout, ena_urls(base, run, layout)))
    # A paired-end run NCBI loaded with mate 1 in spots 1..N and mate 2 in spots (N+1)..(2*N):
    # sra-split verifies the split-half layout and renumbers mate 2 QNAMEs to match mate 1.
    split_r1 = [[str(i + 1), seq, qual] for i, (_n, seq, qual) in enumerate(reads("split_r1"))]
    split_r2 = [[str(i + 4), seq, qual] for i, (_n, seq, qual) in enumerate(reads("split_r2"))]
    empty = [["", "", ""] for _ in range(3)]
    add_sra_run(root, base, "ERR0000012", [split_r1 + empty, empty + split_r2])
    expected_split_r2 = [[str(i + 1), seq, qual] for i, (_n, seq, qual) in enumerate(split_r2)]
    expected["split_half_sra"] = complete_fastqs("ERR0000012", [split_r1, expected_split_r2])
    lines["split_half_sra"] = 12
    samples.append(sample("split_half_sra", "PE", ena_urls(base, "ERR0000012", "PE")))
    # An aligned run whose first two fasterq-dump attempts hit NCBI VFS 500s succeeds on try 3.
    retry_mates = [reads("vfs_r1"), reads("vfs_r2")]
    add_sra_run(root, base, "SRR0000014", retry_mates, aligned=True, vfs_fail_tries=2)
    expected["aligned_vfs_retry_sra"] = complete_fastqs("SRR0000014", retry_mates)
    lines["aligned_vfs_retry_sra"] = 12
    samples.append(sample("aligned_vfs_retry_sra", "PE", ena_urls(base, "SRR0000014", "PE")))
    # A single-end sample pointing at ENA's RUN_1.fastq.gz (mate 1 of a paired-end run): converts
    # via DOWNLOAD_SRA, keeping only complete pairs' read 1 and discarding mate 2 via "2=-".
    se_mate1_mates = [reads("sem1_r1"), reads("sem1_r2")]
    se_mate1_mates[1][2][1:] = ["", ""]
    add_sra_run(root, base, "SRR0000016", se_mate1_mates)
    expected["se_mate1_sra"] = [complete_fastqs("SRR0000016", se_mate1_mates)[0]]
    lines["se_mate1_sra"] = 8
    samples.append(sample("se_mate1_sra", "SE", [ena_urls(base, "SRR0000016", "PE")[0]]))
    # Fetched from their URLs, each with the reason recorded: a corrupt .sra, a run the locator
    # does not know, a run of the other layout, an interleaved split-spot run that violates the
    # half-and-half layout, an aligned run whose NCBI VFS server fails all 3 tries, and a locator
    # that fails (HTTP 404) for a run the bucket lacks too.
    fallbacks = {
        "bad_md5": ("SRR0000003", "PE", "the .sra file's MD5 differs from NCBI's"),
        "unknown": ("SRR0000004", "SE", "NCBI's locator lists no .sra file"),
        "wrong_layout": ("SRR0000005", "PE", "its .sra file is not of the sample's layout"),
        "interleaved_split": ("ERR0000013", "PE", "its .sra file is not of the sample's layout"),
        "aligned_vfs_fallback": (
            "SRR0000015",
            "PE",
            "NCBI's reference server failed while converting its aligned .sra file",
        ),
        "no_locator": ("SRR0000007", "SE", "NCBI's locator failed"),
    }
    for sample_id, (run, layout, _reason) in fallbacks.items():
        if sample_id == "bad_md5":
            add_sra_run(root, base, run, [reads("x"), reads("y")], md5="0" * 32)
        elif sample_id == "unknown":
            publish(
                root, base, f"{base}/sdl/{run}", b'{"version": "2","result": [{"status": 404}]}'
            )
        elif sample_id == "wrong_layout":
            add_sra_run(root, base, run, [reads("single")])
        elif sample_id == "interleaved_split":
            # 4 spots: R1, R2, R1, R2 (not 1..2=R1 and 3..4=R2) -> must NOT be paired blindly.
            r1 = reads("il1")[:2]
            r2 = reads("il2")[:2]
            blank = ["", "", ""]
            add_sra_run(
                root, base, run, [[r1[0], blank, r1[1], blank], [blank, r2[0], blank, r2[1]]]
            )
        elif sample_id == "aligned_vfs_fallback":
            add_sra_run(
                root, base, run, [reads("vf1"), reads("vf2")], aligned=True, vfs_fail_tries=3
            )
        urls = ena_urls(base, run, layout)
        expected[sample_id] = []
        for mate, url in enumerate(urls, 1):
            contents = gzip.compress(ena_fastq(run, mate, reads(f"ena{mate}")).encode(), mtime=0)
            publish(root, base, url, contents)
            expected[sample_id].append(contents)
        samples.append(sample(sample_id, layout, urls))
    # Not ENA's FASTQs of a run: fetched from its URL, without asking NCBI.
    plain = f"{base}/elsewhere/plain_R1.fastq.gz"
    publish(root, base, plain, gzip.compress(ena_fastq("X", 1, reads("plain")).encode(), mtime=0))
    expected["plain"] = [(root / "elsewhere/plain_R1.fastq.gz").read_bytes()]
    samples.append(sample("plain", "SE", [plain]))
    # A server that refuses connections, as CNCB's HTTPS one did: each mate is fetched from its
    # alternative, the same path on the test server (--url_alternatives).
    down = f"http://127.0.0.1:{closed_port()}"
    expected["alternative"] = []
    for mate in (1, 2):
        contents = gzip.compress(ena_fastq("A", mate, reads(f"alt{mate}")).encode(), mtime=0)
        publish(root, base, f"{base}/mirror/alt_R{mate}.fastq.gz", contents)
        expected["alternative"].append(contents)
    samples.append(
        sample("alternative", "PE", [f"{down}/mirror/alt_R{mate}.fastq.gz" for mate in (1, 2)])
    )

    folder = work / "downloads"
    assert run_harness(folder, tools, base, samples, f"{down}/={base}/") == 0, folder
    tasks = task_folders(folder)
    # One task per sample in DOWNLOAD_SRA, with the plain URL never asked of NCBI, and one per
    # sample fetched from its URLs: the plain one and each fallback.
    urls_only = ["plain", "alternative"]
    sra_ids = sorted(sample_id for sample_id in expected if sample_id not in urls_only)
    assert sorted(tasks) == sorted(
        [("DOWNLOAD_SRA", sample_id) for sample_id in sra_ids]
        + [("DOWNLOAD_URLS", sample_id) for sample_id in [*fallbacks, *urls_only]]
    ), sorted(tasks)
    assert all(len(attempts) == 1 for attempts in tasks.values()), tasks
    task = {key: attempts[0] for key, attempts in tasks.items()}
    # Each mate tried at the refused server first, then at its alternative, in one attempt; a URL
    # that works, or has no alternative, is tried alone.
    errors = (task["DOWNLOAD_URLS", "alternative"] / ".command.err").read_text()
    for mate in (1, 2):
        assert f"url-fetch: {down}/mirror/alt_R{mate}.fastq.gz: curl: (7)" in errors, errors
    for sample_id in [*fallbacks, "plain"]:
        assert "url-fetch:" not in (task["DOWNLOAD_URLS", sample_id] / ".command.err").read_text()
    assert (
        "MD5 differs from NCBI's" in (task["DOWNLOAD_SRA", "bad_md5"] / ".command.err").read_text()
    )
    bucket = f"SRR0000011: NCBI's locator failed; fetching {base}/sra/SRR0000011/SRR0000011"
    assert bucket in (task["DOWNLOAD_SRA", "locator_down_sra"] / ".command.err").read_text()
    assert (
        "SRR0000005: reads per spot are not this PE sample's 2"
        in (task["DOWNLOAD_SRA", "wrong_layout"] / ".command.err").read_text()
    )
    # A fallback leaves nothing of its run or sample in its SRA task.
    for sample_id in fallbacks:
        leftovers = [
            path.name
            for path in task["DOWNLOAD_SRA", sample_id].iterdir()
            if path.name.endswith(".sra")
            or path.name.startswith(("sra-split.", "counts.tsv", f"{sample_id}."))
        ]
        assert not leftovers, (sample_id, leftovers)
    log = (folder / "nextflow.log").read_text()
    for sample_id, (run, _, reason) in fallbacks.items():
        assert f"{sample_id}: SRA run {run} unavailable ({reason})" in log, sample_id
    assert log.count("unavailable (") == len(fallbacks), log[-3000:]
    downloads = {
        line.split("\t")[0]: line.split("\t")[1:]
        for line in (folder / "published" / "downloads.tsv").read_text().splitlines()
    }
    assert downloads == {
        sample_id: [f"{sample_id}.read{mate}.fastq.gz" for mate in range(1, len(mates) + 1)]
        for sample_id, mates in expected.items()
    }, downloads
    for sample_id, mates in expected.items():
        source = "DOWNLOAD_SRA" if sample_id.endswith("_sra") else "DOWNLOAD_URLS"
        for mate, contents in enumerate(mates, 1):
            output = (task[source, sample_id] / f"{sample_id}.read{mate}.fastq.gz").read_bytes()
            if source == "DOWNLOAD_SRA":
                # Converted and compressed here: the decompressed bytes are ENA's.
                assert gzip.decompress(output) == contents, (sample_id, mate)
            else:
                # Fetched: the server's bytes, unchanged.
                assert output == contents, (sample_id, mate)
    for sample_id, run in (("singleton_sra", "SRR0000010"), ("aligned_sra", "SRR0000009")):
        errors = (task["DOWNLOAD_SRA", sample_id] / ".command.err").read_text()
        assert f"{run}: dropped 1 of 3 spots, missing a read" in errors, (sample_id, errors)
    split_errors = (task["DOWNLOAD_SRA", "split_half_sra"] / ".command.err").read_text()
    assert "sra-split: paired 3 split-spot mates in ERR0000012.sra" in split_errors, split_errors
    retry_calls = (
        (task["DOWNLOAD_SRA", "aligned_vfs_retry_sra"] / "fasterq-dump.args")
        .read_text()
        .splitlines()
    )
    assert len(retry_calls) == 3, retry_calls
    fallback_calls = (
        (task["DOWNLOAD_SRA", "aligned_vfs_fallback"] / "fasterq-dump.args")
        .read_text()
        .splitlines()
    )
    assert len(fallback_calls) == 3, fallback_calls
    # An aligned run: one fasterq-dump, with technical reads skipped (its default), ENA's read
    # names, and the task's CPUs; no fastq-dump, and no uncompressed FASTQ left.
    aligned_task = task["DOWNLOAD_SRA", "aligned_sra"]
    assert not (aligned_task / "fastq-dump.args").exists()
    (arguments,) = [
        json.loads(line) for line in (aligned_task / "fasterq-dump.args").read_text().splitlines()
    ]
    assert arguments[:3] == ["--split-spot", "-e", "1"], arguments
    assert ["--seq-defline", "@$ac.$si $sn/$ri", "--qual-defline", "+"] == arguments[-5:-1], (
        arguments
    )
    assert not list(aligned_task.glob("sra-split.*")), list(aligned_task.iterdir())
    sra_task = task["DOWNLOAD_SRA", "pe_sra"]
    assert not (sra_task / "fasterq-dump.args").exists()
    # Converted reads are compressed fast (level 4), one pigz thread per output.
    calls = [json.loads(line) for line in (sra_task / "pigz.args").read_text().splitlines()]
    assert calls == [["-p", "1", "-4"]] * 2, calls
    # One fastq-dump per slice of the spots (the task's 1 CPU in the test profile, so one), with
    # technical reads skipped and ENA's read names.
    (arguments,) = [
        json.loads(line) for line in (sra_task / "fastq-dump.args").read_text().splitlines()
    ]
    assert arguments[:6] == ["--skip-technical", "-N", "1", "-X", "3", "--split-spot"], arguments
    assert ["--defline-seq", "@$ac.$si $sn/$ri", "--defline-qual", "+"] == arguments[-5:-1], (
        arguments
    )
    published = sorted(path.name for path in (folder / "published").rglob("*.fastq.lines"))
    assert published == sorted(f"{sample_id}.fastq.lines" for sample_id in expected), published
    for sample_id in expected:
        (counts,) = (folder / "published").rglob(f"{sample_id}.fastq.lines")
        assert counts.read_text().strip() == str(lines.get(sample_id, 12)), (
            sample_id,
            counts.read_text(),
        )


def check_failure(work: Path, tools: Path, root: Path, base: str) -> None:
    """A sample that cannot be fetched on the last attempt is skipped, not stopping the run: a
    corrupt file (after its SRA run failed too) and an unreachable server, each with its reason
    and its log published. On -resume both are fetched again, while a sample that was fetched
    stays cached; one that is fetched then loses its stale failure files."""
    run = "SRR0000006"
    add_sra_run(root, base, run, [reads("z")], md5="0" * 32)
    (url,) = ena_urls(base, run, "SE")
    publish(root, base, url, b"\x1f\x8b\x08\x00truncated")
    unreachable = f"http://127.0.0.1:{closed_port()}/gone/unreachable_R1.fastq.gz"
    fine = f"{base}/elsewhere/fine_R1.fastq.gz"
    publish(root, base, fine, gzip.compress(ena_fastq("F", 1, reads("fine")).encode(), mtime=0))
    samples = [
        sample("broken", "SE", [url]),
        sample("unreachable", "SE", [unreachable]),
        sample("fine", "SE", [fine]),
    ]
    folder = work / "failure"
    published = folder / "published" / "output" / "Plant"
    # A short time limit, so url-fetch gives up on the unreachable server within a couple seconds.
    settings = "process { withName: 'DOWNLOAD_URLS' { time = '4s' } }\n"
    assert run_harness(folder, tools, base, samples, settings=settings) == 0, folder
    tasks = task_folders(folder)
    (sra_task,) = tasks["DOWNLOAD_SRA", "broken"]
    assert "MD5 differs from NCBI's" in (sra_task / ".command.err").read_text()
    # The first attempt and its two retries; the last records the reason and succeeds.
    for sample_id in ("broken", "unreachable"):
        assert len(tasks["DOWNLOAD_URLS", sample_id]) == 3, tasks
    reasons = {
        "broken": f"Download failed: read1: {url} is not a complete gzip file\n",
        "unreachable": f"Download failed: read1: {unreachable}: curl: (7) ",
    }

    def stale(sample_id: str) -> list[str]:
        """The sample's published failure reason and error log, those that exist."""
        return [
            name
            for name in (f"{sample_id}.failure-reason.txt", f"{sample_id}.download-errors.log")
            if (published / sample_id / name).exists()
        ]

    def stamp(sample_id: str) -> str | None:
        """The timestamp of the last run in which the sample's download failed, if any."""
        path = published / sample_id / f"{sample_id}.download-last-failure.txt"
        return path.read_text().strip() if path.exists() else None

    log = (folder / "nextflow.log").read_text()
    for sample_id, reason in reasons.items():
        text = (published / sample_id / f"{sample_id}.failure-reason.txt").read_text()
        assert text.startswith(reason) and text.count("\n") == 1, text
        errors = (published / sample_id / f"{sample_id}.download-errors.log").read_text()
        assert reason.strip() in errors, errors
        assert f"{sample_id}: skipped: {text.strip()}" in log, log[-3000:]
        assert not list((published / sample_id).glob("*.fastq*")), sample_id
        assert re.fullmatch(r"\d{4}-\d\d-\d\d_\d\d-\d\d-\d\d", stamp(sample_id) or ""), sample_id
    assert "url-fetch: " + unreachable + ": curl: (7)" in errors, errors
    downloads = (folder / "published" / "downloads.tsv").read_text()
    assert downloads == "fine\tfine.read1.fastq.gz\n", downloads
    assert not list((published / "fine").glob("*fail*")), list((published / "fine").iterdir())
    first_failure = stamp("broken")

    # Resumed with the corrupt file fixed: both skipped samples are fetched again, and the fine
    # one is not. unreachable's stamp is removed, as for a failure published before failures were
    # stamped: it is still fetched again, rather than its failure taken from the cache.
    publish(root, base, url, gzip.compress(ena_fastq(run, 1, reads("fixed")).encode(), mtime=0))
    (published / "unreachable" / "unreachable.download-last-failure.txt").unlink()
    assert run_harness(folder, tools, base, samples, resume=True) == 0, folder
    with (folder / "trace-resume.tsv").open() as stream:
        statuses = {row["name"]: row["status"] for row in csv.DictReader(stream, delimiter="\t")}
    assert statuses["DOWNLOAD:DOWNLOAD_URLS (fine)"] == "CACHED", statuses
    assert statuses["DOWNLOAD:DOWNLOAD_SRA (broken)"] == "CACHED", statuses
    assert statuses["DOWNLOAD:DOWNLOAD_URLS (broken)"] == "COMPLETED", statuses
    assert statuses["DOWNLOAD:DOWNLOAD_URLS (unreachable)"] == "COMPLETED", statuses
    # The fetched sample loses its stale failure files but keeps its stamp; the one that failed
    # again is stamped with this run.
    assert not stale("broken") and stamp("broken") == first_failure, list(
        (published / "broken").iterdir()
    )
    assert (published / "unreachable" / "unreachable.failure-reason.txt").exists()
    second_failure = stamp("unreachable")
    assert second_failure not in (None, first_failure), second_failure
    downloads = (folder / "published" / "downloads.tsv").read_text()
    assert downloads == "broken\tbroken.read1.fastq.gz\nfine\tfine.read1.fastq.gz\n", downloads
    fetched_task = trace_hashes(folder, "trace-resume.tsv")["DOWNLOAD:DOWNLOAD_URLS (broken)"]

    # Resumed again: the sample fetched after failing stays fetched, from the run that fetched
    # it, rather than its first run's failure; the one that failed twice is fetched again.
    assert run_harness(folder, tools, base, samples, resume=True, resume_suffix="-resume2") == 0
    with (folder / "trace-resume2.tsv").open() as stream:
        rows = {row["name"]: row for row in csv.DictReader(stream, delimiter="\t")}
    broken = rows["DOWNLOAD:DOWNLOAD_URLS (broken)"]
    assert broken["status"] == "CACHED" and broken["hash"] == fetched_task, (broken, fetched_task)
    assert rows["DOWNLOAD:DOWNLOAD_URLS (unreachable)"]["status"] == "COMPLETED", rows
    assert not stale("broken") and stamp("broken") == first_failure, list(
        (published / "broken").iterdir()
    )
    assert "broken: skipped" not in (folder / "nextflow-resume2.log").read_text()
    assert stamp("unreachable") not in (None, first_failure, second_failure), stamp("unreachable")
    downloads = (folder / "published" / "downloads.tsv").read_text()
    assert downloads == "broken\tbroken.read1.fastq.gz\nfine\tfine.read1.fastq.gz\n", downloads


def check_crash(work: Path, tools: Path, root: Path, base: str) -> None:
    """A conversion that fails for another reason than the run stops the run, with no fallback."""
    run = "SRR0000008"
    add_sra_run(root, base, run, [reads("c")], crash=True)
    (url,) = ena_urls(base, run, "SE")
    publish(root, base, url, gzip.compress(ena_fastq(run, 1, reads("c")).encode(), mtime=0))
    folder = work / "crash"
    assert run_harness(folder, tools, base, [sample("crash", "SE", [url])]) != 0, folder
    tasks = task_folders(folder)
    assert sorted(tasks) == [("DOWNLOAD_SRA", "crash")], tasks
    errors = failed_task_errors(folder / "work")
    assert "fastq-dump stand-in: crashed" in errors, errors[-3000:]
    assert "sra-split failed" in errors, errors[-3000:]


def check_fetch_scripts(work: Path, tools: Path, root: Path, base: str) -> None:
    """sra-fetch scopes JSON parsing to the sra file object; url-fetch recovers from range errors
    and clamps retry sleeps to its time budget."""
    folder = work / "scripts"
    folder.mkdir()
    env = {**os.environ, "PATH": f"{ROOT / 'workflows/bin'}:{tools}:{os.environ['PATH']}"}

    # 1. sra-fetch must not bleed md5/link from a subsequent non-sra file object.
    bleed_run = "SRR0000091"
    other_url = f"{base}/other/not-sra.fastq"
    publish(root, base, other_url, b"not-sra\n")
    bleed_json = {
        "version": "2",
        "result": [
            {
                "bundle": bleed_run,
                "status": 200,
                "files": [
                    {"accession": bleed_run, "type": "sra", "name": bleed_run, "locations": []},
                    {
                        "accession": bleed_run,
                        "type": "fastq",
                        "md5": hashlib.md5(b"not-sra\n").hexdigest(),
                        "locations": [{"link": other_url}],
                    },
                ],
            }
        ],
    }
    publish(root, base, f"{base}/sdl/{bleed_run}", json.dumps(bleed_json).encode())
    bleed = subprocess.run(
        ["sra-fetch", f"{base}/sdl/", bleed_run],
        cwd=folder,
        env=env,
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert bleed.returncode == 2 and "gave no MD5 or link" in bleed.stdout, bleed

    # 2. sra-fetch finds md5/link even when md5 precedes "type": "sra" in the sra file object.
    reordered_run = "SRR0000092"
    reordered_bytes = b"reordered-sra-payload"
    reordered_link = f"{base}/sra/{reordered_run}/{reordered_run}"
    publish(root, base, reordered_link, reordered_bytes)
    reordered_json = {
        "version": "2",
        "result": [
            {
                "bundle": reordered_run,
                "status": 200,
                "files": [
                    {
                        "md5": hashlib.md5(reordered_bytes).hexdigest(),
                        "locations": [{"link": reordered_link}],
                        "type": "sra",
                    }
                ],
            }
        ],
    }
    publish(root, base, f"{base}/sdl/{reordered_run}", json.dumps(reordered_json).encode())
    reordered = subprocess.run(
        ["sra-fetch", f"{base}/sdl/", reordered_run],
        cwd=folder,
        env=env,
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert reordered.returncode == 0, reordered
    assert (folder / f"{reordered_run}.sra").read_bytes() == reordered_bytes

    # 3. url-fetch discards a partial file when the server cannot resume (curl exit 33) and retries
    # cleanly from byte 0.
    range_url = f"{base}/range/payload.bin"
    publish(root, base, range_url, b"hello-world")
    partial = folder / "partial.bin"
    partial.write_bytes(b"stale-partial-data")
    range_res = subprocess.run(
        ["url-fetch", str(partial), "10", "1", range_url],
        cwd=folder,
        env=env,
        capture_output=True,
        text=True,
        timeout=15,
        check=False,
    )
    assert range_res.returncode == 0, range_res
    assert partial.read_bytes() == b"hello-world"


if __name__ == "__main__":
    try:
        main()
    except subprocess.TimeoutExpired as error:
        raise SystemExit(f"timed out: {error}") from error
