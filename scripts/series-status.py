#!/usr/bin/env python3
"""Show or watch the status of a series submitted with scripts/submit-series.sh.

Usage: series-status.py [ARGS] TARGET

TARGET is a series TSV (workflow<TAB>sample_sheet), a manifest written by submit-series.sh
(LOG_DIR/series-GROUP.tsv), or a serial group name (looked up in LOG_DIR/series-GROUP.tsv).

Combines one squeue call, chunk progress (WORKSPACE/RUN_NAME/chunks/), completed sample outputs
(PERSIST_DIR/RUN_NAME/ or WORKSPACE/RUN_NAME/), scratch quota (lfs quota), and manager logs
(LOG_DIR/) into a single summary without fetching remote sample sheets.
"""

from __future__ import annotations

import argparse
import dataclasses
import gzip
import importlib.util
import json
import os
import re
import subprocess
import sys
import time
from collections import Counter
from datetime import datetime
from pathlib import Path
from typing import Protocol, cast

SCRIPT_DIR = Path(__file__).resolve().parent
MANIFEST_MARKER = "# genesis-series-manifest"
PART_PATTERN = re.compile(r"^part-([0-9]+)$")
GENERATION_PATTERN = re.compile(r"^g([0-9]+)$")
SUBMITTED_PROCESS_RE = re.compile(
    r"^\[[0-9a-f]{2}/[0-9a-f]{6}\]\s+(Submitted|Cached)\s+process\s+>\s+([^\s(]+)"
)
WORKER_CHUNK_RE = re.compile(r"^(?:Worker\s+\d+:\s+chunk|Chunk)\s+(part-\d+),")
REFS_WAIT_RE = re.compile(
    r"^(?:Worker\s+\d+\s+waits for worker\s+(\d+)\s+to build or check|"
    r"Waiting for\s+(\S+)\s+to finish building or checking references)"
)
REFS_BUILD_RE = re.compile(r"^Worker\s+\d+\s+builds or checks the references")
SCRATCH_WAIT_RE = re.compile(r"^Scratch is\s+(\d+)%\s+full")
ERROR_LINE_RE = re.compile(r"^(?:ERROR\s*~\s*)(.+)$")
WORK_DIR_LINE_RE = re.compile(r"^\s+(/\S+/work/([0-9a-f]{2}/[0-9a-f]{6,}))\s*$")
BANNER_RE = re.compile(
    r"PIPELINE (SUCCEEDED|FAILED).*?\n(?:.*?\n){0,6}?\s+output:\s+(\S+)", re.DOTALL
)
ACTIVE_STATES = {"RUNNING", "COMPLETING", "CONFIGURING", "STAGE_OUT"}
MAX_LOG_READ_BYTES = 512 * 1024


class SplitSheetModule(Protocol):
    """Typed view of the helpers imported from scripts/split-sheet.py."""

    def read_plan(self, path: Path) -> dict[str, str]: ...
    def output_roots(self, output_dir: Path | None) -> list[Path]: ...
    def completed_row_indices(
        self,
        header: list[str],
        rows: list[list[str]],
        output_dir: Path | None,
        workflow: str | None,
        *,
        keep_needed_controls: bool = True,
    ) -> set[int]: ...
    def is_complete_output(
        self,
        entity_dir: Path,
        entity_id: str,
        workflow: str | None,
        *,
        is_control: bool,
    ) -> bool: ...


def load_split_sheet() -> SplitSheetModule:
    """Import scripts/split-sheet.py so output completion rules stay in one place."""
    path = SCRIPT_DIR / "split-sheet.py"
    spec = importlib.util.spec_from_file_location("genesis_split_sheet", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return cast("SplitSheetModule", module)


SPLIT_SHEET = load_split_sheet()


@dataclasses.dataclass(frozen=True)
class SeriesEntry:
    workflow: str
    sheet: str
    run_name: str
    job_name: str


@dataclasses.dataclass(frozen=True)
class SeriesSpec:
    group: str
    entries: list[SeriesEntry]
    workspace: Path
    persist_dir: Path | None
    log_dir: Path
    source: str


@dataclasses.dataclass(frozen=True)
class SlurmJob:
    job_id: str
    name: str
    comment: str
    state: str
    elapsed: str
    time_limit: str
    nodelist: str
    reason: str
    dependency: str

    @property
    def is_active(self) -> bool:
        return self.state in ACTIVE_STATES


@dataclasses.dataclass(frozen=True)
class ChunkStatus:
    name: str
    state: str  # done, failed, running, orphaned, waiting
    owner: int | None
    exit_code: str | None
    samples_done: int | None
    samples_total: int | None


@dataclasses.dataclass(frozen=True)
class ActiveWorker:
    job_id: str
    run_name: str
    worker: int | None
    nodelist: str
    elapsed: str
    time_limit: str
    chunk: str | None
    activity: str
    log_age_seconds: int | None
    log_path: Path | None


@dataclasses.dataclass(frozen=True)
class FailureDigest:
    run_name: str
    target: str  # chunk name, "references", or "run"
    exit_code: str | None
    summary: str | None
    work_hash: str | None
    log_path: Path | None


@dataclasses.dataclass(frozen=True)
class RunStatus:
    entry: SeriesEntry
    state: str
    is_chunked: bool
    chunks: list[ChunkStatus]
    references_state: str | None
    samples_done: int | None
    samples_total: int | None
    running_jobs: list[SlurmJob]
    pending_jobs: list[SlurmJob]
    active_workers: list[ActiveWorker]
    failures: list[FailureDigest]


@dataclasses.dataclass(frozen=True)
class ScratchQuota:
    space_percent: int | None
    inode_percent: int | None


@dataclasses.dataclass(frozen=True)
class SeriesSnapshot:
    group: str
    timestamp: str
    squeue_ok: bool
    scratch: ScratchQuota | None
    runs: list[RunStatus]
    extra_jobs: list[SlurmJob]


def run_helper(name: str, *args: str) -> str:
    """Run a helper script in scripts/ and return stripped stdout, or '' on failure."""
    try:
        result = subprocess.run(
            [str(SCRIPT_DIR / name), *args],
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
        )
    except OSError, subprocess.SubprocessError:
        return ""
    return result.stdout.strip() if result.returncode == 0 else ""


def derive_names(sheet: str, base_dir: Path) -> tuple[str, str]:
    """Derive (run_name, job_name) matching scripts/run-pipeline.sh and submit-pipeline.sh."""
    is_url = sheet.startswith(("http://", "https://"))
    if is_url:
        folder = sheet
    else:
        path = Path(sheet)
        folder = str(path if path.is_absolute() else base_dir / path)
    base = os.path.basename(sheet).removesuffix(".gz").removesuffix(".tsv")
    parent = os.path.basename(os.path.dirname(folder))
    return f"{parent}/{base}", f"genesis-{parent}-{base}"


def parse_manifest(path: Path) -> tuple[dict[str, str], list[SeriesEntry]]:
    """Parse a manifest written by scripts/submit-series.sh."""
    meta: dict[str, str] = {}
    entries: list[SeriesEntry] = []
    for raw_line in path.read_text().splitlines():
        line = raw_line.rstrip("\r")
        if not line.strip():
            continue
        if line.startswith("#"):
            body = line.lstrip("#").strip()
            key, sep, value = body.partition("\t")
            if sep:
                meta[key.strip()] = value.strip()
            continue
        fields = line.split("\t")
        if fields[:2] == ["workflow", "sample_sheet"]:
            continue
        if len(fields) >= 4:
            entries.append(SeriesEntry(fields[0], fields[1], fields[2], fields[3]))
        elif len(fields) == 2:
            run_name, job_name = derive_names(fields[1], path.parent)
            entries.append(SeriesEntry(fields[0], fields[1], run_name, job_name))
    return meta, entries


def parse_series_tsv(path: Path) -> list[SeriesEntry]:
    """Parse a user series TSV (workflow<TAB>sample_sheet), matching submit-series.sh."""
    entries: list[SeriesEntry] = []
    cwd = Path.cwd()
    for raw_line in path.read_text().splitlines():
        line = raw_line.rstrip("\r")
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) != 2 or not fields[0] or not fields[1]:
            raise ValueError(f"{path}: expected workflow<TAB>sample_sheet, got: {line}")
        workflow, sheet = fields
        if workflow == "workflow" and sheet == "sample_sheet":
            continue
        run_name, job_name = derive_names(sheet, cwd)
        entries.append(SeriesEntry(workflow, sheet, run_name, job_name))
    if not entries:
        raise ValueError(f"No runs in {path}")
    return entries


def load_series_spec(args: argparse.Namespace) -> SeriesSpec:
    """Resolve TARGET (TSV, manifest, or group name) and directories."""
    default_log_dir = (
        Path(args.log_dir).expanduser() if args.log_dir else Path.home() / "logs/genesis"
    )
    target_path = Path(args.target)
    meta: dict[str, str] = {}
    entries: list[SeriesEntry]
    source: str
    group: str

    if target_path.is_file():
        first_line = ""
        with target_path.open() as handle:
            first_line = handle.readline().strip()
        if first_line.startswith(MANIFEST_MARKER):
            meta, entries = parse_manifest(target_path)
            if not entries:
                raise ValueError(f"No runs recorded in manifest {target_path}")
            group = args.serial or meta.get("group") or target_path.stem.removeprefix("series-")
            source = str(target_path)
        else:
            entries = parse_series_tsv(target_path)
            group = args.serial or target_path.stem
            source = str(target_path)
            # Inherit recorded workspace/persist_dir/log_dir if a matching manifest exists.
            manifest_path = default_log_dir / f"series-{group}.tsv"
            if manifest_path.is_file():
                meta, _ = parse_manifest(manifest_path)
    else:
        group = args.serial or args.target.removeprefix("genesis-serial-")
        manifest_path = default_log_dir / f"series-{group}.tsv"
        if not manifest_path.is_file():
            raise FileNotFoundError(
                f"Series target not found: {args.target!r} (checked file and {manifest_path}). "
                f"Pass the series .tsv file, or -L/--log-dir if logs live elsewhere."
            )
        meta, entries = parse_manifest(manifest_path)
        if not entries:
            raise ValueError(f"No runs recorded in manifest {manifest_path}")
        source = str(manifest_path)

    log_dir_str = args.log_dir or meta.get("log_dir") or str(default_log_dir)
    log_dir = Path(log_dir_str).expanduser()

    workspace_str = (
        args.workspace or meta.get("workspace") or run_helper("get-default-workspace.sh")
    )
    if not workspace_str:
        workspace_str = str(Path.cwd() / "workspace")
    workspace = Path(workspace_str).expanduser()

    persist_str = args.persist_dir if args.persist_dir is not None else meta.get("persist_dir", "")
    if args.persist_dir is None and not meta.get("persist_dir"):
        profile = args.profile or run_helper("get-default-profile.sh")
        if profile:
            persist_str = run_helper("get-default-persist-dir.sh", profile)
    persist_dir = Path(persist_str).expanduser() if persist_str else None

    return SeriesSpec(
        group=group,
        entries=entries,
        workspace=workspace,
        persist_dir=persist_dir,
        log_dir=log_dir,
        source=source,
    )


def query_squeue() -> tuple[bool, list[SlurmJob]]:
    """Return (squeue_ok, jobs) from one squeue call."""
    try:
        result = subprocess.run(
            ["squeue", "--me", "-h", "-o", "%i|%j|%k|%T|%M|%l|%N|%r|%E"],
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
        )
    except OSError, subprocess.SubprocessError:
        return False, []
    if result.returncode != 0:
        return False, []
    jobs: list[SlurmJob] = []
    for line in result.stdout.splitlines():
        if not line.strip():
            continue
        parts = line.split("|", 8)
        if len(parts) < 9:
            parts.extend([""] * (9 - len(parts)))
        jobs.append(
            SlurmJob(
                job_id=parts[0].strip(),
                name=parts[1].strip(),
                comment=parts[2].strip(),
                state=parts[3].strip(),
                elapsed=parts[4].strip(),
                time_limit=parts[5].strip(),
                nodelist=parts[6].strip(),
                reason=parts[7].strip(),
                dependency=parts[8].strip(),
            )
        )
    return True, jobs


def query_scratch_quota(workspace: Path) -> ScratchQuota | None:
    """Query Lustre block and inode usage % via lfs quota, matching run-pipeline.sh."""
    user = os.environ.get("USER") or ""
    if not user or not workspace.exists():
        return None
    try:
        result = subprocess.run(
            ["lfs", "quota", "-q", "-u", user, str(workspace)],
            capture_output=True,
            text=True,
            timeout=5,
            check=False,
        )
    except OSError, subprocess.SubprocessError:
        return None
    if result.returncode != 0:
        return None
    numbers: list[int] = []
    for line in result.stdout.splitlines():
        if line.startswith("uid "):
            continue
        for token in line.split():
            cleaned = token.rstrip("*")
            if cleaned.isdigit():
                numbers.append(int(cleaned))
    space_pct: int | None = None
    inode_pct: int | None = None
    if len(numbers) >= 3:
        quota = numbers[1] if numbers[1] > 0 else numbers[2]
        if quota > 0:
            space_pct = int(numbers[0] * 100 / quota)
    if len(numbers) >= 6:
        file_quota = numbers[4] if numbers[4] > 0 else numbers[5]
        if file_quota > 0:
            inode_pct = int(numbers[3] * 100 / file_quota)
    if space_pct is None and inode_pct is None:
        return None
    return ScratchQuota(space_percent=space_pct, inode_percent=inode_pct)


def newest_owner(claim_dir: Path) -> int | None:
    """Return the worker number owning claim_dir (newest gN symlink), or None."""
    if not claim_dir.is_dir():
        return None
    newest = 0
    newest_link: Path | None = None
    for entry in claim_dir.iterdir():
        if not entry.is_symlink():
            continue
        match = GENERATION_PATTERN.match(entry.name)
        if match:
            gen = int(match.group(1))
            if gen > newest:
                newest = gen
                newest_link = entry
    if newest_link is None:
        return None
    try:
        target = os.readlink(newest_link)
    except OSError:
        return None
    return int(target) if target.isdigit() else None


def read_local_tsv(path: Path) -> tuple[list[str], list[list[str]]] | None:
    """Read a local .tsv or .tsv.gz sample sheet without hitting the network."""
    try:
        raw = path.read_bytes()
        if path.name.endswith(".gz") or raw[:2] == b"\x1f\x8b":
            raw = gzip.decompress(raw)
        lines = raw.decode().splitlines()
    except OSError, gzip.BadGzipFile, UnicodeDecodeError:
        return None
    while lines and not lines[-1].strip():
        lines.pop()
    if not lines:
        return None
    header = lines[0].split("\t")
    rows = [line.split("\t") for line in lines[1:] if line.strip()]
    return header, rows


def read_tail_text(path: Path, max_bytes: int = MAX_LOG_READ_BYTES) -> str:
    """Read up to the last max_bytes of a UTF-8 log file."""
    try:
        size = path.stat().st_size
        with path.open("rb") as handle:
            if size > max_bytes:
                handle.seek(size - max_bytes)
            data = handle.read()
        return data.decode("utf-8", errors="replace")
    except OSError:
        return ""


def find_log_for_job(log_dir: Path, comment: str, job_id: str) -> Path | None:
    """Locate the manager log file for a Slurm job."""
    if not comment or not log_dir.is_dir():
        return None
    exact = log_dir / f"{comment}-{job_id}.out"
    if exact.is_file():
        return exact
    return None


def find_latest_log(log_dir: Path, prefix: str, *, exclude_workers: bool = False) -> Path | None:
    """Find the most recently modified log for prefix (anchored to a numeric job ID)."""
    if not log_dir.is_dir():
        return None
    candidates: list[tuple[float, Path]] = []
    if exclude_workers:
        name_re = re.compile(rf"^{re.escape(prefix)}-[0-9]+\.out$")
    else:
        name_re = re.compile(rf"^{re.escape(prefix)}(?:-w[0-9]+)?-[0-9]+\.out$")
    for path in log_dir.glob(f"{prefix}-*.out"):
        if not path.is_file() or not name_re.match(path.name):
            continue
        try:
            candidates.append((path.stat().st_mtime, path))
        except OSError:
            continue
    if not candidates:
        return None
    candidates.sort(key=lambda item: item[0], reverse=True)
    return candidates[0][1]


def parse_active_log(
    log_path: Path | None, *, is_worker: bool
) -> tuple[str | None, str, int | None]:
    """Extract (current_chunk, activity_summary, log_age_seconds) from a running job's log."""
    if log_path is None or not log_path.is_file():
        return None, "no log yet", None
    try:
        age = max(0, int(time.time() - log_path.stat().st_mtime))
    except OSError:
        age = None
    text = read_tail_text(log_path)
    lines = text.splitlines()
    chunk: str | None = None
    start_idx = 0
    for idx, line in enumerate(lines):
        match = WORKER_CHUNK_RE.match(line)
        if match:
            chunk = match.group(1)
            start_idx = idx
    section = lines[start_idx:]

    submitted: Counter[str] = Counter()
    cached: Counter[str] = Counter()
    recent_order: list[str] = []
    special_status: str | None = None
    chunk_finished = False

    for line in section:
        proc_match = SUBMITTED_PROCESS_RE.match(line)
        if proc_match:
            kind = proc_match.group(1)
            proc = proc_match.group(2).split(":")[-1]
            if kind == "Submitted":
                submitted[proc] += 1
            else:
                cached[proc] += 1
            if proc in recent_order:
                recent_order.remove(proc)
            recent_order.append(proc)
            special_status = None
            chunk_finished = False
            continue
        if "PIPELINE SUCCEEDED" in line:
            chunk_finished = True
            continue
        wait_match = REFS_WAIT_RE.match(line)
        if wait_match and (chunk is None or chunk_finished):
            holder = wait_match.group(1) or wait_match.group(2)
            label = f"worker {holder}" if wait_match.group(1) else holder
            special_status = f"waiting on references ({label})"
            continue
        if chunk is None and REFS_BUILD_RE.match(line):
            special_status = "building references"
            continue
        scratch_match = SCRATCH_WAIT_RE.match(line)
        if scratch_match:
            if chunk_finished:
                chunk = None
                recent_order.clear()
                submitted.clear()
                cached.clear()
            special_status = f"waiting on scratch ({scratch_match.group(1)}% full)"

    if special_status and not recent_order:
        return chunk, special_status, age
    if recent_order:
        top = recent_order[-3:]
        parts = []
        for proc in top:
            total = submitted[proc] + cached[proc]
            if cached[proc] > 0 and submitted[proc] > 0:
                parts.append(f"{proc} {total} ({cached[proc]}c)")
            elif cached[proc] > 0:
                parts.append(f"{proc} {cached[proc]}c")
            else:
                parts.append(f"{proc} {submitted[proc]}")
        summary = "submitted: " + ", ".join(parts)
        if special_status:
            summary = f"{special_status}; {summary}"
        return chunk, summary, age
    return chunk, "starting", age


def extract_failure_from_log(log_path: Path) -> tuple[str | None, str | None]:
    """Extract (error_summary, short_work_hash) from a manager log."""
    text = read_tail_text(log_path)
    lines = text.splitlines()
    error_summary: str | None = None
    work_hash: str | None = None
    for line in lines:
        err_match = ERROR_LINE_RE.match(line)
        if err_match:
            error_summary = err_match.group(1).strip()
        work_match = WORK_DIR_LINE_RE.match(line)
        if work_match:
            parts = work_match.group(2).split("/")
            work_hash = f"{parts[0]}/{parts[1][:6]}"
    return error_summary, work_hash


def find_failure_log(
    log_dir: Path, label: str, target: str, *, is_worker_run: bool
) -> tuple[Path | None, str | None, str | None]:
    """Find the newest log documenting a chunk, references, or single-run failure."""
    if not log_dir.is_dir():
        return None, None, None
    if is_worker_run:
        name_re = re.compile(rf"^{re.escape(label)}(?:-w[0-9]+)?-[0-9]+\.out$")
    else:
        name_re = re.compile(rf"^{re.escape(label)}-[0-9]+\.out$")
    candidates: list[tuple[float, Path]] = []
    for path in log_dir.glob(f"{label}-*.out"):
        if not path.is_file() or not name_re.match(path.name):
            continue
        try:
            candidates.append((path.stat().st_mtime, path))
        except OSError:
            continue
    candidates.sort(key=lambda item: item[0], reverse=True)

    needle = (
        f"Chunk {target} failed"
        if target.startswith("part-")
        else "The references run failed"
        if target == "references"
        else None
    )
    fallback: Path | None = None
    for _, path in candidates:
        text = read_tail_text(path)
        if needle is None:
            if "PIPELINE FAILED" in text or "ERROR ~" in text:
                summary, work_hash = extract_failure_from_log(path)
                return path, summary, work_hash
            if fallback is None:
                fallback = path
        elif needle in text or (
            target.startswith("part-") and f"Chunk {target} did not finish" in text
        ):
            summary, work_hash = extract_failure_from_log(path)
            return path, summary, work_hash
        elif (
            target.startswith("part-")
            and (f"chunk {target}," in text or f"Chunk {target}," in text)
            and fallback is None
        ):
            fallback = path
    if fallback is not None:
        summary, work_hash = extract_failure_from_log(fallback)
        return fallback, summary, work_hash
    return None, None, None


def match_run_jobs(
    jobs: list[SlurmJob], label: str
) -> tuple[list[SlurmJob], list[SlurmJob], dict[int, list[SlurmJob]], set[str]]:
    """Match Slurm jobs belonging to label (exact or label-wKK)."""
    running: list[SlurmJob] = []
    pending: list[SlurmJob] = []
    by_worker: dict[int, list[SlurmJob]] = {}
    matched_ids: set[str] = set()
    worker_prefix = f"{label}-w"
    for job in jobs:
        worker: int | None = None
        if job.comment == label:
            matched_ids.add(job.job_id)
        elif job.comment.startswith(worker_prefix):
            suffix = job.comment[len(worker_prefix) :]
            if suffix.isdigit():
                worker = int(suffix)
                matched_ids.add(job.job_id)
            else:
                continue
        else:
            continue
        if job.is_active:
            running.append(job)
        elif job.state == "PENDING":
            pending.append(job)
        if worker is not None:
            by_worker.setdefault(worker, []).append(job)
    return running, pending, by_worker, matched_ids


def count_completed_in_roots(roots: list[Path], workflow: str) -> int:
    """Count completed output entity directories when the sample sheet is not locally available."""
    seen: set[tuple[str, str]] = set()
    for root in roots:
        if not root.is_dir():
            continue
        for species_dir in root.iterdir():
            if not species_dir.is_dir():
                continue
            for entity_dir in species_dir.iterdir():
                if not entity_dir.is_dir():
                    continue
                key = (species_dir.name, entity_dir.name)
                if key in seen:
                    continue
                if SPLIT_SHEET.is_complete_output(
                    entity_dir, entity_dir.name, workflow, is_control=False
                ) or (
                    workflow == "dap-seq"
                    and SPLIT_SHEET.is_complete_output(
                        entity_dir, entity_dir.name, workflow, is_control=True
                    )
                ):
                    seen.add(key)
    return len(seen)


def inspect_chunked_run(
    entry: SeriesEntry,
    chunks_dir: Path,
    publish_base: Path,
    log_dir: Path,
    all_jobs: list[SlurmJob],
    *,
    squeue_ok: bool,
    count_samples: bool,
) -> tuple[RunStatus, set[str]]:
    """Inspect a run that has chunks/plan.tsv."""
    plan = SPLIT_SHEET.read_plan(chunks_dir / "plan.tsv")
    label_path = chunks_dir / "worker-label"
    label = label_path.read_text().strip() if label_path.is_file() else entry.job_name
    running, pending, by_worker, matched_ids = match_run_jobs(all_jobs, label)
    if label != entry.job_name:
        r2, p2, bw2, m2 = match_run_jobs(all_jobs, entry.job_name)
        running.extend(j for j in r2 if j.job_id not in matched_ids)
        pending.extend(j for j in p2 if j.job_id not in matched_ids)
        for worker_num, wjobs in bw2.items():
            by_worker.setdefault(worker_num, []).extend(wjobs)
        matched_ids |= m2

    active_worker_nums = {
        worker_num for worker_num, wjobs in by_worker.items() if any(j.is_active for j in wjobs)
    }

    # Build live worker rows first so sequential chunk runs (no .claim dirs) know active chunk.
    active_workers: list[ActiveWorker] = []
    sequential_active_chunks: set[str] = set()
    for job in sorted(running, key=lambda j: j.comment):
        worker_num: int | None = None
        if job.comment.startswith(f"{label}-w"):
            suffix = job.comment[len(f"{label}-w") :]
            if suffix.isdigit():
                worker_num = int(suffix)
        log_path = find_log_for_job(log_dir, job.comment, job.job_id)
        log_chunk, activity, age = parse_active_log(log_path, is_worker=worker_num is not None)
        if log_chunk is not None and worker_num is None:
            sequential_active_chunks.add(log_chunk)
        active_workers.append(
            ActiveWorker(
                job_id=job.job_id,
                run_name=entry.run_name,
                worker=worker_num,
                nodelist=job.nodelist,
                elapsed=job.elapsed,
                time_limit=job.time_limit,
                chunk=log_chunk,
                activity=activity,
                log_age_seconds=age,
                log_path=log_path,
            )
        )

    failures: list[FailureDigest] = []
    if (chunks_dir / "references.done").exists():
        refs_state = "done"
    elif (chunks_dir / "references.failed").exists():
        code = (chunks_dir / "references.failed").read_text().strip() or None
        refs_state = f"failed (exit {code})" if code else "failed"
        log_path, summary, work_hash = find_failure_log(
            log_dir, label, "references", is_worker_run=True
        )
        failures.append(
            FailureDigest(entry.run_name, "references", code, summary, work_hash, log_path)
        )
    else:
        refs_owner = newest_owner(chunks_dir / "references.lock")
        if refs_owner is not None:
            refs_state = f"worker {refs_owner}"
        else:
            refs_state = "not started"

    chunk_statuses: list[ChunkStatus] = []
    part_paths = sorted(
        (p for p in chunks_dir.glob("part-*.tsv") if PART_PATTERN.match(p.stem)),
        key=lambda p: int(p.stem.split("-", 1)[1]),
    )
    chunks_rows_total = 0
    chunks_rows_done = 0
    all_sample_counts_known = count_samples

    for part_path in part_paths:
        name = part_path.stem
        owner = newest_owner(chunks_dir / f"{name}.claim")
        exit_code: str | None = None
        if (chunks_dir / f"{name}.done").exists():
            state = "done"
        elif (chunks_dir / f"{name}.failed").exists():
            state = "failed"
            exit_code = (chunks_dir / f"{name}.failed").read_text().strip() or None
            log_path, summary, work_hash = find_failure_log(
                log_dir, label, name, is_worker_run=True
            )
            failures.append(
                FailureDigest(entry.run_name, name, exit_code, summary, work_hash, log_path)
            )
        elif name in sequential_active_chunks:
            state = "running"
        elif owner is not None:
            if not squeue_ok:
                state = "claimed"
            else:
                state = "running" if owner in active_worker_nums else "orphaned"
        else:
            state = "waiting"

        part_done: int | None = None
        part_total: int | None = None
        if count_samples:
            parsed = read_local_tsv(part_path)
            if parsed is not None:
                header, rows = parsed
                part_total = len(rows)
                chunks_rows_total += part_total
                if state == "done":
                    part_done = part_total
                elif state == "waiting":
                    part_done = 0
                else:
                    completed_idx = SPLIT_SHEET.completed_row_indices(
                        header,
                        rows,
                        publish_base / name,
                        entry.workflow,
                        keep_needed_controls=False,
                    )
                    part_done = len(completed_idx)
                chunks_rows_done += part_done
            else:
                all_sample_counts_known = False

        chunk_statuses.append(
            ChunkStatus(
                name=name,
                state=state,
                owner=owner,
                exit_code=exit_code,
                samples_done=part_done,
                samples_total=part_total,
            )
        )

    # Backfill chunk name from claim state when worker log hasn't printed chunk line yet.
    resolved_workers: list[ActiveWorker] = []
    for worker in active_workers:
        if worker.chunk is None and worker.worker is not None:
            claimed = [
                c.name for c in chunk_statuses if c.state == "running" and c.owner == worker.worker
            ]
            if claimed:
                worker = dataclasses.replace(worker, chunk=claimed[0])
        resolved_workers.append(worker)
    active_workers = resolved_workers

    samples_done: int | None = None
    samples_total: int | None = None
    if all_sample_counts_known and part_paths:
        remaining_in_chunks = chunks_rows_total - chunks_rows_done
        if "total_samples" in plan and plan["total_samples"].isdigit():
            samples_total = int(plan["total_samples"])
            samples_done = max(0, samples_total - remaining_in_chunks)
        else:
            skipped = int(plan.get("skipped", "0"))
            plan_samples = int(plan.get("samples", str(chunks_rows_total)))
            done_part_rows = sum(c.samples_total or 0 for c in chunk_statuses if c.state == "done")
            all_done = all(c.state == "done" for c in chunk_statuses)
            if (
                all_done
                and skipped > 0
                and plan_samples == skipped
                and chunks_rows_total <= skipped
            ):
                samples_total = skipped
                samples_done = skipped
            elif skipped > 0 and done_part_rows > 0 and plan_samples < chunks_rows_total:
                # Legacy extended plan (before total_samples): skipped covers done_part_rows.
                samples_total = skipped + plan_samples
                samples_done = max(0, samples_total - remaining_in_chunks)
            else:
                samples_total = skipped + chunks_rows_total
                samples_done = skipped + chunks_rows_done

    done_chunks = sum(1 for c in chunk_statuses if c.state == "done")
    failed_chunks = sum(1 for c in chunk_statuses if c.state == "failed")
    total_chunks = len(chunk_statuses)
    has_failure = failed_chunks > 0 or refs_state.startswith("failed")

    if (
        total_chunks > 0
        and done_chunks == total_chunks
        and not running
        and not pending
        and not has_failure
    ):
        run_state = "DONE"
    elif running:
        run_state = "RUNNING*" if has_failure else "RUNNING"
    elif has_failure and not pending:
        run_state = "FAILED"
    elif pending:
        run_state = "PENDING*" if has_failure else "PENDING"
    elif not squeue_ok and any(c.state == "claimed" for c in chunk_statuses):
        run_state = "UNKNOWN"
    elif done_chunks > 0 or any(c.state == "orphaned" for c in chunk_statuses):
        run_state = "PARTIAL"
    else:
        run_state = "NOT STARTED"

    return (
        RunStatus(
            entry=entry,
            state=run_state,
            is_chunked=True,
            chunks=chunk_statuses,
            references_state=refs_state,
            samples_done=samples_done,
            samples_total=samples_total,
            running_jobs=running,
            pending_jobs=pending,
            active_workers=active_workers,
            failures=failures,
        ),
        matched_ids,
    )


def find_single_run_sheet(entry: SeriesEntry, publish_base: Path) -> Path | None:
    """Locate a local sheet file or saved trace samplesheet for an unchunked run."""
    if not entry.sheet.startswith(("http://", "https://")):
        candidate = Path(entry.sheet)
        if candidate.is_file():
            return candidate
    trace_dir = publish_base / "trace"
    if trace_dir.is_dir():
        saved = sorted(trace_dir.glob("samplesheet_*.tsv"))
        if saved:
            return saved[-1]
    return None


def inspect_single_run(
    entry: SeriesEntry,
    publish_base: Path,
    log_dir: Path,
    all_jobs: list[SlurmJob],
    *,
    squeue_ok: bool,
    count_samples: bool,
) -> tuple[RunStatus, set[str]]:
    """Inspect a single-chunk / unchunked run (or chunked run whose scratch chunks/ was purged)."""
    running, pending, _, matched_ids = match_run_jobs(all_jobs, entry.job_name)
    samples_done: int | None = None
    samples_total: int | None = None
    if count_samples:
        sheet_path = find_single_run_sheet(entry, publish_base)
        if sheet_path is not None:
            parsed = read_local_tsv(sheet_path)
            if parsed is not None:
                header, rows = parsed
                samples_total = len(rows)
                completed_idx = SPLIT_SHEET.completed_row_indices(
                    header,
                    rows,
                    publish_base,
                    entry.workflow,
                    keep_needed_controls=False,
                )
                samples_done = len(completed_idx)
        else:
            roots = SPLIT_SHEET.output_roots(publish_base)
            if roots:
                found = count_completed_in_roots(roots, entry.workflow)
                if found > 0:
                    samples_done = found

    active_workers: list[ActiveWorker] = []
    for job in sorted(running, key=lambda j: j.job_id):
        log_path = find_log_for_job(log_dir, job.comment, job.job_id)
        _, activity, age = parse_active_log(log_path, is_worker=False)
        active_workers.append(
            ActiveWorker(
                job_id=job.job_id,
                run_name=entry.run_name,
                worker=None,
                nodelist=job.nodelist,
                elapsed=job.elapsed,
                time_limit=job.time_limit,
                chunk=None,
                activity=activity,
                log_age_seconds=age,
                log_path=log_path,
            )
        )

    failures: list[FailureDigest] = []
    latest_log = find_latest_log(log_dir, entry.job_name, exclude_workers=True)
    log_succeeded = False
    log_failed = False
    if latest_log is not None:
        tail = read_tail_text(latest_log)
        # Ignore PIPELINE SUCCEEDED banners from the --references_only pre-step.
        main_banners = [
            (m.start(), m.group(1))
            for m in BANNER_RE.finditer(tail)
            if not m.group(2).endswith("/references/output")
        ]
        if main_banners:
            last_pos, last_kind = main_banners[-1]
            err_pos = tail.rfind("ERROR ~")
            if last_kind == "SUCCEEDED" and last_pos > err_pos:
                log_succeeded = True
            else:
                log_failed = True
        else:
            # Fallback for logs without an output: line (e.g. minimal test fixtures).
            succ_pos = tail.rfind("PIPELINE SUCCEEDED")
            fail_pos = max(tail.rfind("PIPELINE FAILED"), tail.rfind("ERROR ~"))
            if succ_pos > fail_pos and "/references/output" not in tail[succ_pos : succ_pos + 300]:
                log_succeeded = True
            elif fail_pos >= 0:
                log_failed = True

    has_resources = publish_base.is_dir() and (
        any(publish_base.glob("resources_*.tsv"))
        or any(publish_base.glob("part-*/resources_*.tsv"))
    )
    incomplete_samples = (
        samples_total is not None
        and samples_total > 0
        and samples_done is not None
        and samples_done < samples_total
    )

    if running:
        run_state = "RUNNING"
    elif pending:
        run_state = "PENDING"
    elif (samples_total is not None and samples_total > 0 and samples_done == samples_total) or (
        (log_succeeded or (has_resources and not log_failed)) and not incomplete_samples
    ):
        run_state = "DONE"
    elif log_failed:
        run_state = "FAILED"
        summary, work_hash = (
            extract_failure_from_log(latest_log) if latest_log is not None else (None, None)
        )
        failures.append(FailureDigest(entry.run_name, "run", None, summary, work_hash, latest_log))
    elif not squeue_ok and latest_log is not None:
        run_state = "UNKNOWN"
    elif samples_done is not None and samples_done > 0:
        run_state = "PARTIAL"
    else:
        run_state = "NOT STARTED"

    return (
        RunStatus(
            entry=entry,
            state=run_state,
            is_chunked=False,
            chunks=[],
            references_state=None,
            samples_done=samples_done,
            samples_total=samples_total,
            running_jobs=running,
            pending_jobs=pending,
            active_workers=active_workers,
            failures=failures,
        ),
        matched_ids,
    )


def collect_snapshot(spec: SeriesSpec, *, count_samples: bool) -> SeriesSnapshot:
    """Gather the current status of every run in spec."""
    squeue_ok, all_jobs = query_squeue()
    scratch = query_scratch_quota(spec.workspace)
    runs: list[RunStatus] = []
    matched_ids: set[str] = set()

    for entry in spec.entries:
        run_dir = spec.workspace / entry.run_name
        publish_base = (spec.persist_dir / entry.run_name) if spec.persist_dir else run_dir
        chunks_dir = run_dir / "chunks"
        if (chunks_dir / "plan.tsv").is_file():
            status, ids = inspect_chunked_run(
                entry,
                chunks_dir,
                publish_base,
                spec.log_dir,
                all_jobs,
                squeue_ok=squeue_ok,
                count_samples=count_samples,
            )
        else:
            status, ids = inspect_single_run(
                entry,
                publish_base,
                spec.log_dir,
                all_jobs,
                squeue_ok=squeue_ok,
                count_samples=count_samples,
            )
        runs.append(status)
        matched_ids |= ids

    serial_prefix = f"genesis-serial-{spec.group}"
    extra_jobs = [
        job
        for job in all_jobs
        if job.job_id not in matched_ids
        and (
            job.name == serial_prefix
            or (
                job.name.startswith(f"{serial_prefix}-w")
                and job.name[len(f"{serial_prefix}-w") :].isdigit()
            )
        )
    ]
    return SeriesSnapshot(
        group=spec.group,
        timestamp=datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S"),
        squeue_ok=squeue_ok,
        scratch=scratch,
        runs=runs,
        extra_jobs=extra_jobs,
    )


def short_time(value: str) -> str:
    """Compact Slurm time strings (e.g. 2-00:00:00 -> 48h, 12:00:00 -> 12h, 0:50:12 -> 50m)."""
    if not value or value in {"N/A", "UNLIMITED"}:
        return value
    days = 0
    rest = value
    if "-" in rest:
        day_str, rest = rest.split("-", 1)
        if day_str.isdigit():
            days = int(day_str)
    parts = rest.split(":")
    if not all(part.isdigit() for part in parts):
        return value
    nums = [int(p) for p in parts]
    if len(nums) == 3:
        hours, mins, secs = days * 24 + nums[0], nums[1], nums[2]
    elif len(nums) == 2:
        hours, mins, secs = days * 24, nums[0], nums[1]
    else:
        return value
    if mins == 0 and secs == 0 and hours > 0:
        return f"{hours}h"
    if hours > 0:
        return f"{hours}h{mins:02d}m"
    if mins > 0:
        return f"{mins}m"
    return f"{secs}s"


def format_age(seconds: int | None) -> str:
    if seconds is None:
        return "?"
    if seconds < 60:
        return f"{seconds}s"
    mins, secs = divmod(seconds, 60)
    if mins < 60:
        return f"{mins}m" if secs < 30 else f"{mins + 1}m"
    hours, mins = divmod(mins, 60)
    return f"{hours}h{mins:02d}m"


def short_reason(reason: str) -> str:
    cleaned = reason.strip("()")
    if cleaned == "Dependency":
        return "Dep"
    if cleaned == "Priority":
        return "Prio"
    if cleaned == "Resources":
        return "Res"
    return cleaned or "Pending"


def short_path(path: Path | None) -> str:
    if path is None:
        return "(log not found)"
    home = str(Path.home())
    text = str(path)
    if text.startswith(home + os.sep):
        return "~" + text[len(home) :]
    return text


def format_chunks_cell(run: RunStatus) -> str:
    if not run.is_chunked:
        return "1 job"
    total = len(run.chunks)
    done = sum(1 for c in run.chunks if c.state == "done")
    running = sum(1 for c in run.chunks if c.state == "running")
    failed = sum(1 for c in run.chunks if c.state == "failed")
    waiting = sum(1 for c in run.chunks if c.state in {"waiting", "orphaned"})
    if done == total and total > 0:
        return f"{done}/{total}"
    parts = [f"{running}r"] if running else []
    if failed:
        parts.append(f"{failed}f")
    if waiting:
        parts.append(f"{waiting}w")
    detail = f" ({' '.join(parts)})" if parts else ""
    return f"{done}/{total}{detail}"


def format_samples_cell(run: RunStatus) -> str:
    if run.samples_done is not None and run.samples_total is not None:
        return f"{run.samples_done}/{run.samples_total}"
    if run.samples_done is not None:
        return f"{run.samples_done}/?"
    if run.samples_total is not None:
        return f"0/{run.samples_total}"
    return "-"


def format_jobs_cell(run: RunStatus, *, squeue_ok: bool) -> str:
    if not squeue_ok:
        return "(no squeue)"
    items: list[str] = []
    for job in sorted(run.running_jobs, key=lambda j: j.job_id):
        items.append(f"{job.job_id} {short_time(job.elapsed)}")
    if run.pending_jobs:
        reasons = Counter(short_reason(j.reason) for j in run.pending_jobs)
        reason_str = "/".join(r for r, _ in reasons.most_common(2))
        if items:
            items.append(f"(+{len(run.pending_jobs)} pend: {reason_str})")
        elif len(run.pending_jobs) == 1:
            job = run.pending_jobs[0]
            items.append(f"{job.job_id} ({reason_str}, {short_time(job.time_limit)})")
        else:
            limit = short_time(run.pending_jobs[0].time_limit)
            items.append(f"{len(run.pending_jobs)} pend ({reason_str}, {limit})")
    return ", ".join(items) if items else "-"


def render_snapshot(snapshot: SeriesSnapshot) -> str:
    """Format a human-readable dashboard for the series."""
    active_nodes = sum(len(run.running_jobs) for run in snapshot.runs) + sum(
        1 for job in snapshot.extra_jobs if job.is_active
    )
    header_parts = [f"Series: {snapshot.group}", snapshot.timestamp]
    if snapshot.squeue_ok:
        header_parts.append(f"{active_nodes} node{'s' if active_nodes != 1 else ''} active")
    else:
        header_parts.append("squeue unavailable")
    if snapshot.scratch is not None:
        quota_bits = []
        if snapshot.scratch.space_percent is not None:
            quota_bits.append(f"{snapshot.scratch.space_percent}% space")
        if snapshot.scratch.inode_percent is not None:
            quota_bits.append(f"{snapshot.scratch.inode_percent}% inodes")
        if quota_bits:
            header_parts.append("Scratch: " + ", ".join(quota_bits))

    done_runs = sum(1 for r in snapshot.runs if r.state == "DONE")
    running_runs = sum(1 for r in snapshot.runs if r.state.startswith("RUNNING"))
    pending_runs = sum(1 for r in snapshot.runs if r.state.startswith("PENDING"))
    failed_runs = sum(1 for r in snapshot.runs if r.state == "FAILED")
    partial_runs = sum(1 for r in snapshot.runs if r.state == "PARTIAL")
    not_started_runs = sum(1 for r in snapshot.runs if r.state == "NOT STARTED")
    runs_with_failures = sum(1 for r in snapshot.runs if r.failures)

    summary_bits = [
        f"{done_runs} done",
        f"{running_runs} running",
        f"{pending_runs} pending",
    ]
    if failed_runs:
        summary_bits.append(f"{failed_runs} failed")
    if partial_runs:
        summary_bits.append(f"{partial_runs} partial")
    if not_started_runs:
        summary_bits.append(f"{not_started_runs} not started")
    if runs_with_failures and runs_with_failures > failed_runs:
        summary_bits.append(f"{runs_with_failures} with failures")

    lines = [
        "  |  ".join(header_parts),
        "Runs: " + ", ".join(summary_bits),
        "",
    ]

    rows: list[tuple[str, str, str, str, str, str, str]] = [
        ("#", "RUN", "WORKFLOW", "STATE", "CHUNKS", "SAMPLES", "JOBS / WAIT")
    ]
    for idx, run in enumerate(snapshot.runs, start=1):
        rows.append(
            (
                str(idx),
                run.entry.run_name,
                run.entry.workflow,
                run.state,
                format_chunks_cell(run),
                format_samples_cell(run),
                format_jobs_cell(run, squeue_ok=snapshot.squeue_ok),
            )
        )
    widths = [max(len(row[col]) for row in rows) for col in range(6)]
    for row in rows:
        lines.append(
            f"{row[0]:<{widths[0]}}  {row[1]:<{widths[1]}}  {row[2]:<{widths[2]}}  "
            f"{row[3]:<{widths[3]}}  {row[4]:<{widths[4]}}  {row[5]:<{widths[5]}}  {row[6]}"
        )

    workers = [w for run in snapshot.runs for w in run.active_workers]
    if workers:
        lines.extend(["", "Active workers:"])
        id_w = max(len(w.job_id) for w in workers)
        label_strs = [
            f"{w.run_name} w{w.worker:02d}" if w.worker is not None else w.run_name for w in workers
        ]
        lbl_w = max(len(s) for s in label_strs)
        node_w = max(len(w.nodelist or "-") for w in workers)
        for worker, lbl in zip(workers, label_strs, strict=True):
            chunk_str = worker.chunk or "-"
            time_str = f"{short_time(worker.elapsed)}/{short_time(worker.time_limit)}"
            age_str = f"(log {format_age(worker.log_age_seconds)} ago)"
            lines.append(
                f"  {worker.job_id:<{id_w}}  {lbl:<{lbl_w}}  {(worker.nodelist or '-'):<{node_w}}  "
                f"{time_str:<11}  {chunk_str:<9}  {worker.activity}  {age_str}"
            )

    failures = [f for run in snapshot.runs for f in run.failures]
    if failures:
        lines.extend(["", f"Failures ({len(failures)}):"])
        for failure in failures:
            exit_str = f"exit {failure.exit_code}, " if failure.exit_code else ""
            log_str = short_path(failure.log_path)
            lines.append(f"  {failure.run_name} / {failure.target}  ({exit_str}log: {log_str})")
            if failure.summary or failure.work_hash:
                detail = failure.summary or "see log for details"
                if failure.work_hash:
                    detail += f"  (work: {failure.work_hash})"
                lines.append(f"    {detail}")

    if snapshot.extra_jobs:
        lines.extend(["", f"Other jobs in serial group {snapshot.group}:"])
        for job in snapshot.extra_jobs:
            lines.append(
                f"  {job.job_id}  {job.name}  {job.comment or '-'}  {job.state}  {job.reason}"
            )

    return "\n".join(lines) + "\n"


def snapshot_to_dict(snapshot: SeriesSnapshot) -> dict[str, object]:
    """Convert snapshot to a JSON-serializable dict (converting Path objects to strings)."""

    def convert(obj: object) -> object:
        if isinstance(obj, Path):
            return str(obj)
        if dataclasses.is_dataclass(obj) and not isinstance(obj, type):
            return {
                field.name: convert(getattr(obj, field.name)) for field in dataclasses.fields(obj)
            }
        if isinstance(obj, list):
            return [convert(item) for item in obj]
        if isinstance(obj, dict):
            return {str(k): convert(v) for k, v in obj.items()}
        return obj

    return cast("dict[str, object]", convert(snapshot))


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Show or watch the progress of a submit-series run: chunks, completed/total samples, "
            "Slurm jobs, live worker activity and failure summaries."
        )
    )
    parser.add_argument(
        "target",
        help=(
            "Series TSV file, manifest written by submit-series.sh, or serial group name "
            "(looked up in LOG_DIR/series-GROUP.tsv)."
        ),
    )
    parser.add_argument("-S", "--serial", default=None, help="Override serial group name.")
    parser.add_argument("-w", "--workspace", default=None, help="Workspace folder.")
    parser.add_argument("-P", "--persist-dir", default=None, help="Persist directory for outputs.")
    parser.add_argument("-L", "--log-dir", default=None, help="Manager log folder.")
    parser.add_argument(
        "-p",
        "--profile",
        default=None,
        help="Profile (used only to resolve default -P).",
    )
    parser.add_argument(
        "--watch",
        nargs="?",
        const=30,
        type=int,
        default=None,
        metavar="SECONDS",
        help="Refresh continuously every SECONDS (default: 30).",
    )
    parser.add_argument(
        "--no-samples",
        action="store_true",
        help="Skip scanning active/single-chunk output directories for sample counts.",
    )
    parser.add_argument("--json", action="store_true", help="Print status as JSON.")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    if args.watch is not None and args.watch < 1:
        print(
            "series-status.py: --watch interval must be at least 1 second",
            file=sys.stderr,
        )
        return 2
    try:
        spec = load_series_spec(args)
    except (OSError, ValueError) as error:
        print(f"series-status.py: {error}", file=sys.stderr)
        return 2

    count_samples = not args.no_samples
    if args.watch is None:
        snapshot = collect_snapshot(spec, count_samples=count_samples)
        if args.json:
            print(json.dumps(snapshot_to_dict(snapshot), indent=2))
        else:
            sys.stdout.write(render_snapshot(snapshot))
        return 0

    is_tty = sys.stdout.isatty()
    try:
        while True:
            snapshot = collect_snapshot(spec, count_samples=count_samples)
            if args.json:
                print(json.dumps(snapshot_to_dict(snapshot)))
            else:
                if is_tty:
                    sys.stdout.write("\x1b[2J\x1b[H")
                sys.stdout.write(render_snapshot(snapshot))
                sys.stdout.write(f"\nRefreshing every {args.watch}s (Ctrl-C to stop)...\n")
            sys.stdout.flush()
            time.sleep(args.watch)
    except KeyboardInterrupt:
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
