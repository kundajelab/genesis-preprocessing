#!/usr/bin/env python3
"""Split a sample sheet into chunks that scripts/run-pipeline.sh runs one after another.

Usage: split-sheet.py --chunk-size SAMPLES [--output-dir DIR] [--workflow NAME] SHEET FOLDER

SHEET is a file or an http(s) URL. Prints the number of chunks (0 if every sample already has
completed outputs in --output-dir). A sheet of at most SAMPLES rows (with nothing skipped and no
prior chunks) is one chunk and nothing is written. Otherwise chunks are written to FOLDER as
part-0001.tsv, part-0002.tsv, ... (each with the sheet's header), then FOLDER/plan.tsv, which
records the sheet's sha256 and the chunk size. A FOLDER that already has a plan is reused as it
is, if the sheet and chunk size match. When --output-dir is given, rows whose sample or
merge_group already has completed outputs under OUTPUT_DIR/output or OUTPUT_DIR/part-*/output are
dropped before chunking (keeping any DAP-seq control still referenced by an uncompleted row). If a
finished plan (every existing chunk marked .done) is given an updated sheet, new chunks are
appended after the highest existing part number.

Rows that a workflow processes together stay in one chunk: a DAP-seq sample with its
control_sample, and the rows of a merge_group with their controls. Chunks follow the sheet's
order, filled up to SAMPLES rows each; a group larger than SAMPLES gets a chunk of its own.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import os
import re
import sys
import urllib.request
from pathlib import Path

PLAN = "plan.tsv"
# Values of control_sample meaning no control.
NO_CONTROL = {"", "-"}
PART_PATTERN = re.compile(r"^part-([0-9]+)$")


class SplitError(Exception):
    """A sheet that cannot be split, or a plan that no longer matches."""


def read_sheet(sheet: str) -> bytes:
    """The sheet's uncompressed bytes, from a file or an http(s) URL (gzip supported)."""
    if sheet.startswith(("http://", "https://")):
        with urllib.request.urlopen(sheet, timeout=300) as response:  # noqa: S310 (checked above)
            raw = response.read()
    else:
        raw = Path(sheet).read_bytes()
    if sheet.endswith(".gz") or raw[:2] == b"\x1f\x8b":
        return gzip.decompress(raw)
    return raw


def find(parent: dict[str, str], name: str) -> str:
    """The representative of name's group, compressing the path to it."""
    root = name
    while parent[root] != root:
        root = parent[root]
    while parent[name] != root:
        parent[name], name = root, parent[name]
    return root


def chunk_rows(header: list[str], rows: list[list[str]], chunk_size: int) -> list[list[int]]:
    """Row indexes of each chunk, in sheet order; a sample stays with its control and its
    merge_group."""
    if "sample_id" not in header:
        raise SplitError("the sheet has no sample_id column")
    sample = header.index("sample_id")
    control = header.index("control_sample") if "control_sample" in header else None
    group = header.index("merge_group") if "merge_group" in header else None
    ids = [row[sample] if sample < len(row) else "" for row in rows]
    parent = {name: name for name in ids}
    for name, row in zip(ids, rows, strict=True):
        other = row[control] if control is not None and control < len(row) else ""
        # A control missing from the sheet is the workflow's to report.
        if other not in NO_CONTROL and other in parent:
            parent[find(parent, name)] = find(parent, other)
        # Each merge_group joins its rows through a key no sample_id can be. A blank one is the
        # row's own sample_id, as in the workflows, which then refuse a group of that name.
        if group is not None:
            merge = (row[group] if group < len(row) else "") or name
            key = f"\0{merge}"
            parent.setdefault(key, key)
            parent[find(parent, name)] = find(parent, key)
    # Groups in the order of their first row.
    groups: dict[str, list[int]] = {}
    for index, name in enumerate(ids):
        groups.setdefault(find(parent, name), []).append(index)
    chunks: list[list[int]] = []
    for members in groups.values():
        if not chunks or len(chunks[-1]) + len(members) > chunk_size:
            chunks.append([])
        chunks[-1].extend(members)
    return [sorted(chunk) for chunk in chunks]


def read_plan(path: Path) -> dict[str, str]:
    """The plan's KEY<TAB>VALUE lines."""
    plan: dict[str, str] = {}
    for line in path.read_text().splitlines():
        key, _, value = line.partition("\t")
        plan[key] = value
    return plan


def output_roots(output_dir: Path | None) -> list[Path]:
    """Existing output/ folders for a run: OUTPUT_DIR/output and OUTPUT_DIR/part-*/output."""
    if output_dir is None or not output_dir.is_dir():
        return []
    roots: list[Path] = []
    direct = output_dir / "output"
    if direct.is_dir():
        roots.append(direct)
    for part in sorted(output_dir.glob("part-*")):
        if PART_PATTERN.match(part.name) and (part / "output").is_dir():
            roots.append(part / "output")
    return roots


def is_complete_output(
    entity_dir: Path, entity_id: str, workflow: str | None, *, is_control: bool
) -> bool:
    """Whether entity_dir holds completed outputs (not a download failure or partial run)."""
    if not entity_dir.is_dir():
        return False
    if any(entity_dir.glob("*.download-errors.log")):
        return False
    if workflow == "dap-seq":
        has_bw = any(entity_dir.glob("*.bw"))
        if is_control:
            return has_bw
        return has_bw and (
            any(entity_dir.glob("*.peaks.*.tsv")) or any(entity_dir.glob("*.failure-reason.txt"))
        )
    if workflow == "atac-seq":
        return (entity_dir / "qc" / f"{entity_id}.atac_qc_mqc.tsv").is_file()
    if workflow == "rna-seq":
        return (
            (entity_dir / "qc" / f"{entity_id}.rna_qc_mqc.tsv").is_file()
            and any(entity_dir.glob("*.bw"))
        ) or any(entity_dir.glob("*.failure-reason.txt"))
    if workflow == "tss-seq":
        return (entity_dir / "qc" / f"{entity_id}.tss_qc_mqc.tsv").is_file()
    if workflow in {"scatac-seq", "scatac-reads"}:
        if not (entity_dir / "qc" / f"{entity_id}.cells.tsv").is_file():
            return False
        groups_dir = entity_dir / "groups"
        if not groups_dir.is_dir():
            return False
        group_dirs = [path for path in groups_dir.iterdir() if path.is_dir()]
        return bool(group_dirs) and all(
            any(group_dir.glob("*scatac_qc_mqc.tsv")) for group_dir in group_dirs
        )
    return (
        any(entity_dir.glob("*.bw"))
        or any(entity_dir.glob("*.peaks.*.tsv"))
        or any(entity_dir.glob("*.tss_clusters.bed"))
        or any(entity_dir.glob("*.featureCounts.tsv"))
        or any((entity_dir / "qc").glob("*_mqc.tsv"))
        or any(entity_dir.glob("groups/*/*_mqc.tsv"))
    )


def has_completed_output(
    roots: list[Path],
    species: str,
    entity_id: str,
    workflow: str | None,
    *,
    is_control: bool,
) -> bool:
    """Whether any output root already has completed outputs for (species, entity_id)."""
    for root in roots:
        if species:
            if is_complete_output(
                root / species / entity_id, entity_id, workflow, is_control=is_control
            ):
                return True
        else:
            for candidate in root.glob(f"*/{entity_id}"):
                if is_complete_output(candidate, entity_id, workflow, is_control=is_control):
                    return True
    return False


def has_download_error(roots: list[Path], species: str, sample_id: str) -> bool:
    """Whether any output root has a *.download-errors.log for (species, sample_id)."""
    if not sample_id:
        return False
    for root in roots:
        if species:
            candidate = root / species / sample_id
            if candidate.is_dir() and any(candidate.glob("*.download-errors.log")):
                return True
        else:
            for candidate in root.glob(f"*/{sample_id}"):
                if candidate.is_dir() and any(candidate.glob("*.download-errors.log")):
                    return True
    return False


def completed_row_indices(
    header: list[str],
    rows: list[list[str]],
    output_dir: Path | None,
    workflow: str | None,
    *,
    keep_needed_controls: bool = True,
) -> set[int]:
    """Row indexes that already have completed outputs under output_dir."""
    roots = output_roots(output_dir)
    if not roots or "sample_id" not in header:
        return set()
    sample_col = header.index("sample_id")
    species_col = header.index("species") if "species" in header else None
    control_col = header.index("control_sample") if "control_sample" in header else None
    group_col = header.index("merge_group") if "merge_group" in header else None

    ids = [row[sample_col] if sample_col < len(row) else "" for row in rows]
    groups = [
        (row[group_col] if group_col is not None and group_col < len(row) else "") or name
        for name, row in zip(ids, rows, strict=True)
    ]
    group_counts: dict[str, int] = {}
    group_members: dict[str, list[tuple[str, str]]] = {}
    for name, group_name, row in zip(ids, groups, rows, strict=True):
        species = row[species_col] if species_col is not None and species_col < len(row) else ""
        group_counts[group_name] = group_counts.get(group_name, 0) + 1
        group_members.setdefault(group_name, []).append((species, name))

    # A multi-row merge_group is incomplete if any member failed download (recorded under MEMBER/).
    failed_groups: set[str] = {
        group_name
        for group_name, members in group_members.items()
        if group_counts[group_name] > 1
        and any(has_download_error(roots, sp, member) for sp, member in members)
    }

    completed: set[int] = set()
    for index, (name, group_name, row) in enumerate(zip(ids, groups, rows, strict=True)):
        species = row[species_col] if species_col is not None and species_col < len(row) else ""
        control = row[control_col] if control_col is not None and control_col < len(row) else ""
        is_control = control_col is not None and control in NO_CONTROL
        # Multi-row merge_groups publish under their merge_group name; single rows under sample_id.
        is_merged = group_counts[group_name] > 1
        if is_merged and group_name in failed_groups:
            continue
        entity_id = group_name if is_merged else name
        if entity_id and has_completed_output(
            roots, species, entity_id, workflow, is_control=is_control
        ):
            completed.add(index)

    # Keep any completed control still referenced by an uncompleted treatment (work/ may be gone).
    if keep_needed_controls and control_col is not None and completed:
        needed_controls: set[str] = set()
        for index, row in enumerate(rows):
            if index in completed:
                continue
            control = row[control_col] if control_col < len(row) else ""
            if control not in NO_CONTROL:
                needed_controls.add(control)
        completed = {index for index in completed if ids[index] not in needed_controls}

    return completed


def filter_completed_rows(
    header: list[str],
    rows: list[list[str]],
    output_dir: Path | None,
    workflow: str | None,
) -> list[int]:
    """Row indexes still needing to run after skipping completed samples/merge_groups."""
    completed = completed_row_indices(header, rows, output_dir, workflow, keep_needed_controls=True)
    return [index for index in range(len(rows)) if index not in completed]


def highest_part_number(folder: Path, output_dir: Path | None) -> int:
    """Highest existing part-NNNN index in folder or output_dir, or 0 if none."""
    highest = 0
    if folder.is_dir():
        for path in folder.glob("part-*.tsv"):
            match = PART_PATTERN.match(path.stem)
            if match:
                highest = max(highest, int(match.group(1)))
    if output_dir is not None and output_dir.is_dir():
        for path in output_dir.glob("part-*"):
            match = PART_PATTERN.match(path.name)
            if match:
                highest = max(highest, int(match.group(1)))
    return highest


def split(
    sheet: str,
    folder: Path,
    chunk_size: int,
    *,
    output_dir: Path | None = None,
    workflow: str | None = None,
) -> int:
    """Write the chunks of sheet to folder, or check those already there; the number of chunks."""
    if chunk_size < 1:
        raise SplitError(f"the chunk size must be at least 1, not {chunk_size}")
    content = read_sheet(sheet)
    digest = hashlib.sha256(content).hexdigest()
    plan_path = folder / PLAN
    prior_done = 0
    prior_first = 1
    prior_names: list[str] = []
    if plan_path.exists():
        plan = read_plan(plan_path)
        existing_count = int(plan["chunks"])
        first_part = int(plan.get("first_part", "1"))
        last_part = int(plan.get("last_part", str(first_part + existing_count - 1)))
        if plan.get("sha256") == digest and plan.get("chunk_size") == str(chunk_size):
            expected_names = (
                [name for name in plan["parts"].split(",") if name]
                if plan.get("parts")
                else chunk_names(last_part, start=first_part)
            )
            missing = [name for name in expected_names if not (folder / name).is_file()]
            if missing:
                raise SplitError(f"{folder} is missing {', '.join(missing)}")
            return existing_count
        # Allow extending a finished plan when the sheet changed (e.g. rows added), chunk_size
        # matches, and existing outputs are present; refuse chunk-size changes or incomplete plans.
        existing_parts = sorted(
            (part for part in folder.glob("part-*.tsv") if PART_PATTERN.match(part.stem)),
            key=lambda part: int(part.stem.split("-", 1)[1]),
        )
        all_finished = (
            plan.get("sha256") != digest
            and plan.get("chunk_size") == str(chunk_size)
            and bool(output_roots(output_dir))
            and bool(existing_parts)
            and all((folder / f"{part.stem}.done").is_file() for part in existing_parts)
        )
        if not all_finished:
            raise SplitError(
                f"{plan_path} split another sheet ({plan.get('source')}, sha256 "
                f"{plan.get('sha256')}) into chunks of {plan.get('chunk_size')} samples; its "
                f"chunks would no longer match. Give the same sheet and chunk size, or another "
                f"run name (-n)"
            )
        prior_done = len(existing_parts)
        prior_names = [part.name for part in existing_parts]
        prior_first = int(existing_parts[0].stem.split("-", 1)[1])
    lines = content.decode().splitlines()
    while lines and not lines[-1].strip():
        lines.pop()
    if not lines:
        raise SplitError(f"{sheet} is empty")
    header = lines[0].split("\t")
    body = [line for line in lines[1:] if line.strip()]
    rows = [line.split("\t") for line in body]
    kept = filter_completed_rows(header, rows, output_dir, workflow)
    skipped = len(rows) - len(kept)
    if skipped > 0:
        print(
            f"split-sheet.py: skipping {skipped} of {len(rows)} row(s) already present in "
            f"{output_dir}",
            file=sys.stderr,
        )
    if not kept:
        if prior_done > 0:
            # Record the updated sheet's digest while keeping all finished chunks intact.
            last_part = int(Path(prior_names[-1]).stem.split("-", 1)[1])
            temporary = folder / f".{PLAN}.{os.getpid()}.tmp"
            temporary.write_text(
                f"source\t{sheet}\nsha256\t{digest}\nchunk_size\t{chunk_size}\n"
                f"chunks\t{prior_done}\nfirst_part\t{prior_first}\nlast_part\t{last_part}\n"
                f"parts\t{','.join(prior_names)}\n"
                f"samples\t{len(rows)}\ntotal_samples\t{len(rows)}\nskipped\t{skipped}\n"
            )
            temporary.replace(plan_path)
            return prior_done
        return 0
    kept_body = [body[i] for i in kept]
    kept_rows = [rows[i] for i in kept]
    chunks = chunk_rows(header, kept_rows, chunk_size)
    start_after = highest_part_number(folder, output_dir)
    if len(chunks) <= 1 and skipped == 0 and start_after == 0:
        return 1
    folder.mkdir(parents=True, exist_ok=True)
    first_part = prior_first if prior_done > 0 else start_after + 1
    last_part = start_after + len(chunks)
    total = prior_done + len(chunks)
    new_names = chunk_names(last_part, start=start_after + 1)
    all_names = [*prior_names, *new_names]
    for name, chunk in zip(new_names, chunks, strict=True):
        text = "".join(f"{line}\n" for line in [lines[0], *(kept_body[i] for i in chunk)])
        (folder / name).write_text(text)
    if prior_done > 0:
        # New rows may introduce new references; re-check references once before running them.
        (folder / "references.done").unlink(missing_ok=True)
        (folder / "references.failed").unlink(missing_ok=True)
    # The plan last, so that an interrupted split is written again rather than reused.
    temporary = folder / f".{PLAN}.{os.getpid()}.tmp"
    temporary.write_text(
        f"source\t{sheet}\nsha256\t{digest}\nchunk_size\t{chunk_size}\n"
        f"chunks\t{total}\nfirst_part\t{first_part}\nlast_part\t{last_part}\n"
        f"parts\t{','.join(all_names)}\n"
        f"samples\t{len(kept_rows)}\ntotal_samples\t{len(rows)}\nskipped\t{skipped}\n"
    )
    temporary.replace(plan_path)
    return total


def chunk_names(count: int, *, start: int = 1) -> list[str]:
    """part-START.tsv to part-COUNT.tsv, with at least 4 digits, so they sort in order."""
    width = max(4, len(str(count)))
    return [f"part-{number:0{width}d}.tsv" for number in range(start, count + 1)]


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n\n", 2)[2], formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument("--chunk-size", type=int, required=True, help="samples per chunk")
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="run publish_base; rows with completed outputs there are skipped before chunking",
    )
    parser.add_argument(
        "--workflow",
        default=None,
        help="workflow name (for checking completed outputs under --output-dir)",
    )
    parser.add_argument("sheet", help="the sample sheet: a file or an http(s) URL")
    parser.add_argument("folder", type=Path, help="where the chunks and their plan go")
    arguments = parser.parse_args()
    try:
        print(
            split(
                arguments.sheet,
                arguments.folder,
                arguments.chunk_size,
                output_dir=arguments.output_dir,
                workflow=arguments.workflow,
            )
        )
    except (OSError, SplitError, UnicodeDecodeError, ValueError) as error:
        print(f"split-sheet.py: {error}", file=sys.stderr)
        raise SystemExit(2) from error


if __name__ == "__main__":
    main()
