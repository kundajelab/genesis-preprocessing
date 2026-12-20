#!/usr/bin/env python3
"""Split a sample sheet into chunks that scripts/run-pipeline.sh runs one after another.

Usage: split-sheet.py --chunk-size SAMPLES SHEET FOLDER

SHEET is a file or an http(s) URL. Prints the number of chunks. A sheet of at most SAMPLES rows
is one chunk and nothing is written. A longer one is written to FOLDER as part-0001.tsv,
part-0002.tsv, ... (each with the sheet's header), then FOLDER/plan.tsv, which records the
sheet's sha256 and the chunk size. A FOLDER that already has a plan is reused as it is, if the
sheet and chunk size match; otherwise the split is refused (exit status 2), since the chunks
already run would no longer match.

Rows that a workflow processes together stay in one chunk: a DAP-seq sample with its
control_sample, and the rows of a merge_group with their controls. Chunks follow the sheet's
order, filled up to SAMPLES rows each; a group larger than SAMPLES gets a chunk of its own.
"""

from __future__ import annotations

import argparse
import hashlib
import os
import sys
import urllib.request
from pathlib import Path

PLAN = "plan.tsv"
# Values of control_sample meaning no control.
NO_CONTROL = {"", "-"}


class SplitError(Exception):
    """A sheet that cannot be split, or a plan that no longer matches."""


def read_sheet(sheet: str) -> bytes:
    """The sheet's bytes, from a file or an http(s) URL."""
    if sheet.startswith(("http://", "https://")):
        with urllib.request.urlopen(sheet, timeout=300) as response:  # noqa: S310 (checked above)
            return response.read()
    return Path(sheet).read_bytes()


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


def split(sheet: str, folder: Path, chunk_size: int) -> int:
    """Write the chunks of sheet to folder, or check those already there; the number of chunks."""
    if chunk_size < 1:
        raise SplitError(f"the chunk size must be at least 1, not {chunk_size}")
    content = read_sheet(sheet)
    digest = hashlib.sha256(content).hexdigest()
    plan_path = folder / PLAN
    if plan_path.exists():
        plan = read_plan(plan_path)
        if plan.get("sha256") != digest or plan.get("chunk_size") != str(chunk_size):
            raise SplitError(
                f"{plan_path} split another sheet ({plan.get('source')}, sha256 "
                f"{plan.get('sha256')}) into chunks of {plan.get('chunk_size')} samples; its "
                f"chunks would no longer match. Give the same sheet and chunk size, or another "
                f"run name (-n)"
            )
        count = int(plan["chunks"])
        missing = [name for name in chunk_names(count) if not (folder / name).is_file()]
        if missing:
            raise SplitError(f"{folder} is missing {', '.join(missing)}")
        return count
    lines = content.decode().splitlines()
    while lines and not lines[-1].strip():
        lines.pop()
    if not lines:
        raise SplitError(f"{sheet} is empty")
    header = lines[0].split("\t")
    body = [line for line in lines[1:] if line.strip()]
    rows = [line.split("\t") for line in body]
    chunks = chunk_rows(header, rows, chunk_size)
    if len(chunks) <= 1:
        return 1
    folder.mkdir(parents=True, exist_ok=True)
    for name, chunk in zip(chunk_names(len(chunks)), chunks, strict=True):
        text = "".join(f"{line}\n" for line in [lines[0], *(body[i] for i in chunk)])
        (folder / name).write_text(text)
    # The plan last, so that an interrupted split is written again rather than reused.
    temporary = folder / f".{PLAN}.{os.getpid()}.tmp"
    temporary.write_text(
        f"source\t{sheet}\nsha256\t{digest}\nchunk_size\t{chunk_size}\n"
        f"chunks\t{len(chunks)}\nsamples\t{len(rows)}\n"
    )
    temporary.replace(plan_path)
    return len(chunks)


def chunk_names(count: int) -> list[str]:
    """part-0001.tsv to part-COUNT.tsv, with at least 4 digits, so they sort in order."""
    width = max(4, len(str(count)))
    return [f"part-{number:0{width}d}.tsv" for number in range(1, count + 1)]


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n\n", 2)[2], formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument("--chunk-size", type=int, required=True, help="samples per chunk")
    parser.add_argument("sheet", help="the sample sheet: a file or an http(s) URL")
    parser.add_argument("folder", type=Path, help="where the chunks and their plan go")
    arguments = parser.parse_args()
    try:
        print(split(arguments.sheet, arguments.folder, arguments.chunk_size))
    except (OSError, SplitError, UnicodeDecodeError, ValueError) as error:
        print(f"split-sheet.py: {error}", file=sys.stderr)
        raise SystemExit(2) from error


if __name__ == "__main__":
    main()
