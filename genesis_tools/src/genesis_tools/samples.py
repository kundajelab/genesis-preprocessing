"""Validate one DAP-seq sample sheet before any downloads are started."""

from __future__ import annotations

import csv
import re
from pathlib import Path
from urllib.parse import urlparse

SAMPLE_HEADER = (
    "sample_id",
    "species",
    "read1_url",
    "read2_url",
    "control_sample",
    "reference_fasta",
    "merge_group",
)
IDENTIFIER = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.-]*")
URL = re.compile(r"[A-Za-z0-9_./:%?=&+~@#,-]+")


def load_samples(sheet: Path, references: Path) -> list[dict[str, str]]:
    """Validate schema, sample identities, reference files, control assignments and merge groups,
    as workflows/dap-seq.nf does."""
    with sheet.open(newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        if tuple(next(reader, [])) != SAMPLE_HEADER:
            raise ValueError(f"{sheet}: expected header {' '.join(SAMPLE_HEADER)}")
        rows: list[dict[str, str]] = []
        for number, fields in enumerate(reader, 2):
            # Only merge_group, the last field, may be blank.
            if len(fields) != len(SAMPLE_HEADER) or any(not field for field in fields[:-1]):
                raise ValueError(f"{sheet}:{number}: expected seven fields, only the last blank")
            row = dict(zip(SAMPLE_HEADER, fields, strict=True))
            for key in ("sample_id", "species", "reference_fasta", "merge_group"):
                if (row[key] or key != "merge_group") and not IDENTIFIER.fullmatch(row[key]):
                    raise ValueError(f"{sheet}:{number}: unsafe {key}: {row[key]}")
            if not row["reference_fasta"].endswith((".fa.gz", ".fasta.gz", ".fna.gz")):
                raise ValueError(f"{sheet}:{number}: reference must be a gzipped FASTA basename")
            if not (references / row["reference_fasta"]).is_file():
                raise ValueError(f"{sheet}:{number}: reference missing: {row['reference_fasta']}")
            for key in ("read1_url", "read2_url"):
                value = row[key]
                if key == "read2_url" and value == "-":
                    continue
                parsed = urlparse(value)
                if (
                    not URL.fullmatch(value)
                    or parsed.scheme not in ("http", "https")
                    or not parsed.netloc
                ):
                    raise ValueError(f"{sheet}:{number}: invalid {key}")
            rows.append(row)
    if not rows:
        raise ValueError(f"{sheet}: no samples")
    references_by_id: dict[str, str] = {}
    for row in rows:
        filename = row["reference_fasta"]
        reference_id = re.sub(r"\.(fa|fasta|fna)\.gz$", "", filename)
        previous = references_by_id.setdefault(reference_id, filename)
        if previous != filename:
            raise ValueError(
                f"{sheet}: reference ID collision: {previous} and {filename} both use "
                f"{reference_id}; use distinct reference basenames"
            )
    samples = {row["sample_id"]: row for row in rows}
    if len(samples) != len(rows):
        raise ValueError(f"{sheet}: duplicate sample_id")
    for row in rows:
        control_id = row["control_sample"]
        if control_id == "-":
            continue
        control = samples.get(control_id)
        if (
            control is None
            or control_id == row["sample_id"]
            or control["control_sample"] != "-"
            or control["species"] != row["species"]
            or control["reference_fasta"] != row["reference_fasta"]
            or (control["read2_url"] == "-") != (row["read2_url"] == "-")
        ):
            raise ValueError(f"{sheet}: invalid control {control_id} for {row['sample_id']}")
    check_merge_groups(sheet, rows)
    return rows


def check_merge_groups(sheet: Path, rows: list[dict[str, str]]) -> None:
    """A merge_group of several rows is one experiment's treatments, of one species, reference and
    layout, named apart from every sample; so is its merged control when it names several."""
    groups: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        groups.setdefault(row["merge_group"] or row["sample_id"], []).append(row)
    experiments = {name: members for name, members in groups.items() if len(members) > 1}
    names = {row["sample_id"] for row in rows}
    for name, members in experiments.items():
        if name in names:
            raise ValueError(
                f"{sheet}: merge_group {name} has {len(members)} rows but is also a sample_id"
            )
        if any(row["control_sample"] == "-" for row in members):
            raise ValueError(f"{sheet}: merge_group {name} includes a control")
        kinds = {
            (row["species"], row["reference_fasta"], row["read2_url"] == "-") for row in members
        }
        if len(kinds) > 1:
            raise ValueError(f"{sheet}: merge_group {name} mixes species, references or layouts")
    names |= experiments.keys()
    for name, members in experiments.items():
        if len({row["control_sample"] for row in members}) > 1 and f"{name}_control" in names:
            raise ValueError(
                f"{sheet}: merge_group {name}: its merged control would be "
                f"{name}_control, which the sheet already uses"
            )
