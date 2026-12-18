"""Check scripts/split-sheet.py, which splits long sample sheets into chunks run one at a time."""

from __future__ import annotations

import functools
import http.server
import subprocess
import sys
import tempfile
import threading
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts/split-sheet.py"
HEADER = "sample_id\tspecies\tread1_url\tread2_url\tcontrol_sample\treference_fasta\tmerge_group\n"


def row(sample: str, control: str = "-", group: str = "") -> str:
    url = f"https://example.org/{sample}.fastq.gz"
    return f"{sample}\tZea_mays\t{url}\t-\t{control}\tzm.fa.gz\t{group}\n"


def split(sheet: str | Path, folder: Path, size: int) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--chunk-size", str(size), str(sheet), str(folder)],
        capture_output=True,
        text=True,
    )


def samples(path: Path) -> list[str]:
    lines = path.read_text().splitlines()
    assert lines[0] + "\n" == HEADER, lines[0]
    return [line.split("\t")[0] for line in lines[1:]]


def check_chunks(work: Path) -> None:
    """Samples stay with their controls, in sheet order; a sheet that fits writes nothing."""
    sheet = work / "dap.tsv"
    # c1 controls t1 and t2, which come before and after s1; c2 controls t3, and t4 has a control
    # missing from the sheet (the workflow reports that); t5 is controlled by t3, so joins c2.
    sheet.write_text(
        HEADER
        + row("t1", "c1")
        + row("s1")
        + row("c1")
        + row("t2", "c1")
        + row("c2")
        + row("t3", "c2")
        + row("t4", "absent")
        + row("t5", "t3")
        + "\n"
    )
    folder = work / "chunks"
    result = split(sheet, folder, 3)
    assert result.returncode == 0 and result.stdout == "4\n", result
    # Groups by first row: {t1, c1, t2} fills a chunk; {s1} and then {c2, t3, t5} would overfill
    # the chunk before, so each starts one; so does {t4}. Each chunk keeps the sheet's order.
    names = sorted(path.name for path in folder.iterdir())
    assert names == [*(f"part-000{n}.tsv" for n in range(1, 5)), "plan.tsv"], names
    assert samples(folder / "part-0001.tsv") == ["t1", "c1", "t2"]
    assert samples(folder / "part-0002.tsv") == ["s1"]
    assert samples(folder / "part-0003.tsv") == ["c2", "t3", "t5"]
    assert samples(folder / "part-0004.tsv") == ["t4"]
    plan = dict(line.split("\t") for line in (folder / "plan.tsv").read_text().splitlines())
    assert plan["chunk_size"] == "3" and plan["chunks"] == "4" and plan["samples"] == "8", plan


def check_merge_groups(work: Path) -> None:
    """The rows of a merge_group stay together, with their controls; blank is the row's own."""
    sheet = work / "groups.tsv"
    # e1 and e2 are one experiment, with controls c1 and c2, apart in the sheet; s1 names its
    # own sample_id as its group, and s2 has none. x names s3's sample_id as its group, which the
    # workflow refuses; they stay together so that it sees both.
    sheet.write_text(
        HEADER
        + row("e1", "c1", "exp")
        + row("s1", group="s1")
        + row("c1", group="c1")
        + row("s2")
        + row("c2")
        + row("e2", "c2", "exp")
        + row("s3")
        + row("x", group="s3")
    )
    folder = work / "groups"
    result = split(sheet, folder, 2)
    assert result.returncode == 0 and result.stdout == "3\n", result
    # {e1, c1, c2, e2} has a chunk of its own, larger than the chunk size.
    assert samples(folder / "part-0001.tsv") == ["e1", "c1", "c2", "e2"]
    assert samples(folder / "part-0002.tsv") == ["s1", "s2"]
    assert samples(folder / "part-0003.tsv") == ["s3", "x"]


def check_order(work: Path) -> None:
    """Chunks fill in sheet order; a group larger than the chunk size gets a chunk of its own."""
    sheet = work / "order.tsv"
    sheet.write_text(
        HEADER + row("a") + row("b") + row("t1", "c") + row("t2", "c") + row("c") + row("d")
    )
    folder = work / "order"
    result = split(sheet, folder, 2)
    assert result.returncode == 0 and result.stdout == "3\n", result
    assert samples(folder / "part-0001.tsv") == ["a", "b"]
    assert samples(folder / "part-0002.tsv") == ["t1", "t2", "c"]
    assert samples(folder / "part-0003.tsv") == ["d"]
    # Without a control_sample column, every row is its own group.
    plain = work / "plain.tsv"
    plain.write_text("sample_id\tspecies\n" + "".join(f"s{n}\tZea_mays\n" for n in range(5)))
    result = split(plain, work / "plain", 2)
    assert result.returncode == 0 and result.stdout == "3\n", result
    assert (work / "plain/part-0003.tsv").read_text() == "sample_id\tspecies\ns4\tZea_mays\n"


def check_fits(work: Path) -> None:
    """A sheet of at most the chunk size is one chunk, and nothing is written."""
    sheet = work / "small.tsv"
    sheet.write_text(HEADER + row("a") + row("b"))
    folder = work / "small"
    result = split(sheet, folder, 2)
    assert result.returncode == 0 and result.stdout == "1\n", result
    assert not folder.exists()


def check_plan(work: Path) -> None:
    """A folder with a plan is reused for the same sheet and size, and refused for others."""
    sheet = work / "plan.tsv"
    sheet.write_text(HEADER + row("a") + row("b") + row("c"))
    folder = work / "plan"
    assert split(sheet, folder, 1).stdout == "3\n"
    (folder / "part-0002.done").touch()
    before = {path.name: path.stat().st_mtime_ns for path in folder.iterdir()}
    again = split(sheet, folder, 1)
    assert again.returncode == 0 and again.stdout == "3\n", again
    assert {path.name: path.stat().st_mtime_ns for path in folder.iterdir()} == before
    for size, text in [(2, sheet.read_text()), (1, sheet.read_text() + row("d"))]:
        changed = work / "changed.tsv"
        changed.write_text(text)
        refused = split(changed, folder, size)
        assert refused.returncode == 2 and "would no longer match" in refused.stderr, refused
    (folder / "part-0003.tsv").unlink()
    missing = split(sheet, folder, 1)
    assert missing.returncode == 2 and "missing part-0003.tsv" in missing.stderr, missing


def check_problems(work: Path) -> None:
    """A sheet without sample_id, an empty one, or a chunk size under 1 is refused."""
    for name, text, size, message in [
        ("no-id.tsv", "species\nZea_mays\nZea_mays\n", 1, "no sample_id column"),
        ("empty.tsv", "\n", 1, "is empty"),
        ("zero.tsv", HEADER + row("a"), 0, "at least 1"),
    ]:
        (work / name).write_text(text)
        result = split(work / name, work / f"{name}.chunks", size)
        assert result.returncode == 2 and message in result.stderr, (name, result)
    assert split(work / "absent.tsv", work / "absent", 1).returncode == 2


def check_url(work: Path) -> None:
    """A sheet at an http URL is read as a file is."""
    served = work / "served"
    served.mkdir()
    (served / "remote.tsv").write_text(HEADER + row("a") + row("b"))

    class Quiet(http.server.SimpleHTTPRequestHandler):
        def log_message(self, format: str, *args: object) -> None:  # noqa: A002 (overrides)
            pass

    handler = functools.partial(Quiet, directory=str(served))
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        url = f"http://127.0.0.1:{server.server_address[1]}/remote.tsv"
        result = split(url, work / "remote", 1)
        assert result.returncode == 0 and result.stdout == "2\n", result
        assert samples(work / "remote/part-0002.tsv") == ["b"]
        assert url in (work / "remote/plan.tsv").read_text()
    finally:
        server.shutdown()
        server.server_close()


def main() -> None:
    with tempfile.TemporaryDirectory(prefix="genesis-split-") as temporary:
        work = Path(temporary)
        check_chunks(work)
        check_merge_groups(work)
        check_order(work)
        check_fits(work)
        check_plan(work)
        check_problems(work)
        check_url(work)
    print(
        "PASS: sheet chunks keep controls and merge groups with samples, in order; plans reused or "
        "refused"
    )


if __name__ == "__main__":
    main()
