"""Check scripts/split-sheet.py, which splits long sample sheets into chunks run one at a time."""

from __future__ import annotations

import functools
import gzip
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


def split(
    sheet: str | Path,
    folder: Path,
    size: int,
    *,
    output_dir: Path | None = None,
    workflow: str | None = None,
) -> subprocess.CompletedProcess[str]:
    command = [sys.executable, str(SCRIPT), "--chunk-size", str(size)]
    if output_dir is not None:
        command += ["--output-dir", str(output_dir)]
    if workflow is not None:
        command += ["--workflow", workflow]
    command += [str(sheet), str(folder)]
    return subprocess.run(command, capture_output=True, text=True)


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
    (served / "remote.tsv.gz").write_bytes(gzip.compress((HEADER + row("a") + row("b")).encode()))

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
        gz_url = f"http://127.0.0.1:{server.server_address[1]}/remote.tsv.gz"
        gz_result = split(gz_url, work / "remote-gz", 1)
        assert gz_result.returncode == 0 and gz_result.stdout == "2\n", gz_result
        assert samples(work / "remote-gz/part-0002.tsv") == ["b"]
        # Same uncompressed content has the same sha256, so plan reuse works across .tsv/.tsv.gz.
        reuse = split(gz_url, work / "remote", 1)
        assert reuse.returncode == 0 and reuse.stdout == "2\n", reuse
        local_gz = work / "local.tsv.gz"
        local_gz.write_bytes(gzip.compress((HEADER + row("a") + row("b") + row("c")).encode()))
        local_res = split(local_gz, work / "local-gz", 2)
        assert local_res.returncode == 0 and local_res.stdout == "2\n", local_res
        assert samples(work / "local-gz/part-0002.tsv") == ["c"]
        bad_gz = work / "corrupt.tsv.gz"
        bad_gz.write_bytes(b"not gzip data")
        assert split(bad_gz, work / "corrupt-gz", 1).returncode == 2
    finally:
        server.shutdown()
        server.server_close()


def check_skip_existing_outputs(work: Path) -> None:
    """Samples and merge_groups with completed outputs are skipped before chunking; controls
    still needed by uncompleted treatments stay; finished plans extend cleanly."""
    # DAP-seq: completed treatments/merge_groups/unused controls skipped; needed controls,
    # partial outputs and download failures stay.
    out = work / "dap_out"
    p1 = out / "part-0001" / "output" / "Zea_mays"
    for folder, files in [
        (p1 / "t1", ["t1.cpm.bw", "t1.peaks.rpm.tsv"]),
        (p1 / "t_softfail", ["t_softfail.cpm.bw", "t_softfail.failure-reason.txt"]),
        (p1 / "t_dlfail", ["t_dlfail.download-errors.log", "t_dlfail.failure-reason.txt"]),
        (p1 / "t_partial", ["t_partial.metadata.tsv"]),
        (p1 / "expA", ["expA.cpm.bw", "expA.peaks.rpm.tsv"]),
        (p1 / "c1", ["c1.cpm.bw"]),
        (p1 / "c2", ["c2.cpm.bw"]),
    ]:
        folder.mkdir(parents=True)
        for name in files:
            (folder / name).write_text("ok\n")
    sheet = work / "dap_inc.tsv"
    sheet.write_text(
        HEADER
        + row("c1")
        + row("t1", "c1")
        + row("t_softfail", "c1")
        + row("e1", "c1", "expA")
        + row("e2", "c1", "expA")
        + row("c2")
        + row("t_new", "c2")
        + row("t_dlfail", "-")
        + row("t_partial", "-")
    )
    # Fresh chunks dir (purged scratch) with part-0001 in output_dir: starts at part-0002.
    chunks = work / "dap_chunks"
    result = split(sheet, chunks, 2, output_dir=out, workflow="dap-seq")
    assert result.returncode == 0 and result.stdout == "2\n", result
    assert sorted(p.name for p in chunks.glob("part-*.tsv")) == ["part-0002.tsv", "part-0003.tsv"]
    assert samples(chunks / "part-0002.tsv") == ["c2", "t_new"]
    assert samples(chunks / "part-0003.tsv") == ["t_dlfail", "t_partial"]
    # Reusing the plan (as workers do) succeeds even though part-0001.tsv is not in chunks/.
    again = split(sheet, chunks, 2, output_dir=out, workflow="dap-seq")
    assert again.returncode == 0 and again.stdout == "2\n", again

    # Extending a finished plan: mark part-0002 and part-0003 done, add outputs + a new sample.
    for part in ("part-0002", "part-0003"):
        (chunks / f"{part}.done").touch()
    (chunks / "references.done").touch()
    p2 = out / "part-0002" / "output" / "Zea_mays"
    for name in ("t_new", "t_dlfail", "t_partial"):
        (p2 / name).mkdir(parents=True)
        (p2 / name / f"{name}.cpm.bw").write_text("ok\n")
        (p2 / name / f"{name}.peaks.rpm.tsv").write_text("ok\n")
    # Remove download-errors.log from p1/t_dlfail isn't needed: p2/t_dlfail is complete.
    sheet2 = work / "dap_inc2.tsv"
    sheet2.write_text(sheet.read_text() + row("t_extra", "c2"))
    extended = split(sheet2, chunks, 2, output_dir=out, workflow="dap-seq")
    assert extended.returncode == 0 and extended.stdout == "3\n", extended
    assert samples(chunks / "part-0004.tsv") == ["c2", "t_extra"]
    assert not (chunks / "references.done").exists()
    # Changing the sheet while part-0004 is NOT done is still refused.
    sheet3 = work / "dap_inc3.tsv"
    sheet3.write_text(sheet2.read_text() + row("t_another", "-"))
    refused = split(sheet3, chunks, 2, output_dir=out, workflow="dap-seq")
    assert refused.returncode == 2 and "would no longer match" in refused.stderr, refused

    # All rows already completed -> returns 0 and writes nothing.
    done_sheet = work / "all_done.tsv"
    done_sheet.write_text(HEADER + row("c1") + row("t1", "c1"))
    zero = split(done_sheet, work / "zero_chunks", 2, output_dir=out, workflow="dap-seq")
    assert zero.returncode == 0 and zero.stdout == "0\n", zero
    assert not (work / "zero_chunks").exists()

    # Workflow-specific markers: atac-seq, rna-seq, tss-seq, scatac-seq.
    for workflow, complete_files, partial_files in [
        ("atac-seq", ["qc/a1.atac_qc_mqc.tsv"], ["a2.fragments.bed.gz"]),
        ("rna-seq", ["qc/a1.rna_qc_mqc.tsv", "a1.cpm.bw"], ["qc/a2.rna_qc_mqc.tsv"]),
        ("tss-seq", ["qc/a1.tss_qc_mqc.tsv"], ["a2.ctss.tsv.gz"]),
        (
            "scatac-seq",
            ["qc/a1.cells.tsv", "groups/g1/a1.g1.scatac_qc_mqc.tsv"],
            ["qc/a2.cells.tsv"],
        ),
    ]:
        wf_out = work / f"out_{workflow}"
        for sample_id, files in [("a1", complete_files), ("a2", partial_files)]:
            base = wf_out / "output" / "Zea_mays" / sample_id
            for rel in files:
                path = base / rel
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("ok\n")
        wf_sheet = work / f"{workflow}.tsv"
        wf_sheet.write_text("sample_id\tspecies\na1\tZea_mays\na2\tZea_mays\n")
        wf_chunks = work / f"chunks_{workflow}"
        res = split(wf_sheet, wf_chunks, 10, output_dir=wf_out, workflow=workflow)
        assert res.returncode == 0 and res.stdout == "1\n", (workflow, res)
        assert (wf_chunks / "part-0001.tsv").read_text() == "sample_id\tspecies\na2\tZea_mays\n"

    # A DAP-seq merge_group whose merged outputs exist, but one member has a *.download-errors.log,
    # must NOT be skipped so the failed member is retried.
    mg_out = work / "out_mg_partial"
    mg_dir = mg_out / "output/Zea_mays/grp1"
    mg_dir.mkdir(parents=True)
    (mg_dir / "grp1.bw").write_text("bw\n")
    (mg_dir / "grp1.peaks.narrow.tsv").write_text("pk\n")
    m2_dir = mg_out / "output/Zea_mays/m2"
    m2_dir.mkdir(parents=True)
    (m2_dir / "m2.download-errors.log").write_text("failed\n")
    ctrl_dir = mg_out / "output/Zea_mays/c1"
    ctrl_dir.mkdir(parents=True)
    (ctrl_dir / "c1.bw").write_text("bw\n")
    mg_sheet = work / "mg_partial.tsv"
    mg_sheet.write_text(HEADER + row("c1") + row("m1", "c1", "grp1") + row("m2", "c1", "grp1"))
    mg_chunks = work / "chunks_mg_partial"
    res = split(mg_sheet, mg_chunks, 10, output_dir=mg_out, workflow="dap-seq")
    assert res.returncode == 0 and res.stdout == "1\n", res
    assert not mg_chunks.exists()

    # Extending a finished plan when output_dir has a higher part number creates non-contiguous
    # parts (e.g. part-0001 + part-0003) that still validate cleanly on reuse.
    gap_out = work / "out_gap"
    gap_p1 = gap_out / "part-0001/output/Zea_mays/s1/qc"
    gap_p1.mkdir(parents=True)
    (gap_p1 / "s1.atac_qc_mqc.tsv").write_text("ok\n")
    (gap_out / "part-0002/output/Zea_mays").mkdir(parents=True)
    gap_sheet1 = work / "gap1.tsv"
    gap_sheet1.write_text("sample_id\tspecies\ns1\tZea_mays\ns2\tZea_mays\n")
    gap_chunks = work / "chunks_gap"
    gap_chunks.mkdir()
    (gap_chunks / "part-0001.tsv").write_text("sample_id\tspecies\ns1\tZea_mays\n")
    (gap_chunks / "part-0001.done").touch()
    (gap_chunks / "plan.tsv").write_text(
        "source\told.tsv\nsha256\told\nchunk_size\t1\nchunks\t1\n"
        "first_part\t1\nlast_part\t1\nsamples\t1\nskipped\t0\n"
    )
    res = split(gap_sheet1, gap_chunks, 1, output_dir=gap_out, workflow="atac-seq")
    assert res.returncode == 0 and res.stdout == "2\n", res
    assert (gap_chunks / "part-0003.tsv").is_file()
    # Reusing the same non-contiguous plan must succeed instead of complaining about part-0002.
    reuse = split(gap_sheet1, gap_chunks, 1, output_dir=gap_out, workflow="atac-seq")
    assert reuse.returncode == 0 and reuse.stdout == "2\n", reuse

    # RNA-seq alignment failure (failure-reason.txt without download-errors.log) is skipped,
    # whereas a download failure (with download-errors.log) is kept to retry.
    rna_out = work / "out_rna_failures"
    for sample_id, files in [
        ("r_align_fail", ["r_align_fail.failure-reason.txt"]),
        ("r_dl_fail", ["r_dl_fail.failure-reason.txt", "r_dl_fail.download-errors.log"]),
    ]:
        base = rna_out / "output" / "Zea_mays" / sample_id
        base.mkdir(parents=True, exist_ok=True)
        for name in files:
            (base / name).write_text("failed\n")
    rna_sheet = work / "rna_failures.tsv"
    rna_sheet.write_text("sample_id\tspecies\nr_align_fail\tZea_mays\nr_dl_fail\tZea_mays\n")
    rna_chunks = work / "chunks_rna_failures"
    rna_res = split(rna_sheet, rna_chunks, 10, output_dir=rna_out, workflow="rna-seq")
    assert rna_res.returncode == 0 and rna_res.stdout == "1\n", rna_res
    assert (rna_chunks / "part-0001.tsv").read_text() == "sample_id\tspecies\nr_dl_fail\tZea_mays\n"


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
        check_skip_existing_outputs(work)
    print(
        "PASS: sheet chunks keep controls and merge groups with samples, in order; plans reused or "
        "refused"
    )


if __name__ == "__main__":
    main()
