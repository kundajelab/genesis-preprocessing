"""Parse every deployment profile, check the default profile per host, and the podman-hpc shim."""

from __future__ import annotations

import functools
import gzip
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time
from collections.abc import Callable
from pathlib import Path

from verify_pipeline import in_parallel

ROOT = Path(__file__).resolve().parents[1]


# Only system folders, so the host's own scheduler or container tools do not decide the result.
BASE_PATH = "/usr/bin:/bin"


def wait_for_file(path: Path, timeout: float = 15.0) -> None:
    """Wait until path exists, polling quickly instead of sleeping a fixed duration."""
    deadline = time.monotonic() + timeout
    while not path.exists():
        assert time.monotonic() < deadline, f"timed out waiting for {path}"
        time.sleep(0.02)


def default_profile(folder: Path, tools: list[str], nersc_host: str = "") -> str:
    """The default profile on a host with these tools, as stand-ins, on a minimal PATH."""
    folder.mkdir(parents=True)
    for name in tools:
        script = folder / name
        script.write_text("#!/bin/sh\nexit 0\n")
        script.chmod(0o755)
    return subprocess.check_output(
        [str(ROOT / "scripts/get-default-profile.sh")],
        env={**os.environ, "PATH": f"{folder}:{BASE_PATH}", "NERSC_HOST": nersc_host},
        stderr=subprocess.DEVNULL,
        text=True,
    ).strip()


def check_default_profiles(work: Path) -> None:
    """Perlmutter is NERSC, as is Slurm with podman-hpc; Slurm with Apptainer is Sherlock.

    Anything else, including another Slurm cluster, is local Docker.
    """
    if any(shutil.which(tool, path=BASE_PATH) for tool in ("sbatch", "podman-hpc", "apptainer")):
        print("SKIP: default profiles; this host's system folders have a scheduler or runtime")
        return
    for name, tools, nersc_host, expected in [
        ("local", ["docker"], "", "local,docker"),
        ("perlmutter", [], "perlmutter", "nersc"),
        ("nersc", ["sbatch", "podman-hpc"], "", "nersc"),
        ("sherlock", ["sbatch", "apptainer"], "", "sherlock"),
        ("other-slurm", ["sbatch"], "", "local,docker"),
    ]:
        assert default_profile(work / name, tools, nersc_host) == expected, name


def stand_in(folder: Path, name: str, text: str) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    (folder / name).write_text(text)
    (folder / name).chmod(0o755)


def host_environment(
    tools: Path, names: dict[str, str], nersc_host: str = "", **variables: str
) -> dict[str, str]:
    """A simulated host: stand-in tools first on a minimal PATH, and its environment variables."""
    for name, text in names.items():
        stand_in(tools, name, text)
    tools.mkdir(parents=True, exist_ok=True)
    environment = {
        **os.environ,
        "PATH": f"{tools}:{BASE_PATH}",
        "NERSC_HOST": nersc_host,
    }
    for name in ("CFS", "OAK"):
        environment.pop(name, None)
    return {**environment, **variables}


def account(name: str) -> str:
    return f"#!/bin/sh\nprintf '%s\\n' '{name}'\n"


TRUE = "#!/bin/sh\nexit 0\n"


def check_default_references(work: Path) -> None:
    """Project storage for profiles naming nersc or sherlock, the checkout's references/ else."""
    script = str(ROOT / "scripts/get-default-references.sh")
    user = os.environ.get("USER", "user")
    cfs, oak = str(work / "cfs"), str(work / "oak")

    def default(profile: str, environment: dict[str, str]) -> subprocess.CompletedProcess[str]:
        return subprocess.run([script, profile], env=environment, capture_output=True, text=True)

    perlmutter = default(
        "nersc",
        host_environment(work / "nersc", {"sacctmgr": account("gen0035")}, CFS=cfs),
    )
    assert perlmutter.stdout.strip() == f"{cfs}/gen0035/{user}/references", perlmutter
    # Any profile list naming nersc; a GPU allocation (PROJECT_g) uses the project's storage.
    gpu = default(
        "nersc,test",
        host_environment(work / "gpu", {"sacctmgr": account("m1234_g")}, CFS=cfs),
    )
    assert gpu.stdout.strip() == f"{cfs}/m1234/{user}/references", gpu
    missing = default("nersc", host_environment(work / "none", {"sacctmgr": account("")}))
    assert missing.returncode == 2 and "pass -R/--references" in missing.stderr, missing
    sherlock = default("sherlock,apptainer", host_environment(work / "sherlock", {}, OAK=oak))
    assert sherlock.stdout.strip() == f"{oak}/{user}/genesis/references", sherlock
    no_oak = default("sherlock", host_environment(work / "no-oak", {}))
    assert no_oak.returncode == 2 and "pass -R/--references" in no_oak.stderr, no_oak
    local = default("local,docker", host_environment(work / "local", {}))
    assert local.stdout.strip() == str(ROOT / "references"), local

    # The persist folder, runs/ beside these references/: none for local profiles.
    script = str(ROOT / "scripts/get-default-persist-dir.sh")
    perlmutter = default(
        "nersc",
        host_environment(work / "nersc", {"sacctmgr": account("gen0035")}, CFS=cfs),
    )
    assert perlmutter.stdout.strip() == f"{cfs}/gen0035/{user}/runs", perlmutter
    gpu = default(
        "nersc,test",
        host_environment(work / "gpu", {"sacctmgr": account("m1234_g")}, CFS=cfs),
    )
    assert gpu.stdout.strip() == f"{cfs}/m1234/{user}/runs", gpu
    sherlock = default("sherlock", host_environment(work / "sherlock", {}, OAK=oak))
    assert sherlock.stdout.strip() == f"{oak}/{user}/genesis/runs", sherlock
    no_oak = default("sherlock", host_environment(work / "no-oak", {}))
    assert no_oak.returncode == 2 and "OAK is not set" in no_oak.stderr, no_oak
    local = default("local,docker", host_environment(work / "local", {}))
    assert local.returncode == 0 and local.stdout == "", local


def check_pipeline_references(work: Path) -> None:
    """-R/--references and -P/--persist-dir, or the host's defaults, are created and passed on."""
    log = work / "pixi-arguments.txt"
    pixi = f"#!/bin/sh\nprintf '%s\\n' \"$@\" > '{log}'\n"
    sheet = work / "samples.tsv"
    work.mkdir(parents=True, exist_ok=True)
    sheet.write_text("sample_id\n")
    user = os.environ.get("USER", "user")

    warnings: list[str] = []

    def launch(environment: dict[str, str], *arguments: str) -> list[str]:
        result = subprocess.run(
            [
                str(ROOT / "scripts/run-pipeline.sh"),
                "-w",
                str(work / "workspace"),
                *arguments,
            ],
            env=environment,
            cwd=work,
            check=True,
            capture_output=True,
            text=True,
        )
        warnings[:] = [result.stderr]
        return log.read_text().splitlines()

    def values(arguments: list[str], option: str) -> list[str]:
        return [arguments[i + 1] for i, a in enumerate(arguments) if a == option]

    def references(arguments: list[str]) -> list[str]:
        return values(arguments, "--references")

    def persist(arguments: list[str]) -> list[str]:
        return values(arguments, "--persist_dir")

    perlmutter = host_environment(
        work / "nersc",
        {"pixi": pixi, "podman-hpc": TRUE, "sacctmgr": account("gen0035")},
        "perlmutter",
        CFS=str(work / "cfs"),
    )
    default = work / "cfs" / "gen0035" / user / "references"
    assert references(launch(perlmutter, str(sheet))) == [str(default)]
    assert default.is_dir()
    # The default follows -p: here a profile list naming nersc.
    assert references(launch(perlmutter, "-p", "nersc,test", str(sheet))) == [str(default)]
    # An explicit folder wins, even on a host with no default (Sherlock without $OAK).
    no_default = host_environment(
        work / "no-oak", {"pixi": pixi, "sbatch": TRUE, "apptainer": TRUE}
    )
    given = work / "given" / "references"
    assert references(launch(no_default, "-R", str(given), str(sheet))) == [str(given)]
    assert given.is_dir()
    # A relative folder is relative to where the command runs, like the sheet and workspace
    # (compared resolved: macOS temporary folders are reached through a symlink).
    (relative,) = references(launch(no_default, "--references", "relative", str(sheet)))
    assert Path(relative).resolve() == (work / "relative").resolve(), relative
    # Nextflow arguments pass through untouched, even one named --references.
    arguments = launch(no_default, "-R", str(given), str(sheet), "-resume", "--references", "x")
    assert arguments[-3:] == ["-resume", "--references", "x"], arguments

    # The persist folder: the host's default, created, or -P/--persist-dir, which may be relative.
    kept = work / "cfs" / "gen0035" / user / "runs"
    assert persist(launch(perlmutter, str(sheet))) == [str(kept)] and kept.is_dir()
    (relative,) = persist(launch(perlmutter, "-P", "keep", str(sheet)))
    assert Path(relative).resolve() == (work / "keep").resolve(), relative
    assert (work / "keep").is_dir()
    # Without a default (Sherlock without $OAK), outputs stay in the workspace, with a warning.
    assert persist(launch(no_default, "-R", str(given), str(sheet))) == []
    assert "pass -P/--persist-dir" in warnings[0], warnings
    given_persist = work / "given" / "persist"
    persisted = launch(
        no_default, "-R", str(given), "--persist-dir", str(given_persist), str(sheet)
    )
    assert persist(persisted) == [str(given_persist)], persisted
    # Locally there is no default and no warning: outputs stay in the workspace.
    local = host_environment(work / "local", {"pixi": pixi, "docker": TRUE})
    assert persist(launch(local, "-R", str(given), str(sheet))) == [] and not warnings[0]
    # A sheet's folder and basename name the run, so alike-named sheets of different species get
    # their own folders; -n/--run-name overrides it.
    for species in ("Sorghum_bicolor", "Zea_mays"):
        (work / species).mkdir()
        named = work / species / "samples.tsv"
        named.write_text("sample_id\n")
        run_name = values(launch(local, "-R", str(given), str(named)), "--run_name")
        assert run_name == [f"{species}/samples"], run_name
        assert (work / "workspace" / species / "samples").is_dir()
    renamed = launch(local, "-R", str(given), "-n", "mine", str(sheet))
    assert values(renamed, "--run_name") == ["mine"], renamed
    # A sheet at a URL goes to Nextflow unchanged, which reads it; its folder and basename name
    # the run. Unchunked, as this pixi runs no split-sheet.py (verify_split_sheet reads URLs).
    url = "https://example.org/sheets/remote.tsv"
    remote = launch(local, "-R", str(given), "--chunk-size", "0", url)
    assert values(remote, "--input") == [url], remote
    assert values(remote, "--run_name") == ["sheets/remote"], remote
    assert (work / "workspace" / "sheets" / "remote").is_dir()


def check_run_chunks(work: Path) -> None:
    """run-pipeline.sh runs a long sheet in chunks, one after another, and cleans up after runs.

    A run that succeeds is summarized and its work folder deleted, unless --no-clean-work or the
    work folder is one Nextflow arguments name; a failed chunk stops the run, which a rerun
    resumes.
    """
    work.mkdir(parents=True)
    runs = work / "runs.txt"
    # pixi runs split-sheet.py with this Python; as Nextflow, it records the run, leaves a work
    # folder and a trace file, and fails for the run named FAIL_RUN. The run named SLOW_RUN waits
    # to be signalled, and then still succeeds, as a run that was finishing does.
    started = work / "started"
    pixi = f"""#!/bin/sh
shift 3
if [ "$1" = python ]; then shift; exec '{sys.executable}' "$@"; fi
input=""
while [ $# -gt 0 ]; do
    case "$1" in --workspace) w=$2 ;; --run_name) r=$2 ;; --input) input=$2 ;; esac
    shift
done
printf '%s\\t%s\\n' "$r" "$(tail -n +2 "$input" | cut -f 1 | paste -s -d , -)" >> '{runs}'
mkdir -p "$w/$r/trace" "$w/$r/work/ab/cdef1234"
trace="$w/$r/trace/execution_trace_2026-12-01_00-00-00.txt"
printf 'hash\\tnative_id\\tstatus\\trealtime\\t%%cpu\\tpeak_rss\\twchar' > "$trace"
printf '\\tcpus\\tmemory\\n' >> "$trace"
printf 'ab/cdef12\\t1\\tCOMPLETED\\t1h\\t100%%\\t1 GB\\t1 GB\\t2\\t4 GB\\n' >> "$trace"
printf '#!/bin/bash\\nbash .command.sh\\n' > "$w/$r/work/ab/cdef1234/.command.run"
[ "$r" = "${{FAIL_RUN:-}}" ] && exit 1
if [ "$r" = "${{SLOW_RUN:-}}" ]; then
    trap 'kill "$sleeper"; exit 0' TERM
    sleep 30 &
    sleeper=$!
    touch '{started}'
    wait
fi
exit 0
"""
    local = host_environment(work / "tools", {"pixi": pixi, "docker": TRUE})
    workspace = work / "workspace"
    sheet = work / "dap.tsv"
    header = "sample_id\tcontrol_sample\n"
    # c1 controls t1 and t2, so the three share a chunk, though chunks are of 2.
    sheet.write_text(header + "t1\tc1\nc1\t-\nt2\tc1\ns3\t-\ns4\t-\n")

    def launch(*arguments: str, **variables: str) -> subprocess.CompletedProcess[str]:
        runs.unlink(missing_ok=True)
        return subprocess.run(
            [str(ROOT / "scripts/run-pipeline.sh"), "-w", str(workspace), "-R", str(work / "refs"),
             *arguments],
            env={**local, **variables}, cwd=work, capture_output=True, text=True,
        )  # fmt: skip

    def ran() -> list[list[str]]:
        return [line.split("\t") for line in runs.read_text().splitlines()]

    run = workspace / work.name / "dap"
    chunks = run / "chunks"
    result = launch("--chunk-size", "2", str(sheet), FAIL_RUN=f"{work.name}/dap/part-0002")
    assert result.returncode == 1, result
    assert ran() == [[f"{work.name}/dap/part-0001", "t1,c1,t2"], [f"{work.name}/dap/part-0002",
                     "s3,s4"]], ran()  # fmt: skip
    assert (chunks / "part-0001.done").exists() and not (chunks / "part-0002.done").exists()
    assert "Chunk part-0002 did not finish (exit status 1)" in result.stderr, result.stderr
    # The chunk that succeeded was summarized and its work deleted; the failed one keeps its work.
    assert (run / "part-0001/resources_2026-12-01_00-00-00.tsv").is_file()
    assert not (run / "part-0001/work").exists() and (run / "part-0002/work").is_dir()
    # A rerun skips the chunk done and resumes the other.
    result = launch("--chunk-size", "2", str(sheet), "-resume")
    assert result.returncode == 0 and "All 2 chunks" in result.stdout, result
    assert ran() == [[f"{work.name}/dap/part-0002", "s3,s4"]], ran()
    assert not (run / "part-0002/work").exists()
    # Another chunk size, or a changed sheet, would no longer match the chunks run.
    result = launch("--chunk-size", "3", str(sheet))
    assert result.returncode == 2 and "would no longer match" in result.stderr, result
    assert not runs.exists()

    # Signalled during a chunk that then succeeds, the run stops after it, unfinished.
    slow = work / "slow.tsv"
    shutil.copy(sheet, slow)
    runs.unlink(missing_ok=True)
    process = subprocess.Popen(
        [str(ROOT / "scripts/run-pipeline.sh"), "-w", str(workspace), "-R", str(work / "refs"),
         "--chunk-size", "2", str(slow)],
        env={**local, "SLOW_RUN": f"{work.name}/slow/part-0001"}, cwd=work,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )  # fmt: skip
    wait_for_file(started, timeout=30.0)
    process.send_signal(signal.SIGTERM)
    _, errors = process.communicate(timeout=30)
    assert process.returncode == 143, (process.returncode, errors)
    assert "Stopped after chunk part-0001" in errors, errors
    assert [name for name, _ in ran()] == [f"{work.name}/slow/part-0001"], ran()
    slow_chunks = workspace / work.name / "slow/chunks"
    assert (slow_chunks / "part-0001.done").exists()
    assert not (slow_chunks / "part-0002.done").exists()

    # A sheet that fits in a chunk is one ordinary run, as without --chunk-size.
    small = work / "small.tsv"
    small.write_text(header + "s1\t-\ns2\t-\n")
    result = launch("--chunk-size", "2", str(small))
    assert result.returncode == 0 and ran() == [[f"{work.name}/small", "s1,s2"]], result
    small_run = workspace / work.name / "small"
    assert not (small_run / "chunks").exists() and not (small_run / "work").exists()
    assert (small_run / "resources_2026-12-01_00-00-00.tsv").is_file()
    assert f"Deleted the work folder {small_run}/work" in result.stdout, result.stdout
    # Without --chunk-size, as small a sheet runs as one run too, splitting nothing.
    assert launch(str(small)).returncode == 0 and not (small_run / "chunks").exists()
    # --no-clean-work keeps the work folder; so does one that Nextflow arguments name, even with
    # --clean-work; a failed run keeps it.
    assert launch("--no-clean-work", str(small)).returncode == 0 and (small_run / "work").is_dir()
    # Relative to the run folder, where Nextflow runs.
    (small_run / "elsewhere").mkdir()
    result = launch("--clean-work", str(small), "-w", "elsewhere")
    assert result.returncode == 0 and (small_run / "elsewhere").is_dir(), result
    assert "Kept the work folder" in result.stdout, result.stdout
    assert launch(str(small), FAIL_RUN=f"{work.name}/small").returncode == 1
    assert (small_run / "work").is_dir()
    assert launch(str(small)).returncode == 0 and not (small_run / "work").exists()
    result = launch("--chunk-size", "two", str(small))
    assert result.returncode == 2 and "whole number" in result.stderr, result


def check_chunk_workers(work: Path) -> None:
    """run-pipeline.sh --worker: workers running at once share a run's chunks, each run once.

    The first worker builds the references while the others wait; a worker resumes its own
    claim, adopts one whose worker's job is not running, stops alone on a failed chunk, and
    claims nothing new while scratch is too full.
    """
    work.mkdir(parents=True)
    runs = work / "runs.txt"
    started = work / "started"
    # As Nextflow, the stand-in records each run (its name, whether references-only, and the
    # worker's WORKER variable), takes DELAY seconds, and fails for the runs in FAIL_RUNS. The run
    # SLOW_RUN waits to be signalled and then exits 143, as a stopped Nextflow does.
    pixi = f"""#!/bin/sh
shift 3
if [ "$1" = python ]; then shift; exec '{sys.executable}' "$@"; fi
refs=false
while [ $# -gt 0 ]; do
    case "$1" in --workspace) w=$2 ;; --run_name) r=$2 ;; --references_only) refs=$2 ;; esac
    shift
done
printf '%s\\t%s\\t%s\\n' "$r" "$refs" "${{WORKER:-}}" >> '{runs}'
mkdir -p "$w/$r/work"
sleep "${{DELAY:-0}}"
case ",${{FAIL_RUNS:-}}," in *,"$r",*) exit 1 ;; esac
if [ "$r" = "${{SLOW_RUN:-}}" ]; then
    trap 'kill "$sleeper" 2>/dev/null; exit 143' TERM
    sleep 30 &
    sleeper=$!
    touch '{started}'
    wait "$sleeper"
fi
exit 0
"""
    # squeue lists the jobs in SQUEUE ("COMMENT|STATE" lines); lfs reports USED of 100 KB.
    squeue = '#!/bin/sh\nprintf "%b" "${SQUEUE:-}"\n'
    lfs = (
        '#!/bin/sh\nprintf "/scratch/user\\n  %s  100  150  -  1  10  11  -\\n" "${USED:-0}"\n'
        "echo 'uid 1 is using default block quota setting'\n"
    )
    local = host_environment(
        work / "tools",
        {"pixi": pixi, "docker": TRUE, "squeue": squeue, "lfs": lfs},
        GENESIS_POLL_SECONDS="0.2",
    )
    workspace = work / "workspace"
    samples = [f"s{n}" for n in range(1, 6)]

    def sheet(name: str) -> Path:
        path = work / f"{name}.tsv"
        path.write_text("sample_id\tcontrol_sample\n" + "".join(f"{s}\t-\n" for s in samples))
        return path

    def command(path: Path, *arguments: str) -> list[str]:
        return [str(ROOT / "scripts/run-pipeline.sh"), "-w", str(workspace), "-R",
                str(work / "refs"), "--chunk-size", "1", *arguments, str(path)]  # fmt: skip

    def launch(path: Path, *arguments: str, **variables: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            command(path, *arguments), env={**local, **variables}, cwd=work,
            capture_output=True, text=True, timeout=60,
        )  # fmt: skip

    def ran(name: str) -> list[tuple[str, str, str]]:
        """The runs of the run named name: (part, references only, worker), in order."""
        prefix = f"{work.name}/{name}/"
        if not runs.exists():
            return []
        return [
            (run.removeprefix(prefix), refs, worker)
            for run, refs, worker in (line.split("\t") for line in runs.read_text().splitlines())
            if run.startswith(prefix)
        ]

    def chunks(name: str) -> Path:
        return workspace / work.name / name / "chunks"

    parts = [f"part-000{n}" for n in range(1, 6)]
    label = ["--worker-label", "L"]

    # Split first, as submit-pipeline.sh does; then two workers at once share the chunks: one
    # builds the references, once, while the other waits; each chunk runs exactly once.
    both = sheet("both")
    result = launch(both, "--split-only")
    assert result.returncode == 0 and result.stdout.splitlines()[-1] == "5", result
    processes = [
        subprocess.Popen(
            command(both, "--worker", str(number)),
            env={**local, "WORKER": str(number), "DELAY": "0.2"},
            cwd=work,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )  # fmt: skip
        for number in (1, 2)
    ]
    outputs = [process.communicate(timeout=60) for process in processes]
    assert [process.returncode for process in processes] == [0, 0], outputs
    references = [run for run in ran("both") if run[0] == "references"]
    assert len(references) == 1 and references[0][1] == "true", ran("both")
    chunk_runs = sorted(run[0] for run in ran("both") if run[0] != "references")
    assert chunk_runs == parts, ran("both")
    # The worker that did not build the references waited for it, and both ran chunks.
    builder = references[0][2]
    waiter = "2" if builder == "1" else "1"
    assert f"Worker {waiter} waits for worker {builder}" in outputs[int(waiter) - 1][0], outputs
    assert all((chunks("both") / f"{part}.done").exists() for part in parts)
    assert (chunks("both") / "references.done").exists()
    assert any("All 5 chunks of" in output for output, _ in outputs), outputs

    # Stopped during a chunk, worker 3 keeps its claim. Worker 4 leaves it while worker 3's job
    # runs, runs the rest, and finds nothing left; worker 3 then resumes its own chunk. Each
    # worker's progress file lists the chunks it finished.
    own = sheet("own")
    assert launch(own, "--split-only", *label).returncode == 0
    process = subprocess.Popen(
        command(own, "--worker", "3", *label),
        env={**local, "WORKER": "3", "SLOW_RUN": f"{work.name}/own/part-0001"}, cwd=work,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )  # fmt: skip
    wait_for_file(started, timeout=30.0)
    process.send_signal(signal.SIGTERM)
    _, errors = process.communicate(timeout=30)
    assert process.returncode == 143, (process.returncode, errors)
    assert "Worker 3 stopped during chunk part-0001" in errors, errors
    assert not (chunks("own") / "part-0001.done").exists()
    progress = work / "progress-4.txt"
    result = launch(
        own, "--worker", "4", *label, WORKER="4", SQUEUE="L-w03|RUNNING\\nother|RUNNING\\n",
        GENESIS_PROGRESS_FILE=str(progress),
    )  # fmt: skip
    assert result.returncode == 0, result
    assert "no chunk left to claim; 4 of 5 chunks are done" in result.stdout, result.stdout
    assert progress.read_text().splitlines() == parts[1:], progress.read_text()
    # run-status.sh shows each chunk, the references run, and the worker jobs (ignoring other
    # labels that only share a prefix, like L-whole-w01).
    status = subprocess.run(
        [str(ROOT / "scripts/run-status.sh"), str(chunks("own").parent)],
        env={**local, "SQUEUE": "L-w03|PENDING|77\\nL-whole-w01|RUNNING|99\\nother|RUNNING|5\\n"},
        capture_output=True, text=True,
    )  # fmt: skip
    assert status.returncode == 0, status
    lines = status.stdout.splitlines()
    assert lines[0].endswith("own: 5 chunks, 5 samples") and lines[1] == "References: done", lines
    assert lines[2].split() == ["part-0001", "claimed", "worker", "3", "(PENDING", "77)"], lines
    assert lines[3].split() == ["part-0002", "done", "worker", "4"], lines
    assert "4 done, 0 failed, 1 claimed, 0 waiting" in lines, lines
    assert lines[-1].split() == ["L-w03", "PENDING", "job", "77"], lines
    assert "L-whole-w01" not in status.stdout, status.stdout
    # Resuming its own claim advances the generation (g1 -> g2) so a racing adopter cannot run it.
    result = launch(own, "--worker", "3", *label, WORKER="3", SQUEUE="L-w04|PENDING\\n")
    assert result.returncode == 0 and "All 5 chunks" in result.stdout, result
    assert ran("own")[-1] == ("part-0001", "false", "3"), ran("own")
    assert os.readlink(chunks("own") / "part-0001.claim" / "g2") == "3"

    # A chunk claimed by a worker whose job is not running (here, pending after preemption) is
    # adopted; the worker whose claim it was finds nothing left.
    adopt = sheet("adopt")
    assert launch(adopt, "--split-only").returncode == 0
    started.unlink()
    process = subprocess.Popen(
        command(adopt, "--worker", "3", *label),
        env={**local, "WORKER": "3", "SLOW_RUN": f"{work.name}/adopt/part-0001"}, cwd=work,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )  # fmt: skip
    wait_for_file(started, timeout=30.0)
    process.send_signal(signal.SIGTERM)
    assert process.wait(timeout=30) == 143
    result = launch(adopt, "--worker", "4", *label, WORKER="4", SQUEUE="L-w03|PENDING\\n")
    assert result.returncode == 0 and "All 5 chunks" in result.stdout, result
    assert "Worker 4 resumes chunk part-0001, claimed by worker 3" in result.stdout, result.stdout
    assert ran("adopt")[-5] == ("part-0001", "false", "4"), ran("adopt")
    count = len(ran("adopt"))
    result = launch(adopt, "--worker", "3", *label, WORKER="3")
    assert result.returncode == 0 and len(ran("adopt")) == count, (result, ran("adopt"))

    # A failed chunk stops only its worker; others skip it. Prepared again (--split-only), the
    # run's workers retry it.
    failing = sheet("failing")
    assert launch(failing, "--split-only").returncode == 0
    result = launch(
        failing, "--worker", "1", *label, WORKER="1", FAIL_RUNS=f"{work.name}/failing/part-0002"
    )
    assert result.returncode == 1, result
    assert "Chunk part-0002 failed (exit status 1); worker 1 stops" in result.stderr, result
    assert (chunks("failing") / "part-0002.failed").read_text() == "1\n"
    result = launch(failing, "--worker", "2", *label, WORKER="2")
    assert result.returncode == 0, result
    assert "4 of 5 chunks are done" in result.stdout, result.stdout
    assert "part-0002" not in [run[0] for run in ran("failing") if run[2] == "2"], ran("failing")
    assert launch(failing, "--split-only").returncode == 0
    assert not (chunks("failing") / "part-0002.failed").exists()
    result = launch(failing, "--worker", "2", *label, WORKER="2")
    assert result.returncode == 0 and "All 5 chunks" in result.stdout, result
    assert ran("failing")[-1] == ("part-0002", "false", "2"), ran("failing")

    # Once split (--split-only), a worker reuses chunks/plan.tsv without re-running split-sheet.py,
    # so editing the upstream sheet while workers wait in the queue does not fail them.
    changed = sheet("changed")
    assert launch(changed, "--split-only").returncode == 0
    changed.write_text(changed.read_text() + "extra_sample\n")
    result = launch(changed, "--worker", "1", *label, WORKER="1")
    assert result.returncode == 0 and "All 5 chunks" in result.stdout, result
    assert [run[0] for run in ran("changed") if run[1] == "false"] == parts, ran("changed")

    # A failed references run stops its worker and the others; prepared again, a waiting worker
    # takes over the lock of the worker whose job is not running.
    refs = sheet("refs")
    assert launch(refs, "--split-only").returncode == 0
    result = launch(refs, "--worker", "1", *label, FAIL_RUNS=f"{work.name}/refs/references")
    assert result.returncode == 1 and "The references run failed" in result.stderr, result
    assert ran("refs") == [("references", "true", "")], ran("refs")
    result = launch(refs, "--worker", "2", *label)
    assert result.returncode == 1 and "references run" in result.stderr, result
    assert launch(refs, "--split-only").returncode == 0
    result = launch(refs, "--worker", "2", *label, WORKER="2", SQUEUE="L-w01|PENDING\\n")
    assert result.returncode == 0 and "All 5 chunks" in result.stdout, result
    assert ran("refs")[1] == ("references", "true", "2"), ran("refs")

    # While the lock's worker runs, the others wait for its references run to finish.
    waiting = sheet("waiting")
    assert launch(waiting, "--split-only").returncode == 0
    lock = chunks("waiting") / "references.lock"
    lock.mkdir()
    (lock / "g1").symlink_to("1")
    process = subprocess.Popen(
        command(waiting, "--worker", "2", *label),
        env={**local, "WORKER": "2", "SQUEUE": "L-w01|RUNNING\\n"}, cwd=work,
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )  # fmt: skip
    time.sleep(0.4)
    assert process.poll() is None and not ran("waiting"), ran("waiting")
    (chunks("waiting") / "references.done").touch()
    output, errors = process.communicate(timeout=30)
    assert process.returncode == 0 and "All 5 chunks" in output, (output, errors)
    assert "Worker 2 waits for worker 1 to build or check the references" in output, output
    assert [run[0] for run in ran("waiting")] == parts, ran("waiting")

    # Scratch at least --scratch-limit full: the worker claims nothing and stops with 75, to be
    # submitted again; signalled while waiting on scratch, it exits 143 (not 75); below it, runs.
    full = sheet("full")
    assert launch(full, "--split-only").returncode == 0
    result = launch(
        full, "--worker", "1", "--scratch-limit", "80", USED="85",
        GENESIS_SCRATCH_WAIT_SECONDS="0",
    )  # fmt: skip
    assert result.returncode == 75, result
    assert "Scratch stayed at least 80% full" in result.stderr, result.stderr
    assert [run[0] for run in ran("full")] == ["references"], ran("full")
    assert not list(chunks("full").glob("*.claim"))
    waiter_proc = subprocess.Popen(
        command(full, "--worker", "1", "--scratch-limit", "80"),
        env={**local, "USED": "85", "GENESIS_SCRATCH_POLL_SECONDS": "10",
             "GENESIS_SCRATCH_WAIT_SECONDS": "30"},
        cwd=work, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )  # fmt: skip
    time.sleep(0.3)
    waiter_proc.send_signal(signal.SIGTERM)
    _, waiter_err = waiter_proc.communicate(timeout=30)
    assert waiter_proc.returncode == 143, (waiter_proc.returncode, waiter_err)
    assert not list(chunks("full").glob("*.claim"))
    result = launch(full, "--worker", "1", "--scratch-limit", "80", USED="79")
    assert result.returncode == 0 and "All 5 chunks" in result.stdout, result

    # Refuses a different --worker-label while jobs with the old label exist.
    mismatch = sheet("mismatch")
    assert launch(mismatch, "--split-only", "--worker-label", "OLD").returncode == 0
    refused_label = launch(
        mismatch, "--split-only", "--worker-label", "NEW", SQUEUE="OLD-w01|RUNNING\\n"
    )
    assert (
        refused_label.returncode == 2
        and "already has active worker label OLD" in refused_label.stderr
    )

    for arguments, message in [
        (("--worker", "0"), "number from 1"),
        (("--worker", "x"), "number from 1"),
        (("--scratch-limit", "101"), "percentage"),
    ]:
        refused = launch(both, *arguments)
        assert refused.returncode == 2 and message in refused.stderr, (arguments, refused)

    # Existing completed outputs under publish_base skip already-finished samples before chunking
    # (even when the sheet fits in one chunk and work/ was deleted).
    inc = work / "inc.tsv"
    inc.write_text(
        "sample_id\tspecies\tcontrol_sample\ns1\tZea_mays\t-\ns2\tZea_mays\t-\ns3\tZea_mays\t-\n"
    )
    persist = work / "persist_inc"
    for done_id in ("s1", "s2"):
        out_dir = persist / work.name / "inc" / "output" / "Zea_mays" / done_id
        out_dir.mkdir(parents=True)
        (out_dir / f"{done_id}.cpm.bw").write_text("ok\n")
    res = subprocess.run(
        [
            str(ROOT / "scripts/run-pipeline.sh"),
            "-w", str(workspace),
            "-P", str(persist),
            "-R", str(work / "refs"),
            "--chunk-size", "10",
            str(inc),
        ],
        env=local, cwd=work, capture_output=True, text=True, timeout=60,
    )  # fmt: skip
    assert res.returncode == 0, res
    inc_chunks = workspace / work.name / "inc" / "chunks"
    assert (inc_chunks / "part-0001.tsv").read_text().splitlines() == [
        "sample_id\tspecies\tcontrol_sample",
        "s3\tZea_mays\t-",
    ]
    assert (inc_chunks / "part-0001.done").exists()
    # Once s3 also has completed outputs and a fresh sheet is run, nothing runs.
    out_s3 = persist / work.name / "inc" / "part-0001" / "output" / "Zea_mays" / "s3"
    out_s3.mkdir(parents=True)
    (out_s3 / "s3.cpm.bw").write_text("ok\n")
    inc_all_done = work / "inc_all_done.tsv"
    inc_all_done.write_text(inc.read_text())
    res_done = subprocess.run(
        [
            str(ROOT / "scripts/run-pipeline.sh"),
            "-w", str(workspace),
            "-P", str(persist),
            "-R", str(work / "refs"),
            "-n", f"{work.name}/inc",
            "--chunk-size", "10",
            str(inc_all_done),
        ],
        env=local, cwd=work, capture_output=True, text=True, timeout=60,
    )  # fmt: skip
    assert res_done.returncode == 0, res_done
    assert len([r for r in ran("inc") if r[0] == "part-0001"]) == 1, ran("inc")
    # Gzipped local sheet: default run_name strips .tsv.gz and chunking does not use raw wc -l.
    gz_sheet = work / "gzsheet.tsv.gz"
    gz_sheet.write_bytes(
        gzip.compress(
            b"sample_id\tspecies\tcontrol_sample\n"
            b"g1\tZea_mays\t-\ng2\tZea_mays\t-\ng3\tZea_mays\t-\n"
        )
    )
    res_gz = subprocess.run(
        [
            str(ROOT / "scripts/run-pipeline.sh"),
            "-w", str(workspace),
            "-R", str(work / "refs"),
            "--chunk-size", "2",
            str(gz_sheet),
        ],
        env=local, cwd=work, capture_output=True, text=True, timeout=60,
    )  # fmt: skip
    assert res_gz.returncode == 0 and "All 2 chunks" in res_gz.stdout, res_gz
    assert (workspace / work.name / "gzsheet/chunks/part-0002.tsv").read_text().splitlines() == [
        "sample_id\tspecies\tcontrol_sample",
        "g3\tZea_mays\t-",
    ]


def check_submit_pipeline(work: Path) -> None:
    """submit-pipeline.sh queues run-pipeline.sh, its arguments unchanged, with site settings."""
    work.mkdir(parents=True)
    sbatch_arguments, script, pulls = (
        work / "sbatch.txt",
        work / "script.sh",
        work / "pulls.txt",
    )
    recorded = work / "pixi.txt"
    sbatch = f"#!/bin/sh\nprintf '%s\\n' \"$@\" > '{sbatch_arguments}'\ncat > '{script}'\necho 42\n"
    # podman-hpc lists the images in squashed.txt as squashed and records every pull.
    squashed = work / "squashed.txt"
    podman = (
        f"#!/bin/sh\nif [ \"$1\" = images ]; then cat '{squashed}' 2>/dev/null; exit 0; fi\n"
        f"echo \"$@\" >> '{pulls}'\n"
    )
    # pixi records what it would run and the environment it would run it in.
    pixi = (
        "#!/bin/sh\n{ printf '%s\\n' \"$@\"; env | "
        f"grep -E '^(SLURM_|NXF_|GENESIS_)' | sort; }} > '{recorded}'\n"
    )
    sheet = work / "my sheet.tsv"
    sheet.write_text("sample_id\n")
    images = sum("_IMAGE=" in line for line in (ROOT / "conf/genesis-images.lock").open())

    def submit(environment: dict[str, str], *arguments: str) -> subprocess.CompletedProcess[str]:
        command = [
            str(ROOT / "scripts/submit-pipeline.sh"),
            "-L",
            str(work / "logs"),
            *arguments,
        ]
        # Run folders go in this test's $SCRATCH/workspace, never the checkout's.
        environment = {**environment, "SCRATCH": str(work / "scratch")}
        return subprocess.run(command, env=environment, cwd=work, capture_output=True, text=True)

    def options() -> list[str]:
        return sbatch_arguments.read_text().splitlines()

    tools = {
        "sbatch": sbatch,
        "podman-hpc": podman,
        "pixi": pixi,
        "sacctmgr": account("m1"),
    }
    nersc = host_environment(work / "nersc", tools, "perlmutter", CFS=str(work / "cfs"))
    run = ["-p", "nersc,test", "-R", str(work / "refs"), str(sheet), "-resume"]
    result = submit(nersc, "-T", "01:00:00", "-M", "4G", *run)
    assert result.returncode == 0, result
    assert "job 42" in result.stdout, result.stdout
    for option in ["--qos=shared", "--constraint=cpu", "--time=01:00:00", "--mem=4G"]:
        assert option in options(), (option, options())
    for option in [
        "--no-requeue",
        "--signal=B:TERM@120",
        f"--job-name=genesis-{work.name}-my sheet",
        f"--output={work}/logs/genesis-{work.name}-my sheet-%j.out",
    ]:
        assert option in options(), (option, options())
    assert not any(option.startswith(("--dependency", "--comment")) for option in options())
    # The job runs where the command ran (compared resolved: macOS temporary folders are symlinks).
    (chdir,) = [option for option in options() if option.startswith("--chdir=")]
    assert Path(chdir.removeprefix("--chdir=")).resolve() == work.resolve(), chdir
    # Every pinned image is pulled before submitting, on the login node, and not again in the job.
    assert len(pulls.read_text().splitlines()) == images, pulls.read_text()
    text = script.read_text()
    assert "export GENESIS_IMAGES_PULLED=1" in text and "-Xmx3g" in text, text
    # The job: run-pipeline.sh gets the arguments unchanged, and Slurm settings of this job, except
    # SLURM_CONF, do not reach the tasks Nextflow submits.
    slurm = {
        "SLURM_JOB_ID": "42",
        "SLURM_MEM_PER_NODE": "4096",
        "SLURM_CONF": "/etc/slurm.conf",
    }
    job_environment = {**nersc, **slurm, "SCRATCH": str(work / "scratch")}
    job = subprocess.run(
        ["bash", str(script)],
        env=job_environment,
        cwd=work,
        capture_output=True,
        text=True,
    )
    assert job.returncode == 0, job
    lines = recorded.read_text().splitlines()
    assert lines[lines.index("--input") + 1] == str(sheet), lines
    assert "-resume" in lines and "nersc,test" in lines, lines
    # The default persist folder, from the account sacctmgr reports, reaches Nextflow too.
    user = os.environ.get("USER", "user")
    assert lines[lines.index("--persist_dir") + 1] == str(work / "cfs" / "m1" / user / "runs"), (
        lines
    )
    assert "SLURM_CONF=/etc/slurm.conf" in lines, lines
    assert not any(line.startswith(("SLURM_JOB_ID=", "SLURM_MEM_PER_NODE=")) for line in lines)
    # The heap comes first, so NXF_OPTS already set (e.g. by the checks) can override it.
    assert "NXF_ANSI_LOG=false" in lines, lines
    assert any(line.startswith("NXF_OPTS=-Xmx3g") for line in lines), lines
    assert len(pulls.read_text().splitlines()) == images, "the job pulled images again"
    # Images already squashed are not pulled again; one only pulled (not squashed) is.
    pinned = [
        line.strip().split("=", 1)[1]
        for line in (ROOT / "conf/genesis-images.lock").open()
        if "_IMAGE=" in line
    ]
    squashed.write_text(
        "".join(f"docker.io/{image} true\n" for image in pinned[1:])
        + f"docker.io/{pinned[0]} false\n"
    )
    pulls.unlink()
    assert submit(nersc, *run).returncode == 0
    assert pulls.read_text().splitlines() == [f"pull docker.io/{pinned[0]}"], pulls.read_text()
    # NERSC's workflow QOS runs on its own nodes.
    assert submit(nersc, "-Q", "workflow", *run).returncode == 0
    assert "--qos=workflow" in options() and "--constraint=cron" in options(), options()
    # A serial group shares one Slurm name and singleton, so one runs at a time; the run keeps
    # its own name for the log (a literal % escaped for Slurm) and as the job's comment.
    result = submit(nersc, "-S", "batch-1", "-J", "run%1", *run)
    assert result.returncode == 0, result
    for option in [
        "--job-name=genesis-serial-batch-1",
        "--dependency=singleton",
        "--comment=run%1",
        f"--output={work}/logs/run%%1-%j.out",
    ]:
        assert option in options(), (option, options())
    assert "squeue --me -n genesis-serial-batch-1" in result.stdout, result.stdout
    bad_group = submit(nersc, "-S", "two words", *run)
    assert bad_group.returncode == 2 and "Serial group" in bad_group.stderr, bad_group

    # Sherlock: a partition, normal unless given; no images to pull.
    sherlock_tools = {"sbatch": sbatch, "pixi": pixi, "apptainer": TRUE}
    sherlock = host_environment(work / "sherlock", sherlock_tools)
    pulls.unlink()
    assert submit(sherlock, str(sheet)).returncode == 0
    assert "--partition=normal" in options() and not pulls.exists(), options()
    assert submit(sherlock, "-Q", "owners", "--", str(sheet)).returncode == 0
    assert "--partition=owners" in options(), options()

    # Without a Slurm profile there is nothing to submit to.
    local = submit(host_environment(work / "local", {"docker": TRUE}), str(sheet))
    assert local.returncode == 2 and "needs a Slurm profile" in local.stderr, local

    # A run that succeeds is summarized, then its work folder deleted, by run-pipeline.sh in the
    # job; a failed one keeps its work folder for -resume and is not summarized. With sherlock
    # and no $OAK, output stays in the run folder.
    reporting_pixi = """#!/bin/sh
while [ $# -gt 0 ]; do
    case "$1" in --workspace) w=$2 ;; --run_name) r=$2 ;; --persist_dir) p=$2 ;; esac
    shift
done
publish="${p:+$p/$r}"
publish="${publish:-$w/$r}"
mkdir -p "$publish/trace" "$w/$r/work/ab/cdef1234"
trace="$publish/trace/execution_trace_2026-11-30_10-05-03.txt"
printf 'hash\\tnative_id\\tstatus\\trealtime\\t%%cpu\\tpeak_rss\\twchar\\n' > "$trace"
printf 'ab/cdef12\\t1\\tCOMPLETED\\t1h\\t100%%\\t1 GB\\t1 GB\\n' >> "$trace"
printf '#SBATCH -c 1\\n#SBATCH --mem 2048M\\n' > "$w/$r/work/ab/cdef1234/.command.run"
echo "  publish_base   : $publish"
exit "${EXIT:-0}"
"""
    reporting = host_environment(
        work / "reporting", {"sbatch": sbatch, "pixi": reporting_pixi, "apptainer": TRUE}
    )
    assert submit(reporting, "-R", str(work / "refs"), str(sheet)).returncode == 0
    log = work / f"logs/genesis-{work.name}-my sheet-7.out"
    run_folder = work / "scratch/workspace" / work.name / "my sheet"
    summary = run_folder / "resources_2026-11-30_10-05-03.tsv"
    for status in (3, 0):
        with log.open("w") as stream:
            job = subprocess.run(
                ["bash", str(script)],
                env={**reporting, "SLURM_JOB_ID": "7", "EXIT": str(status),
                     "SCRATCH": str(work / "scratch")},
                cwd=work, stdout=stream, stderr=subprocess.PIPE, text=True,
            )  # fmt: skip
        assert job.returncode == status, job.stderr
        # Named with the trace files' timestamp.
        assert summary.exists() == (status == 0), (status, log.read_text())
        assert (run_folder / "work").exists() == (status != 0), (status, log.read_text())
    summary_lines = summary.read_text().splitlines()
    assert "cpu-hours\t1.000" in summary_lines and "node-hours\tnan" in summary_lines
    assert f"Deleted the work folder {run_folder}/work" in log.read_text(), log.read_text()

    # A whole node (-N): the node profile added to the run's, other arguments unchanged, regular
    # unless -Q says otherwise, 12-hour default walltime for faster backfill, and more warning
    # before the walltime; no CPU or memory request.
    result = submit(nersc, "-N", *run)
    assert result.returncode == 0 and "a whole node" in result.stdout, result
    for option in [
        "--qos=regular", "--constraint=cpu", "--nodes=1", "--exclusive", "--no-requeue",
        "--time=12:00:00", "--signal=B:TERM@300",
    ]:  # fmt: skip
        assert option in options(), (option, options())
    assert not any(option.startswith(("--cpus-per-task", "--mem")) for option in options())
    # Explicit -T overrides the 12-hour whole-node default; non-node jobs keep the 48-hour default.
    assert submit(nersc, "-N", "-T", "24:00:00", *run).returncode == 0
    assert "--time=24:00:00" in options(), options()
    assert submit(nersc, *run).returncode == 0
    assert "--time=2-00:00:00" in options(), options()
    # Re-run default -N so script/options below reflect the default whole-node job.
    assert submit(nersc, "-N", *run).returncode == 0
    # Without the backslashes that %q may put before commas.
    text = script.read_text().replace("\\", "")
    assert "-p nersc,test,node" in text and "-Xmx8g" in text, text
    # One resubmission by default.
    assert "resubmits=${GENESIS_RESUBMITS:-1}" in text, text
    result = submit(nersc, "-N", "-Q", "preempt", "-p", "nersc", "--chunk-size", "5", str(sheet))
    assert result.returncode == 0 and "--qos=preempt" in options(), (result, options())
    text = script.read_text().replace("\\", "")
    assert "-p nersc,node --chunk-size 5" in text, text
    # Without -p, the host's profile, with node added.
    assert submit(nersc, "-N", "-R", str(work / "refs"), str(sheet)).returncode == 0
    text = script.read_text().replace("\\", "")
    assert "-p nersc,node -R" in text, text
    for arguments, message in [
        (("-N", "-M", "4G"), "drop -C and -M"),
        (("-N", "-C", "4"), "drop -C and -M"),
        (("-N", "-Q", "shared"), "QOS of whole nodes"),
        (("--resubmit", "two"), "whole number"),
    ]:
        refused = submit(nersc, *arguments, *run)
        assert refused.returncode == 2 and message in refused.stderr, (arguments, refused)
    # Elsewhere, the partition's whole node with all its memory.
    stand_in(work / "sherlock", "pixi", pixi)
    assert submit(sherlock, "-N", "-R", str(work / "refs"), str(sheet)).returncode == 0
    for option in ["--partition=normal", "--nodes=1", "--exclusive", "--mem=0"]:
        assert option in options(), (option, options())

    # Slurm's SIGTERM before the walltime reaches Nextflow, and the job waits for its cleanup.
    # Out of time (squeue reports the time left as about Slurm's warning, 2 minutes), the job
    # submits itself again to resume the run once it ends, passing on one fewer resubmission;
    # cancelled with more time left, it does not.
    marker, ready, resubmitted = work / "cleaned-up", work / "ready", work / "resubmitted.txt"
    # Stopped, the run exits with TERM_STATUS: 143, or 0 for a run that finished meanwhile.
    slow_pixi = (
        "#!/bin/bash\n"
        f'trap \'kill "$sleeper" 2>/dev/null; sleep 0.25; touch "{marker}"; '
        "exit ${TERM_STATUS:-143}' TERM\n"
        "sleep 30 &\n"
        "sleeper=$!\n"
        f'touch "{ready}"\n'
        'wait "$sleeper"\n'
    )
    stand_in(work / "sherlock", "pixi", slow_pixi)
    assert submit(sherlock, "--resubmit", "2", "-R", str(work / "refs"), str(sheet)).returncode == 0
    # No line continuations, which bash 4.4 (Perlmutter's) garbles in the job script's text.
    assert "\\\n" not in script.read_text(), script.read_text()
    # squeue reports the time left as LEFT, and the preemption time as PREEMPTED, or N/A.
    cancelled = work / "cancelled.txt"
    job_tools = {
        "squeue": (
            '#!/bin/sh\ncase "$*" in *PreemptTime*) echo "${PREEMPTED:-N/A}" ;; '
            '*) echo "$LEFT" ;; esac\n'
        ),
        "sbatch": (
            f'#!/bin/sh\n{{ echo "GENESIS_RESUBMITS=$GENESIS_RESUBMITS"; printf \'%s\\n\' "$@"; }}'
            f" >> '{resubmitted}'\necho 43\n"
        ),
        "scancel": f"#!/bin/sh\necho \"$@\" >> '{cancelled}'\n",
    }
    job_environment = host_environment(work / "job-tools", job_tools)
    job_environment["PATH"] = f"{work / 'job-tools'}:{sherlock['PATH']}"
    for left, again in (("1:30", True), ("10:00", False), ("1:02:00", False)):
        marker.unlink(missing_ok=True)
        ready.unlink(missing_ok=True)
        resubmitted.unlink(missing_ok=True)
        job_process = subprocess.Popen(
            ["bash", str(script)],
            env={**job_environment, "SCRATCH": str(work / "scratch"), "SLURM_JOB_ID": "7",
                 "LEFT": left},
            cwd=work, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
        )  # fmt: skip
        wait_for_file(ready)
        job_process.send_signal(signal.SIGTERM)
        status = job_process.wait(timeout=30)
        assert status == 143 and marker.exists(), (left, status, marker.exists())
        assert resubmitted.exists() == again, left
    ready.unlink(missing_ok=True)
    job_process = subprocess.Popen(
        ["bash", str(script)],
        env={**job_environment, "SCRATCH": str(work / "scratch"), "SLURM_JOB_ID": "7",
             "LEFT": "1:30"},
        cwd=work, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
    )  # fmt: skip
    wait_for_file(ready)
    job_process.send_signal(signal.SIGTERM)
    output, _ = job_process.communicate(timeout=30)
    assert "submitted job 43 to resume the run" in output, output
    resubmission = resubmitted.read_text().splitlines()
    assert resubmission[0] == "GENESIS_RESUBMITS=1", resubmission
    for option in ["--dependency=afterany:7", "--partition=normal", "--signal=B:TERM@120"]:
        assert option in resubmission, (option, resubmission)
    assert resubmission[-1] == str(script), resubmission
    # The last resubmission allowed submits no more.
    resubmitted.unlink()
    ready.unlink(missing_ok=True)
    job_process = subprocess.Popen(
        ["bash", str(script)],
        env={**job_environment, "SCRATCH": str(work / "scratch"), "SLURM_JOB_ID": "8",
             "LEFT": "1:30", "GENESIS_RESUBMITS": "0"},
        cwd=work, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )  # fmt: skip
    wait_for_file(ready)
    job_process.send_signal(signal.SIGTERM)
    assert job_process.wait(timeout=30) == 143 and not resubmitted.exists()

    def preempt(**variables: str) -> tuple[int, str]:
        """Run the job script, preempted: squeue reports a preemption time and the grace time."""
        marker.unlink(missing_ok=True)
        ready.unlink(missing_ok=True)
        resubmitted.unlink(missing_ok=True)
        cancelled.unlink(missing_ok=True)
        process = subprocess.Popen(
            ["bash", str(script)],
            env={**job_environment, "SCRATCH": str(work / "scratch"), "SLURM_JOB_ID": "9",
                 "LEFT": "0:55", "PREEMPTED": "2026-12-17T10:00:00", **variables},
            cwd=work, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
        )  # fmt: skip
        wait_for_file(ready)
        process.send_signal(signal.SIGTERM)
        output, _ = process.communicate(timeout=30)
        return process.returncode, output

    # Preempted, the job submits itself again at once, before the run has stopped, however many
    # times it was preempted: it passes on the walltime resubmissions left, even none, and the
    # time left (the grace time) does not have it submit another.
    status, output = preempt(GENESIS_RESUBMITS="0")
    assert status == 143 and "Preempted: submitted job 43" in output, (status, output)
    resubmission = resubmitted.read_text().splitlines()
    assert resubmission[0] == "GENESIS_RESUBMITS=0", resubmission
    assert "--dependency=afterany:9" in resubmission, resubmission
    assert resubmitted.stat().st_mtime <= marker.stat().st_mtime
    assert not cancelled.exists()
    status, output = preempt(GENESIS_RESUBMITS="2")
    resubmissions = [line for line in resubmitted.read_text().splitlines() if "RESUBMITS" in line]
    assert status == 143 and resubmissions == ["GENESIS_RESUBMITS=2"], (output, resubmissions)
    # A run that finished meanwhile cancels the job submitted to resume it, which would rerun it.
    status, output = preempt(TERM_STATUS="0")
    assert status == 0 and cancelled.read_text().split() == ["43"], (status, output)
    assert "cancelled job 43" in output, output
    stand_in(work / "sherlock", "pixi", pixi)
    # The job is named after the sheet's folder and basename, as the run is, so alike-named
    # sheets of different species are told apart; for a URL too.
    (work / "Zea_mays").mkdir()
    (work / "Zea_mays" / "rna.tsv").write_text("sample_id\n")
    for given, name in (
        ("Zea_mays/rna.tsv", "genesis-Zea_mays-rna"),
        ("https://example.org/sheets/Sorghum_bicolor/rna.tsv", "genesis-Sorghum_bicolor-rna"),
        ("https://example.org/sheets/Sorghum_bicolor/rna.tsv.gz", "genesis-Sorghum_bicolor-rna"),
    ):
        assert submit(nersc, "-p", "nersc,test", "-R", str(work / "refs"), given).returncode == 0
        assert f"--job-name={name}" in options(), (given, options())


def check_submit_workers(work: Path) -> None:
    """submit-pipeline.sh -N splits a long sheet and submits a worker job per chunk, up to
    --simultaneous-chunks; submitted again, it skips the workers queued and retries failures."""
    calls, scripts = work / "calls", work / "scripts"
    calls.mkdir(parents=True)
    scripts.mkdir()
    # sbatch records each call's options and script in order.
    sbatch = (
        f"#!/bin/sh\nn=$(($(ls '{calls}' | wc -l) + 1))\n"
        f"printf '%s\\n' \"$@\" > '{calls}/'$n\ncat > '{scripts}/'$n\necho $((100 + n))\n"
    )
    # pixi runs split-sheet.py with this Python; squeue lists the comments in SQUEUE.
    pixi = (
        "#!/bin/sh\nshift 3\n"
        f'if [ "$1" = python ]; then shift; exec \'{sys.executable}\' "$@"; fi\n'
    )
    tools = {
        "sbatch": sbatch,
        "podman-hpc": "#!/bin/sh\nexit 0\n",
        "pixi": pixi,
        "sacctmgr": account("m1"),
        "squeue": '#!/bin/sh\nprintf "%b" "${SQUEUE:-}"\n',
    }
    nersc = host_environment(work / "nersc", tools, "perlmutter", CFS=str(work / "cfs"))
    sheet = work / "long.tsv"
    sheet.write_text("sample_id\tcontrol_sample\n" + "".join(f"s{n}\t-\n" for n in range(1, 6)))
    small = work / "small.tsv"
    small.write_text("sample_id\tcontrol_sample\ns1\t-\ns2\t-\n")
    logs = work / "logs"

    def submit(*arguments: str, **variables: str) -> subprocess.CompletedProcess[str]:
        for folder in (calls, scripts):
            for path in folder.iterdir():
                path.unlink()
        return subprocess.run(
            [str(ROOT / "scripts/submit-pipeline.sh"), "-L", str(logs), *arguments],
            env={**nersc, "SCRATCH": str(work / "scratch"), **variables}, cwd=work,
            capture_output=True, text=True,
        )  # fmt: skip

    def submitted() -> list[tuple[list[str], str]]:
        return [
            ((calls / str(n)).read_text().splitlines(), (scripts / str(n)).read_text())
            for n in range(1, len(list(calls.iterdir())) + 1)
        ]

    run = ["-p", "nersc", "-R", str(work / "refs"), "--chunk-size", "1"]
    name = f"genesis-{work.name}-long"
    chunks = work / "scratch/workspace" / work.name / "long/chunks"
    result = submit("-N", "--simultaneous-chunks", "3", *run, str(sheet), "-resume")
    assert result.returncode == 0, result
    assert "Submitted 3 of 3 workers for 5 remaining of 5 chunks" in result.stdout, result.stdout
    assert f"run-status.sh {chunks}" in result.stdout, result.stdout
    assert (chunks / "plan.tsv").exists() and (chunks / "worker-label").read_text() == f"{name}\n"
    jobs = submitted()
    assert len(jobs) == 3, jobs
    for number, (options, script) in enumerate(jobs, start=1):
        label = f"{name}-w{number:02d}"
        for option in [
            f"--job-name={label}", f"--comment={label}", f"--output={logs}/{label}-%j.out",
            "--qos=regular", "--nodes=1", "--exclusive", "--no-requeue", "--time=12:00:00",
            "--signal=B:TERM@300",
        ]:  # fmt: skip
            assert option in options, (option, options)
        text = script.replace("\\", "")
        assert f"--worker {number} --worker-label {name} -p nersc,node" in text, text
        assert text.rstrip().endswith('exit "$status"') and "worker_job=true" in text, text
        assert "GENESIS_SIMULTANEOUS_CHUNKS=3" in text, text
        assert "-resume" in text, text
    # Submitted again: workers queued or running (by comment) are left alone, and the chunks that
    # failed are retried.
    (chunks / "part-0004.failed").write_text("1\n")
    result = submit(
        "-N",
        "--simultaneous-chunks",
        "3",
        *run,
        str(sheet),
        SQUEUE=f"202|{name}-w02|{name}-w02\\n205|other|other\\n",
    )
    assert result.returncode == 0, result
    assert "Submitted 2 of 3 workers for 5 remaining of 5 chunks" in result.stdout, result.stdout
    assert "worker 2: already queued or running" in result.stdout, result.stdout
    names = [
        next(option for option in options if option.startswith("--job-name="))
        for options, _ in submitted()
    ]
    assert names == [f"--job-name={name}-w01", f"--job-name={name}-w03"], names
    assert not (chunks / "part-0004.failed").exists()
    # When only 1 chunk remains, only 1 worker is submitted; when all are done, none is submitted.
    for n in range(1, 5):
        (chunks / f"part-000{n}.done").touch()
    result = submit("-N", "--simultaneous-chunks", "3", *run, str(sheet))
    assert result.returncode == 0 and len(submitted()) == 1, (result, submitted())
    assert "Submitted 1 of 1 workers for 1 remaining of 5 chunks" in result.stdout, result.stdout
    (chunks / "part-0005.done").touch()
    (chunks / "references.done").touch()
    result = submit("-N", "--simultaneous-chunks", "3", *run, str(sheet))
    assert result.returncode == 0 and not submitted(), (result, submitted())
    assert "All 5 chunks" in result.stdout and "already done" in result.stdout, result.stdout
    for n in range(1, 6):
        (chunks / f"part-000{n}.done").unlink()
    (chunks / "references.done").unlink()
    # In a whole-node serial group, jobs share --simultaneous-chunks lanes and pick the
    # least-loaded lanes (so idle lanes start immediately instead of blocking behind busy ones).
    result = submit(
        "-N",
        "-S",
        "grp",
        "--simultaneous-chunks",
        "2",
        *run,
        str(sheet),
        SQUEUE="99|genesis-serial-grp-w01|prev-w01\\n",
    )
    assert result.returncode == 0 and "Submitted 2 of 2 workers" in result.stdout, result
    (opts1, script1), (opts2, script2) = submitted()
    assert "--job-name=genesis-serial-grp-w02" in opts1 and "--dependency=singleton" in opts1
    assert "--job-name=genesis-serial-grp-w01" in opts2 and "--dependency=singleton" in opts2
    assert not any("afterany:99" in o for o in (*opts1, *opts2)), (opts1, opts2)
    assert "GENESIS_SERIAL_GROUP=grp" in script1 and "GENESIS_SIMULTANEOUS_CHUNKS=2" in script1
    assert "GENESIS_SLURM_JOB_ID=$job_id" in script1
    # A sheet in one chunk, or one simultaneous chunk, is one job, which is no worker; in a
    # whole-node serial group, it takes the least-loaded lane in 1..simultaneous.
    for arguments in (
        ["-N", "-p", "nersc", "-R", str(work / "refs"), str(small)],
        ["-N", "--simultaneous-chunks", "1", *run, str(sheet)],
    ):
        result = submit(*arguments)
        assert result.returncode == 0 and "a whole node" in result.stdout, (arguments, result)
        ((options, script),) = submitted()
        assert f"{ROOT}/scripts/run-pipeline.sh --worker" not in script, script
        assert "worker_job=false" in script, script
        assert not any(option.startswith("--comment") for option in options), options
    assert (
        submit("-N", "-S", "grp", "-p", "nersc", "-R", str(work / "refs"), str(small)).returncode
        == 0
    )
    ((options, script),) = submitted()
    assert "--job-name=genesis-serial-grp-w01" in options, options
    assert "GENESIS_SERIAL_GROUP=grp" in script and "GENESIS_SIMULTANEOUS_CHUNKS=10" in script
    # With lane w01 already busy, a single-chunk -N -S job takes idle lane w02.
    assert (
        submit(
            "-N",
            "-S",
            "grp",
            "--simultaneous-chunks",
            "2",
            "-p",
            "nersc",
            "-R",
            str(work / "refs"),
            str(small),
            SQUEUE="99|genesis-serial-grp-w01|prev-w01\\n",
        ).returncode
        == 0
    )
    ((options, script),) = submitted()
    assert "--job-name=genesis-serial-grp-w02" in options, options
    assert "GENESIS_SIMULTANEOUS_CHUNKS=2" in script, script
    for arguments, message in [
        (("--simultaneous-chunks", "2"), "needs -N"),
        (("-N", "--simultaneous-chunks", "0"), "number from 1"),
    ]:
        refused = submit(*arguments, *run, str(sheet))
        assert refused.returncode == 2 and message in refused.stderr, (arguments, refused)
        assert not submitted()

    # The worker's job: stopped because scratch stayed full (75), it submits itself again with
    # the resubmissions it had, and ends successfully; stopped at the walltime after finishing a
    # chunk, it submits itself again without using a resubmission.
    result = submit("-N", "--simultaneous-chunks", "2", *run, str(sheet))
    assert result.returncode == 0, result
    ((_, script), _) = submitted()
    stand_in_run = work / "stand-in-run.sh"
    wait_ready = work / "wait-ready"
    stand_in_run.write_text(
        "#!/bin/bash\n"
        'if [ -n "${FINISHED:-}" ]; then echo part-0001 >> "$GENESIS_PROGRESS_FILE"; fi\n'
        'if [ -n "${WAIT:-}" ]; then trap \'kill "$sleeper" 2>/dev/null; exit 143\' TERM; '
        f'sleep 30 & sleeper=$!; touch "{wait_ready}"; wait "$sleeper"; fi\n'
        'exit "${EXIT:-0}"\n'
    )
    stand_in_run.chmod(0o755)
    job = work / "job.sh"
    job.write_text(script.replace(str(ROOT / "scripts/run-pipeline.sh"), str(stand_in_run)))
    resubmitted = work / "resubmitted.txt"
    job_tools = {
        "squeue": '#!/bin/sh\ncase "$*" in *PreemptTime*) echo N/A ;; *) echo "$LEFT" ;; esac\n',
        "sbatch": (
            f'#!/bin/sh\n{{ echo "GENESIS_RESUBMITS=$GENESIS_RESUBMITS"; printf \'%s\\n\' "$@"; }}'
            f" >> '{resubmitted}'\necho 43\n"
        ),
    }
    job_environment = host_environment(work / "job-tools", job_tools)

    def run_job(signalled: bool, **variables: str) -> tuple[int, str]:
        resubmitted.unlink(missing_ok=True)
        wait_ready.unlink(missing_ok=True)
        process = subprocess.Popen(
            ["bash", str(job)],
            env={**job_environment, "SLURM_JOB_ID": "7", "LEFT": "1:30", **variables},
            cwd=work, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
        )  # fmt: skip
        if signalled:
            wait_for_file(wait_ready)
            process.send_signal(signal.SIGTERM)
        output, errors = process.communicate(timeout=30)
        return process.returncode, output + errors

    status, output = run_job(False, EXIT="75", GENESIS_RESUBMITS="1")
    assert status == 0 and "Scratch stayed full: submitted job 43" in output, (status, output)
    lines = resubmitted.read_text().splitlines()
    assert lines[0] == "GENESIS_RESUBMITS=1" and "--dependency=afterany:7" in lines, lines
    assert f"--job-name={name}-w01" in lines, lines
    # Scratch-full resubmission stops once GENESIS_SCRATCH_RESUBMITS reaches 0 with no progress.
    status, output = run_job(False, EXIT="75", GENESIS_RESUBMITS="1", GENESIS_SCRATCH_RESUBMITS="0")
    assert status == 75 and not resubmitted.exists(), (status, output)
    status, output = run_job(
        False, EXIT="75", FINISHED="1", GENESIS_RESUBMITS="1", GENESIS_SCRATCH_RESUBMITS="0"
    )
    assert status == 0 and resubmitted.exists(), (status, output)
    status, output = run_job(True, WAIT="1", FINISHED="1", GENESIS_RESUBMITS="0")
    assert status == 143 and "Out of time: submitted job 43" in output, (status, output)
    assert resubmitted.read_text().splitlines()[0] == "GENESIS_RESUBMITS=0"
    status, output = run_job(True, WAIT="1", GENESIS_RESUBMITS="0")
    assert status == 143 and not resubmitted.exists(), (status, output)


def check_submit_series(work: Path) -> None:
    """submit-series.sh checks a whole series, then queues its runs in order in one serial group."""
    calls, scripts = work / "calls", work / "scripts"
    calls.mkdir(parents=True)
    scripts.mkdir()
    # sbatch records each call's options and script in order; FAIL_AT makes that call fail.
    sbatch = (
        f"#!/bin/sh\nn=$(($(ls '{calls}' | wc -l) + 1))\n"
        '[ "$n" = "${FAIL_AT:-}" ] && exit 1\n'
        f"printf '%s\\n' \"$@\" > '{calls}/'$n\ncat > '{scripts}/'$n\necho $((100 + n))\n"
    )
    sherlock = host_environment(work / "tools", {"sbatch": sbatch, "pixi": TRUE, "apptainer": TRUE})
    (work / "Zea_mays").mkdir()
    (work / "Zea_mays" / "rna.tsv").write_text("sample_id\n")
    (work / "tss sheet.tsv").write_text("sample_id\n")

    def series(text: str, *arguments: str, **variables: str) -> subprocess.CompletedProcess[str]:
        for folder in (calls, scripts):
            for path in folder.iterdir():
                path.unlink()
        (work / "my-series.tsv").write_text(text)
        return subprocess.run(
            [str(ROOT / "scripts/submit-series.sh"), *arguments],
            env={**sherlock, **variables}, cwd=work, capture_output=True, text=True,
        )  # fmt: skip

    def submitted() -> list[tuple[list[str], str]]:
        return [
            ((calls / str(n)).read_text().splitlines(), (scripts / str(n)).read_text())
            for n in range(1, len(list(calls.iterdir())) + 1)
        ]

    # A header, comments, blank lines and Windows line endings are skipped; each run keeps its
    # own name, and the arguments after the file reach every run.
    text = (
        "workflow\tsample_sheet\n# Maize first\nrna-seq\tZea_mays/rna.tsv\r\n\n"
        "tss-seq\ttss sheet.tsv\n"
    )
    logs = str(work / "logs")
    result = series(text, "my-series.tsv", "-T", "01:00:00", "-L", logs, "-R", "/refs")
    assert result.returncode == 0, result
    assert "Queued 2 runs in serial group my-series" in result.stdout, result.stdout
    runs = submitted()
    assert len(runs) == 2, runs
    for (options, script), workflow, name in zip(
        runs,
        ("rna-seq", "tss-seq"),
        ("genesis-Zea_mays-rna", f"genesis-{work.name}-tss sheet"),
        strict=True,
    ):
        for option in [
            "--job-name=genesis-serial-my-series",
            "--dependency=singleton",
            f"--comment={name}",
            f"--output={logs}/{name}-%j.out",
            "--time=01:00:00",
            "--partition=normal",
        ]:
            assert option in options, (option, options)
        assert f"--workflow {workflow}" in script and "-R /refs" in script, script
    assert "Zea_mays/rna.tsv" in runs[0][1] and "tss\\ sheet.tsv" in runs[1][1], runs
    manifest = work / "logs" / "series-my-series.tsv"
    assert manifest.is_file(), manifest
    manifest_text = manifest.read_text()
    assert "# genesis-series-manifest\tv1" in manifest_text, manifest_text
    assert "# group\tmy-series" in manifest_text, manifest_text
    assert f"# log_dir\t{logs}" in manifest_text, manifest_text
    assert "rna-seq\t" in manifest_text and "\tZea_mays/rna\tgenesis-Zea_mays-rna" in manifest_text
    assert "tss-seq\t" in manifest_text and f"\t{work.name}/tss sheet\t" in manifest_text
    assert "pixi run series-status my-series --watch" in result.stdout, result.stdout

    # -S names the group, and submitting another run into the same group appends to the manifest.
    result = series("rna-seq\tZea_mays/rna.tsv\n", "-S", "maize", "my-series.tsv", "-L", logs)
    assert result.returncode == 0, result
    assert "--job-name=genesis-serial-maize" in submitted()[0][0], submitted()
    result = series("tss-seq\ttss sheet.tsv\n", "-S", "maize", "my-series.tsv", "-L", logs)
    assert result.returncode == 0, result
    maize_manifest = (work / "logs" / "series-maize.tsv").read_text()
    assert "Zea_mays/rna" in maize_manifest and f"{work.name}/tss sheet" in maize_manifest

    # Options passed after -- (-w, -P, -L) are still captured for the series manifest.
    after_dash_logs = work / "after-dash-logs"
    after_dash_ws = work / "after-dash-ws"
    after_dash_persist = work / "after-dash-persist"
    result = series(
        "rna-seq\tZea_mays/rna.tsv\n",
        "-S",
        "afterdash",
        "my-series.tsv",
        "-L",
        str(after_dash_logs),
        "--",
        "-w",
        str(after_dash_ws),
        "-P",
        str(after_dash_persist),
    )
    assert result.returncode == 0, result
    after_dash_manifest = (after_dash_logs / "series-afterdash.tsv").read_text()
    assert f"# workspace\t{after_dash_ws}" in after_dash_manifest, after_dash_manifest
    assert f"# persist_dir\t{after_dash_persist}" in after_dash_manifest, after_dash_manifest

    # A dry run checks and prints, queues nothing, and writes no manifest.
    dry_logs = work / "dry-logs"
    result = series(text, "--dry-run", "my-series.tsv", "-L", str(dry_logs))
    assert result.returncode == 0 and not submitted(), result
    assert not dry_logs.exists(), dry_logs
    assert result.stdout.count("submit-pipeline.sh -S my-series") == 2, result.stdout

    # Every problem is reported, with its line, and nothing is queued.
    result = series(
        "rna-seq\tZea_mays/rna.tsv\nrna-sequencing\tZea_mays/rna.tsv\n"
        "tss-seq\tmissing.tsv\nonly-one-column\n",
        "my-series.tsv",
    )
    assert result.returncode == 2 and not submitted(), result
    for problem in [
        "my-series.tsv:2: unknown workflow: rna-sequencing",
        "my-series.tsv:3: sample sheet not found: missing.tsv",
        "my-series.tsv:4: expected workflow<TAB>sample_sheet",
        "3 problem(s)",
    ]:
        assert problem in result.stderr, (problem, result.stderr)
    for arguments, message in [
        (("my-series.tsv", "-n", "same-name"), "cannot be passed to every run"),
        (("-S", "two words", "my-series.tsv"), "Serial group"),
        (("missing-series.tsv",), "Series file not found"),
    ]:
        result = series(text, *arguments)
        assert result.returncode == 2 and message in result.stderr, (arguments, result)
        assert not submitted(), arguments
    result = series("# nothing yet\n", "my-series.tsv")
    assert result.returncode == 2 and "No runs" in result.stderr, result

    # A failed submission stops the series, says which runs are queued, and records only those.
    partial_logs = work / "partial-logs"
    result = series(text, "my-series.tsv", "-L", str(partial_logs), FAIL_AT="2")
    assert result.returncode == 1 and len(submitted()) == 1, result
    assert "Submitting run 2 of 2 failed; runs 1 to 1 are queued" in result.stderr, result.stderr
    partial_manifest = (partial_logs / "series-my-series.tsv").read_text()
    assert "Zea_mays/rna" in partial_manifest and "tss sheet" not in partial_manifest

    # With -N, submit-series spreads multi-chunk workers and single-chunk runs across all
    # --simultaneous-chunks lanes so up to K nodes run concurrently across the series.
    pixi_py = (
        f"#!/bin/sh\n"
        f'while [ $# -gt 0 ] && [ "$1" != python ]; do shift; done\n'
        f'if [ "${{1:-}}" = python ]; then shift; exec "{sys.executable}" "$@"; fi\n'
        f"exit 0\n"
    )
    nersc_env = host_environment(
        work / "nersc-series-tools",
        {"sbatch": sbatch, "pixi": pixi_py, "podman-hpc": TRUE, "sacctmgr": account("gen0035")},
        "perlmutter",
        CFS=str(work / "cfs"),
        SCRATCH=str(work / "scratch"),
    )
    pool_dir = work / "pool-sheets"
    pool_dir.mkdir()
    (pool_dir / "two.tsv").write_text("sample_id\nS1\nS2\n")
    (pool_dir / "three.tsv").write_text("sample_id\nS1\nS2\nS3\n")
    (pool_dir / "one-a.tsv").write_text("sample_id\nS1\n")
    (pool_dir / "one-b.tsv").write_text("sample_id\nS1\n")
    pool_series = work / "pool.tsv"
    pool_series.write_text(
        "workflow\tsample_sheet\n"
        f"rna-seq\t{pool_dir / 'two.tsv'}\n"
        f"dap-seq\t{pool_dir / 'three.tsv'}\n"
        f"atac-seq\t{pool_dir / 'one-a.tsv'}\n"
        f"tss-seq\t{pool_dir / 'one-b.tsv'}\n"
    )
    for folder in (calls, scripts):
        for path in folder.iterdir():
            path.unlink()
    pool_logs = work / "pool-logs"
    pool_run = subprocess.run(
        [
            str(ROOT / "scripts/submit-series.sh"),
            str(pool_series),
            "-N",
            "--simultaneous-chunks",
            "4",
            "-L",
            str(pool_logs),
            "--chunk-size",
            "1",
        ],
        env=nersc_env,
        cwd=work,
        capture_output=True,
        text=True,
    )
    assert pool_run.returncode == 0, pool_run
    pool_jobs = submitted()
    assert len(pool_jobs) == 7, pool_jobs
    lanes = [
        next(opt.split("=", 1)[1] for opt in opts if opt.startswith("--job-name="))
        for opts, _ in pool_jobs
    ]
    assert lanes == [
        "genesis-serial-pool-w01",
        "genesis-serial-pool-w02",
        "genesis-serial-pool-w03",
        "genesis-serial-pool-w04",
        "genesis-serial-pool-w01",
        "genesis-serial-pool-w02",
        "genesis-serial-pool-w03",
    ], lanes
    for opts, script in pool_jobs:
        assert "--dependency=singleton" in opts, opts
        assert not any("afterany:" in opt for opt in opts), opts
        assert "GENESIS_SERIAL_GROUP=pool" in script, script
        assert "GENESIS_SIMULTANEOUS_CHUNKS=4" in script, script


def check_shared_ref_lock(work: Path) -> None:
    """Whole-node serial runs serialize --references_only via $references/.genesis-ref-build.lock
    and share one GENESIS_DOWNLOAD_LOCK_DIR per serial group."""
    work.mkdir(parents=True)
    refs = work / "refs"
    workspace = work / "workspace"
    events = work / "events"
    events.mkdir()
    sheet_a = work / "a.tsv"
    sheet_b = work / "b.tsv"
    sheet_a.write_text("sample_id\nA1\n")
    sheet_b.write_text("sample_id\nB1\n")

    # Stand-in pixi runs real python for split-sheet.py and records Nextflow runs.
    pixi_standin = f"""#!/bin/bash
set -euo pipefail
args=("$@")
for ((i = 0; i < ${{#args[@]}}; i++)); do
    if [ "${{args[i]}}" = "python" ]; then
        exec "{sys.executable}" "${{args[@]:i+1}}"
    fi
done
ref_only=false
run_name=""
prev=""
for arg in "$@"; do
    if [ "$arg" = "--references_only" ]; then ref_only=true; fi
    if [ "$prev" = "--run_name" ]; then run_name="$arg"; fi
    prev="$arg"
done
printf '%s\\t%s\\n' "$run_name" "$ref_only" >> '{events}/runs.txt'
printf '%s\\n' "${{GENESIS_DOWNLOAD_LOCK_DIR:-}}" >> '{events}/lockdirs.txt'
if $ref_only; then
    tag=$(printf '%s' "$run_name" | tr '/' '_')
    touch "{events}/$tag.active"
    active=("{events}"/*.active)
    printf '%d\\n' "${{#active[@]}}" >> '{events}/ref_concurrency.txt'
    sleep 0.25
    rm -f "{events}/$tag.active"
fi
"""
    env = host_environment(
        work / "tools",
        {"pixi": pixi_standin, "docker": TRUE},
        GENESIS_SERIAL_GROUP="grp",
        GENESIS_REF_LOCK_POLL_SECONDS="0.05",
    )
    # Plant a stale lock owned by a dead PID to verify takeover recovery.
    stale_lock = refs / ".genesis-ref-build.lock"
    stale_lock.mkdir(parents=True)
    (stale_lock / "g1").symlink_to("pid:999999")

    procs = [
        subprocess.Popen(
            [
                str(ROOT / "scripts/run-pipeline.sh"),
                "-p",
                "local,docker,node",
                "-w",
                str(workspace),
                "-R",
                str(refs),
                "--workflow",
                "atac-seq",
                str(sheet),
            ],
            env=env,
            cwd=work,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        for sheet in (sheet_a, sheet_b)
    ]
    for proc in procs:
        out, err = proc.communicate(timeout=30)
        assert proc.returncode == 0, (proc.returncode, out, err)

    seen_concurrency = [
        int(line) for line in (events / "ref_concurrency.txt").read_text().splitlines()
    ]
    assert len(seen_concurrency) == 2 and max(seen_concurrency) == 1, seen_concurrency
    expected_lock_dir = str(workspace / ".series-download-locks/grp")
    lock_dirs = set((events / "lockdirs.txt").read_text().splitlines())
    assert lock_dirs == {expected_lock_dir}, lock_dirs
    assert Path(expected_lock_dir).is_dir()

    # A chunked worker in a whole-node serial group runs --references_only once for the whole run
    # and never launches a nested .../part-NNNN/references pre-step.
    (events / "runs.txt").unlink()
    chunked = work / "chunked.tsv"
    chunked.write_text("sample_id\nC1\nC2\n")
    for extra in (["--split-only"], ["--worker", "1"]):
        res = subprocess.run(
            [
                str(ROOT / "scripts/run-pipeline.sh"),
                "-p",
                "local,docker,node",
                "-w",
                str(workspace),
                "-R",
                str(refs),
                "--workflow",
                "atac-seq",
                "--chunk-size",
                "1",
                *extra,
                str(chunked),
            ],
            env=env,
            cwd=work,
            capture_output=True,
            text=True,
            check=False,
        )
        assert res.returncode == 0, (extra, res.stdout, res.stderr)
    recorded = [tuple(line.split("\t")) for line in (events / "runs.txt").read_text().splitlines()]
    assert recorded == [
        (f"{work.name}/chunked/references", "true"),
        (f"{work.name}/chunked/part-0001", "false"),
        (f"{work.name}/chunked/part-0002", "false"),
    ], recorded

    # Stale slurm:<jid> lock where squeue exits 1 with "Invalid job id specified" is taken over.
    stale_refs = work / "refs-slurm-stale"
    slurm_lock = stale_refs / ".genesis-ref-build.lock"
    slurm_lock.mkdir(parents=True)
    (slurm_lock / "g1").symlink_to("slurm:999999")
    squeue_invalid = (
        "#!/bin/sh\necho 'slurm_load_jobs error: Invalid job id specified' >&2\nexit 1\n"
    )
    slurm_env = host_environment(
        work / "tools-slurm-stale",
        {"pixi": pixi_standin, "docker": TRUE, "squeue": squeue_invalid},
        GENESIS_SERIAL_GROUP="grp",
        GENESIS_REF_LOCK_POLL_SECONDS="0.05",
    )
    stale_res = subprocess.run(
        [
            str(ROOT / "scripts/run-pipeline.sh"),
            "-p",
            "local,docker,node",
            "-w",
            str(workspace),
            "-R",
            str(stale_refs),
            "--workflow",
            "atac-seq",
            str(sheet_a),
        ],
        env=slurm_env,
        cwd=work,
        capture_output=True,
        text=True,
        timeout=15,
        check=False,
    )
    assert stale_res.returncode == 0, (stale_res.stdout, stale_res.stderr)
    assert (slurm_lock / "g2").is_symlink() and os.readlink(slurm_lock / "g3") == "free"


def check_series_status(work: Path) -> None:
    """series-status.py combines chunks, sample counts, squeue, lfs quota and worker logs."""
    workspace = work / "workspace"
    persist = work / "persist"
    logs = work / "logs"
    sheets = work / "Arabidopsis_thaliana"
    for folder in (workspace, persist, logs, sheets):
        folder.mkdir(parents=True)

    # 1. Chunked rna-seq run: 10 skipped + 3 chunks (done, running with 1/2 outputs, failed).
    rna_sheet = sheets / "rna.tsv"
    rna_sheet.write_text("sample_id\tspecies\n")
    rna_chunks = workspace / "Arabidopsis_thaliana/rna/chunks"
    rna_chunks.mkdir(parents=True)
    (rna_chunks / "plan.tsv").write_text(
        "source\trna.tsv\nsha256\tabc\nchunk_size\t2\nchunks\t3\n"
        "first_part\t1\nlast_part\t3\nsamples\t5\nskipped\t10\n"
    )
    (rna_chunks / "worker-label").write_text("genesis-Arabidopsis_thaliana-rna\n")
    (rna_chunks / "references.done").touch()
    (rna_chunks / "part-0001.tsv").write_text(
        "sample_id\tspecies\nR1\tArabidopsis_thaliana\nR2\tArabidopsis_thaliana\n"
    )
    (rna_chunks / "part-0001.done").touch()
    (rna_chunks / "part-0002.tsv").write_text(
        "sample_id\tspecies\nR3\tArabidopsis_thaliana\nR4\tArabidopsis_thaliana\n"
    )
    (rna_chunks / "part-0002.claim").mkdir()
    (rna_chunks / "part-0002.claim/g1").symlink_to("2")
    r3_out = persist / "Arabidopsis_thaliana/rna/part-0002/output/Arabidopsis_thaliana/R3"
    (r3_out / "qc").mkdir(parents=True)
    (r3_out / "qc/R3.rna_qc_mqc.tsv").write_text("ok\n")
    (r3_out / "R3.bw").write_text("bw\n")
    (rna_chunks / "part-0003.tsv").write_text("sample_id\tspecies\nR5\tArabidopsis_thaliana\n")
    (rna_chunks / "part-0003.claim").mkdir()
    (rna_chunks / "part-0003.claim/g1").symlink_to("1")
    (rna_chunks / "part-0003.failed").write_text("1\n")

    (logs / "genesis-Arabidopsis_thaliana-rna-w02-201.out").write_text(
        "Nextflow manager: job 201 on nid001\n"
        "Worker 2: chunk part-0002, 2 of 3: Arabidopsis_thaliana/rna/part-0002\n"
        "[aa/111111] Submitted process > DOWNLOAD_SRA (R3)\n"
        "[aa/222222] Submitted process > DOWNLOAD_SRA (R4)\n"
        "[bb/333333] Submitted process > RNA_ALIGN (R3)\n"
    )
    (logs / "genesis-Arabidopsis_thaliana-rna-w01-200.out").write_text(
        "Worker 1: chunk part-0003, 3 of 3: Arabidopsis_thaliana/rna/part-0003\n"
        "ERROR ~ Error executing process > 'DOWNLOAD_SRA (R5)'\n"
        "Work dir:\n"
        "  /pscratch/work/97/2367f473b2a85656bce982d7f45ee7\n"
        "PIPELINE FAILED  (demo)\n"
        "Chunk part-0003 failed (exit status 1); worker 1 stops.\n"
    )

    # 2. Completed single-chunk atac-seq run (2/2 samples with QC outputs).
    atac_sheet = sheets / "atac.tsv"
    atac_sheet.write_text(
        "sample_id\tspecies\nA1\tArabidopsis_thaliana\nA2\tArabidopsis_thaliana\n"
    )
    for sample in ("A1", "A2"):
        qc = persist / f"Arabidopsis_thaliana/atac/output/Arabidopsis_thaliana/{sample}/qc"
        qc.mkdir(parents=True)
        (qc / f"{sample}.atac_qc_mqc.tsv").write_text("ok\n")

    # 3. Pending single-chunk tss-seq run (remote URL, not yet started).
    tss_url = "https://example.org/Arabidopsis_thaliana/tss.tsv"

    # 4. Failed single-chunk dap-seq run (local sheet, 0/1 samples, failure log).
    dap_sheet = sheets / "dap.tsv"
    dap_sheet.write_text("sample_id\tspecies\tcontrol_sample\nD1\tArabidopsis_thaliana\t-\n")
    (logs / "genesis-Arabidopsis_thaliana-dap-205.out").write_text(
        "ERROR ~ Error executing process > 'ALIGN (D1)'\n"
        "Work dir:\n"
        "  /pscratch/work/cd/ef0123456789abcdef\n"
        "PIPELINE FAILED  (demo)\n"
    )

    # Series TSV and matching manifest.
    series_tsv = work / "demo.tsv"
    series_tsv.write_text(
        "workflow\tsample_sheet\n"
        f"rna-seq\t{rna_sheet}\n"
        f"atac-seq\t{atac_sheet}\n"
        f"tss-seq\t{tss_url}\n"
        f"dap-seq\t{dap_sheet}\n"
    )
    (logs / "series-demo.tsv").write_text(
        "# genesis-series-manifest\tv1\n"
        "# group\tdemo\n"
        f"# series_file\t{series_tsv}\n"
        "# submitted_at\t2026-12-21T08:00:00-0800\n"
        f"# workspace\t{workspace}\n"
        f"# persist_dir\t{persist}\n"
        f"# log_dir\t{logs}\n"
        "workflow\tsample_sheet\trun_name\tjob_name\n"
        f"rna-seq\t{rna_sheet}\tArabidopsis_thaliana/rna\tgenesis-Arabidopsis_thaliana-rna\n"
        f"atac-seq\t{atac_sheet}\tArabidopsis_thaliana/atac\tgenesis-Arabidopsis_thaliana-atac\n"
        f"tss-seq\t{tss_url}\tArabidopsis_thaliana/tss\tgenesis-Arabidopsis_thaliana-tss\n"
        f"dap-seq\t{dap_sheet}\tArabidopsis_thaliana/dap\tgenesis-Arabidopsis_thaliana-dap\n"
    )

    squeue_lines = "\n".join(
        [
            "201|genesis-serial-demo-w02|genesis-Arabidopsis_thaliana-rna-w02|RUNNING|0:35:00|12:00:00|nid001|None|(null)",
            "202|genesis-serial-demo-w01|genesis-Arabidopsis_thaliana-tss|PENDING|0:00|12:00:00||Dependency|singleton(unfulfilled)",
            "209|genesis-serial-demo-w03|genesis-other-run|PENDING|0:00|12:00:00||Priority|(null)",
        ]
    )
    squeue_bin = f"#!/bin/sh\ncat <<'EOF'\n{squeue_lines}\nEOF\n"
    lfs_bin = (
        "#!/bin/sh\n"
        "printf 'Disk quotas for usr test (uid 1):\\n'\n"
        "printf '  /pscratch  400  1000  1200  -  25  100  120  -\\n'\n"
    )
    env = host_environment(
        work / "tools",
        {"squeue": squeue_bin, "lfs": lfs_bin},
        USER="test",
    )

    # By serial group name (JSON mode verifies every parsed field).
    json_run = subprocess.run(
        [sys.executable, str(ROOT / "scripts/series-status.py"), "-L", str(logs), "--json", "demo"],
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    data = json.loads(json_run.stdout)
    assert data["group"] == "demo" and data["squeue_ok"] is True, data
    assert data["scratch"] == {"space_percent": 40, "inode_percent": 25}, data["scratch"]
    assert len(data["extra_jobs"]) == 1 and data["extra_jobs"][0]["job_id"] == "209"
    runs_by_name = {run["entry"]["run_name"]: run for run in data["runs"]}
    rna = runs_by_name["Arabidopsis_thaliana/rna"]
    assert rna["state"] == "RUNNING*", rna
    assert rna["samples_done"] == 13 and rna["samples_total"] == 15, rna
    assert len(rna["active_workers"]) == 1, rna
    worker = rna["active_workers"][0]
    assert worker["chunk"] == "part-0002", worker
    assert "DOWNLOAD_SRA 2" in worker["activity"] and "RNA_ALIGN 1" in worker["activity"], worker
    assert len(rna["failures"]) == 1 and rna["failures"][0]["work_hash"] == "97/2367f4", rna
    assert "DOWNLOAD_SRA (R5)" in rna["failures"][0]["summary"], rna

    atac = runs_by_name["Arabidopsis_thaliana/atac"]
    assert atac["state"] == "DONE" and atac["samples_done"] == 2 and atac["samples_total"] == 2
    tss = runs_by_name["Arabidopsis_thaliana/tss"]
    assert tss["state"] == "PENDING" and tss["samples_total"] is None
    dap = runs_by_name["Arabidopsis_thaliana/dap"]
    assert dap["state"] == "FAILED" and dap["samples_done"] == 0 and dap["samples_total"] == 1
    assert len(dap["failures"]) == 1 and dap["failures"][0]["work_hash"] == "cd/ef0123", dap

    # By series TSV path (human-readable dashboard).
    table_run = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/series-status.py"),
            "-w",
            str(workspace),
            "-P",
            str(persist),
            "-L",
            str(logs),
            str(series_tsv),
        ],
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    out = table_run.stdout
    for expected in [
        "Series: demo",
        "1 node active",
        "Scratch: 40% space, 25% inodes",
        "RUNNING*",
        "1/3 (1r 1f)",
        "13/15",
        "2/2",
        "202 (Dep, 12h)",
        "Active workers:",
        "part-0002",
        "Failures (2):",
        "DOWNLOAD_SRA (R5)",
        "97/2367f4",
        "ALIGN (D1)",
        "cd/ef0123",
        "Other jobs in serial group demo:",
    ]:
        assert expected in out, (expected, out)

    # --no-samples skips scanning outputs; missing squeue degrades gracefully.
    no_squeue_env = host_environment(work / "tools-empty", {}, USER="test")
    no_samples_run = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/series-status.py"),
            "-L",
            str(logs),
            "--no-samples",
            "demo",
        ],
        env=no_squeue_env,
        capture_output=True,
        text=True,
        check=True,
    )
    assert "squeue unavailable" in no_samples_run.stdout, no_samples_run.stdout
    assert "13/15" not in no_samples_run.stdout, no_samples_run.stdout

    # Unknown target fails cleanly with exit 2.
    missing = subprocess.run(
        [sys.executable, str(ROOT / "scripts/series-status.py"), "-L", str(logs), "nope"],
        env=env,
        capture_output=True,
        text=True,
        check=False,
    )
    assert missing.returncode == 2 and "Series target not found" in missing.stderr, missing

    # Regression checks:
    # - Extended plan with total_samples does not double-count samples from finished parts.
    # - Single-chunk -N -S log with /references/output PIPELINE SUCCEEDED + 0/1 samples is not DONE.
    # - Sibling log prefix (genesis-Sp-refcheck-extra-999.out) does not match genesis-Sp-refcheck.
    # - Missing squeue reports claimed chunks as UNKNOWN rather than PARTIAL/orphaned.
    reg_chunks = workspace / "Arabidopsis_thaliana/ext/chunks"
    reg_chunks.mkdir(parents=True)
    (reg_chunks / "plan.tsv").write_text(
        "source\text.tsv\nsha256\txyz\nchunk_size\t2\nchunks\t2\n"
        "first_part\t1\nlast_part\t2\nparts\tpart-0001.tsv,part-0002.tsv\n"
        "samples\t1\ntotal_samples\t3\nskipped\t2\n"
    )
    (reg_chunks / "worker-label").write_text("genesis-Arabidopsis_thaliana-ext\n")
    (reg_chunks / "references.done").touch()
    (reg_chunks / "part-0001.tsv").write_text(
        "sample_id\tspecies\nE1\tArabidopsis_thaliana\nE2\tArabidopsis_thaliana\n"
    )
    (reg_chunks / "part-0001.done").touch()
    (reg_chunks / "part-0002.tsv").write_text("sample_id\tspecies\nE3\tArabidopsis_thaliana\n")
    (reg_chunks / "part-0002.claim").mkdir()
    (reg_chunks / "part-0002.claim/g1").symlink_to("1")

    refcheck_sheet = sheets / "refcheck.tsv"
    refcheck_sheet.write_text("sample_id\tspecies\nRC1\tArabidopsis_thaliana\n")
    # Log only succeeded on /references/output, never finished the main run.
    (logs / "genesis-Arabidopsis_thaliana-refcheck-301.out").write_text(
        "PIPELINE SUCCEEDED  (refs)\n"
        "  output: /pscratch/Arabidopsis_thaliana/refcheck/references/output\n"
    )
    # Sibling prefix log that failed must NOT match genesis-Arabidopsis_thaliana-refcheck.
    (logs / "genesis-Arabidopsis_thaliana-refcheck-extra-999.out").write_text(
        "ERROR ~ Error executing process > 'OTHER'\nPIPELINE FAILED  (sibling)\n"
    )

    ext_sheet = sheets / "ext.tsv"
    reg_manifest = logs / "series-reg.tsv"
    reg_manifest.write_text(
        "# genesis-series-manifest\tv1\n"
        "# group\treg\n"
        f"# workspace\t{workspace}\n"
        f"# persist_dir\t{persist}\n"
        f"# log_dir\t{logs}\n"
        "workflow\tsample_sheet\trun_name\tjob_name\n"
        f"rna-seq\t{ext_sheet}\tArabidopsis_thaliana/ext\tgenesis-Arabidopsis_thaliana-ext\n"
        f"atac-seq\t{refcheck_sheet}\tArabidopsis_thaliana/refcheck"
        "\tgenesis-Arabidopsis_thaliana-refcheck\n"
    )
    reg_run = subprocess.run(
        [sys.executable, str(ROOT / "scripts/series-status.py"), "-L", str(logs), "--json", "reg"],
        env=no_squeue_env,
        capture_output=True,
        text=True,
        check=True,
    )
    reg_data = json.loads(reg_run.stdout)
    reg_by_name = {r["entry"]["run_name"]: r for r in reg_data["runs"]}
    ext = reg_by_name["Arabidopsis_thaliana/ext"]
    assert ext["samples_done"] == 2 and ext["samples_total"] == 3, ext
    assert ext["state"] == "UNKNOWN", ext
    assert ext["chunks"][1]["state"] == "claimed", ext["chunks"]
    refcheck = reg_by_name["Arabidopsis_thaliana/refcheck"]
    assert refcheck["state"] == "UNKNOWN", refcheck
    assert not refcheck["failures"], refcheck


def check_shim_descriptors(work: Path, shim: Path) -> None:
    """A daemon podman-hpc leaves running cannot hold the job script's output pipes open.

    Nextflow's job script starts the container under `3>&1 1>&2 2>&3 | tee .command.err`,
    leaving fd 3 open on that pipe. podman-hpc's squashfuse daemon detaches with fds 0-2 on
    /dev/null but kept fd 3, so the tee waited, and the finished job with it, until its time
    limit. The shim closes such descriptors.
    """
    work.mkdir(parents=True)
    # A stand-in podman-hpc that leaves a detached daemon, like squashfuse_ll, then exits.
    stand_in(
        work / "bin",
        "podman-hpc",
        "#!/bin/sh\nnohup sleep 30 < /dev/null > /dev/null 2>&1 &\n"
        "echo container output\necho container error >&2\n",
    )
    out, err = work / ".command.out", work / ".command.err"
    launch = (
        f"(set -o pipefail; (podman run image | tee '{out}') 3>&1 1>&2 2>&3 | tee '{err}')"
        " 3>&1 1>&2 2>&3 & pid=$!; wait $pid"
    )
    start = time.monotonic()
    subprocess.run(
        ["bash", "-c", launch],
        env={**os.environ, "PATH": f"{shim}:{work / 'bin'}:{BASE_PATH}"},
        capture_output=True,
        timeout=60,
        check=True,
    )
    elapsed = time.monotonic() - start
    assert elapsed < 15, f"the job script waited {elapsed:.0f} s for the daemon"
    assert out.read_text() == "container output\n" and err.read_text() == "container error\n"


def check_resource_summary(work: Path) -> None:
    """scripts/summarize-resources.sh totals each task attempt that ran, from its trace and work.

    Requests come from the trace's cpus and memory columns, or, in older traces without them, from
    Slurm's directives or else the container's limits; cached rows and attempts with no realtime
    are skipped; node-hours add the manager job and are nan without Slurm.
    """
    persist, scratch, home = work / "runs/demo", work / "workspace/demo/work", work / "home"
    (persist / "trace").mkdir(parents=True)
    header = "task_id\thash\tnative_id\tname\tstatus\texit\tsubmit\tduration\trealtime\t%cpu"
    header += "\tpeak_rss\tpeak_vmem\trchar\twchar\n"
    (persist / "trace/execution_trace_2026-11-01_00-00-00.txt").write_text(
        header
        + "1\tab/cdef12\t101\tA (s1)\tCOMPLETED\t0\t-\t1h 5m\t1h\t150.0%\t1 GB\t2 GB\t0\t2 GB\n"
        + "2\t12/345678\t102\tB (s1)\tFAILED\t137\t-\t31m\t30m\t-\t-\t-\t0\t1 MB\n"
    )
    (persist / "trace/execution_trace_2026-11-02_00-00-00.txt").write_text(
        header
        + "1\tab/cdef12\t101\tA (s1)\tCACHED\t0\t-\t1h 5m\t1h\t150.0%\t1 GB\t2 GB\t0\t2 GB\n"
        + "3\tff/000000\t103\tC (s1)\tABORTED\t-\t-\t-\t-\t-\t-\t-\t-\t-\n"
    )
    for task, script in {
        "ab/cdef1234": "#SBATCH -c 2\n#SBATCH --mem 4096M\n#SBATCH --qos=shared --mem=8192M\n",
        # A Slurm task requesting neither CPUs nor memory, so limited by its container's.
        "12/3456789a": "#SBATCH -J nf-B\npodman run -i --cpu-shares 4096 --memory 2048m image\n",
    }.items():
        (scratch / task).mkdir(parents=True)
        (scratch / task / ".command.run").write_text(script)
    (home / "logs/genesis").mkdir(parents=True)
    (home / "logs/genesis/genesis-demo-900.out").write_text(
        f"Nextflow manager: job 900 on nid000001\n  publish_base   : {persist}\n"
    )
    # Each job, the two tasks and the manager, ran an hour billed 64 of a node's 256 threads.
    sacct = '#!/bin/sh\nwhile [ "$1" != -j ]; do shift; done\n'
    sacct += "for job in $(echo \"$2\" | tr , ' '); do echo '3600|billing=64,cpu=64'; done\n"
    script = [str(ROOT / "scripts/summarize-resources.sh"), str(persist), str(scratch)]

    def summarize(tools: dict[str, str]) -> dict[str, str]:
        environment = host_environment(work / f"tools-{len(tools)}", tools, HOME=str(home))
        run = subprocess.run(script, env=environment, capture_output=True, text=True)
        assert run.returncode == 0, run.stderr
        # Named with the latest trace's timestamp, of the run resumed on 2026-11-02.
        summaries = sorted(path.name for path in persist.glob("resources*"))
        assert summaries == ["resources_2026-11-02_00-00-00.tsv"], summaries
        lines = (persist / summaries[0]).read_text().splitlines()
        pairs = [line.split("\t") for line in lines]
        assert all(len(pair) == 2 for pair in pairs), lines
        assert [name for name, _ in pairs] == [
            "cpu-hours", "mem-gb-hours", "node-hours", "scratch-gb", "persistent-disk-gb",
            "gb-written", "avg-%cpu", "avg-%mem",
        ], lines  # fmt: skip
        return dict(pairs)

    values = summarize({"sacct": sacct})
    # A: 2 CPUs and 4 GB for an hour at 150% and 1 GB; B: 4 CPUs and 2 GB for half an hour, with
    # no %cpu or peak_rss, so it counts in the totals but not the averages. They wrote 2 GB + 1 MB.
    disk = {name: values.pop(name) for name in ("scratch-gb", "persistent-disk-gb")}
    assert values == {
        "cpu-hours": "4.000", "mem-gb-hours": "5.000", "node-hours": "0.750",
        "gb-written": "2.001", "avg-%cpu": "75.000", "avg-%mem": "25.000",
    }, values  # fmt: skip
    assert all(float(value) >= 0 for value in disk.values()), disk
    assert summarize({})["node-hours"] == "nan"
    # A task that ran needs its work folder for its requests.
    shutil.rmtree(scratch / "12")
    missing = subprocess.run(
        script, env=host_environment(work / "tools-missing", {}, HOME=str(home)),
        capture_output=True, text=True,
    )  # fmt: skip
    assert missing.returncode != 0 and "No work folder for 12/345678" in missing.stderr, missing

    # A local run: the trace records the requests, so neither the .command.run (which has
    # none) nor a work folder is needed, and Slurm accounting is not consulted.
    local, local_work = work / "runs/local", work / "workspace/local/work"
    (local / "trace").mkdir(parents=True)
    (local / "trace/execution_trace_2026-11-03_00-00-00.txt").write_text(
        header.rstrip("\n")
        + "\tcpus\tmemory\n"
        + "1\tcd/ef0123\t201\tA (s1)\tCOMPLETED\t0\t-\t1h 1m\t1h\t150.0%\t1 GB\t2 GB\t0\t1 GB"
        + "\t2\t4 GB\n"
        + "2\t98/765432\t202\tB (s1)\tCOMPLETED\t0\t-\t31m\t30m\t50.0%\t512 MB\t1 GB\t0\t0"
        + "\t1\t2 GB\n"
    )
    (local_work / "cd/ef0123456").mkdir(parents=True)
    (local_work / "cd/ef0123456/.command.run").write_text("#!/bin/bash\nbash .command.sh\n")
    local_run = subprocess.run(
        [str(ROOT / "scripts/summarize-resources.sh"), str(local), str(local_work)],
        env=host_environment(work / "tools-local", {"sacct": sacct}, HOME=str(home)),
        capture_output=True, text=True,
    )  # fmt: skip
    assert local_run.returncode == 0, local_run.stderr
    local_values = dict(
        line.split("\t")
        for line in (local / "resources_2026-11-03_00-00-00.tsv").read_text().splitlines()
    )
    # A: 2 CPUs and 4 GB for an hour at 150% and 1 GB; B: 1 CPU and 2 GB for half an hour at 50%
    # and 0.5 GB.
    for name in ("scratch-gb", "persistent-disk-gb"):
        local_values.pop(name)
    assert local_values == {
        "cpu-hours": "2.500", "mem-gb-hours": "5.000", "node-hours": "nan",
        "gb-written": "1.000", "avg-%cpu": "70.000", "avg-%mem": "25.000",
    }, local_values  # fmt: skip

    # Tasks that ran on the manager's node (submit-pipeline.sh -N): local tasks, whose native_id
    # is a process ID, not a job's. The run's Nextflow runs, from the run folder's history, took
    # 1.5 h and 30 min (one killed before recording its duration), at the manager job's billing
    # of a whole node.
    node, node_work = work / "runs/node", work / "workspace/node/work"
    (node / "trace").mkdir(parents=True)
    shutil.copy(local / "trace/execution_trace_2026-11-03_00-00-00.txt", node / "trace")
    shutil.copytree(local_work, node_work)
    (node_work.parent / ".nextflow").mkdir()
    (node_work.parent / ".nextflow/history").write_text(
        "2026-11-03 00:00:00\t1h 30m\tgreat_run\tERR\tabc\tsession\tnextflow run\n"
        "2026-11-03 02:00:00\t-\tkilled_run\t-\tabc\tsession\tnextflow run\n"
        "2026-11-03 03:00:00\t30m\tlast_run\tOK\tabc\tsession\tnextflow run\n"
    )
    (home / "logs/genesis/genesis-node-901.out").write_text(
        f"Nextflow manager: job 901 on nid000002\n  publish_base   : {node}\n"
    )
    whole_node = '#!/bin/sh\nwhile [ "$1" != -j ]; do shift; done\n'
    whole_node += "case \"$2\" in 901) echo '7200|billing=256,cpu=256' ;; *) exit 1 ;; esac\n"

    def node_hours(tools: dict[str, str]) -> str:
        run = subprocess.run(
            [str(ROOT / "scripts/summarize-resources.sh"), str(node), str(node_work)],
            env=host_environment(work / f"tools-node-{len(tools)}", tools, HOME=str(home)),
            capture_output=True, text=True,
        )  # fmt: skip
        assert run.returncode == 0, run.stderr
        lines = (node / "resources_2026-11-03_00-00-00.tsv").read_text().splitlines()
        return dict(line.split("\t") for line in lines)["node-hours"]

    assert node_hours({"sacct": whole_node}) == "2.000"
    assert node_hours({}) == "nan"

    # Without WORK_DIR, the work folder is WORKSPACE/FOLDER/NAME/work for PERSIST_DIR/FOLDER/NAME
    # (the default run names), or else WORKSPACE/NAME/work (e.g. -n NAME). WORKSPACE is
    # $SCRATCH/workspace here.
    scratch_root = work / "scratch"
    for name, run_work in (
        ("Sorghum_bicolor/rna", scratch_root / "workspace/Sorghum_bicolor/rna/work"),
        ("mine", scratch_root / "workspace/mine/work"),
    ):
        run_persist = work / "persist" / name
        (run_persist / "trace").mkdir(parents=True)
        shutil.copy(local / "trace/execution_trace_2026-11-03_00-00-00.txt", run_persist / "trace")
        shutil.copytree(local_work, run_work)
        default_run = subprocess.run(
            [str(ROOT / "scripts/summarize-resources.sh"), str(run_persist)],
            env=host_environment(
                work / "tools-default", {}, HOME=str(home), SCRATCH=str(scratch_root)
            ),
            capture_output=True, text=True,
        )  # fmt: skip
        assert default_run.returncode == 0, (name, default_run.stderr)
        assert (run_persist / "resources_2026-11-03_00-00-00.tsv").is_file(), name


def check_profile(profile: str, executor: str, runtime: str) -> None:
    """Parse nextflow.config under profile and check its executor, runtime, and caps."""
    output = subprocess.check_output(
        [
            "nextflow",
            "-C",
            str(ROOT / "nextflow.config"),
            "config",
            str(ROOT / "workflows"),
            "-profile",
            profile,
            "-flat",
        ],
        # The strict parser flattens maps (resourceLimits.cpus = ...); the legacy one,
        # which a shell may select, prints them whole.
        env={**os.environ, "NXF_SYNTAX_PARSER": "v2"},
        text=True,
        timeout=30,
    )
    assert f"process.executor = '{executor}'" in output
    assert f"{runtime}.enabled = true" in output
    if profile == "nersc":
        # Slurm's only, so that they do not slow a local executor (the node profile).
        assert "executor.$slurm.queueSize = 500" in output
        assert "executor.$slurm.pollInterval = '5 min'" in output
        assert "executor.$slurm.submitRateLimit = '20/1min'" in output
        assert not re.search(r"^executor\.(pollInterval|submitRateLimit)", output, re.M)
        assert "--constraint=cpu --qos=${params.queue ?: 'shared'}" in output
        assert "toMega() + 512}M" in output
        assert "podman.runOptions = '--user 0:0 --group-add keep-groups'" in output
        assert "podman.registry = 'docker.io'" in output
        assert "podman.temp" not in output
        assert "process.resourceLimits.cpus = 128" in output
        assert "process.resourceLimits.memory = '247 GB'" in output
        assert "process.resourceLimits.time = '2d'" in output
        # Tasks get no network, except the processes whose scripts reach it. withName
        # matches a whole name, simple or qualified: DOWNLOAD would not match
        # DOWNLOAD:DOWNLOAD_SRA.
        assert "process.containerOptions = '--network=none'" in output
        selector = re.search(
            r"process\.'withName:([^']+)'\.containerOptions = '--network=slirp4netns'",
            output,
        )
        assert selector, output
        online = {
            name
            for module in (ROOT / "modules").rglob("*.nf")
            for name, body in re.findall(
                r"^process (\w+) \{(.*?)^\}", module.read_text(), re.M | re.S
            )
            if re.search(r"\b(curl|aria2c|wget|sra-fetch|prefetch)\b", body)
        }
        assert set(selector.group(1).split("|")) == online, (selector.group(1), online)
    if profile == "nersc,node":
        # The node's CPUs and memory, less a reserve, as the local executor's and the
        # tasks' limits; no Slurm-wide poll interval or rate limit.
        cpus = max(1, (os.process_cpu_count() or 1) - 4)
        assert f"executor.$local.cpus = {cpus}\n" in output, output
        assert f"process.resourceLimits.cpus = {cpus}\n" in output, output
        assert "executor.$local.memory = " in output, output
        assert "process.'withName:DOWNLOAD_URLS'.maxForks = 16" in output, output
        assert "process.'withName:DOWNLOAD_SRA'.maxForks = 128" in output, output
        assert "acquire-slot\\' download-urls 16" in output, output
        assert "acquire-slot\\' download-sra 128" in output, output
        assert "https://ftp.sra.ebi.ac.uk/=http://ftp.sra.ebi.ac.uk/" in output, output
        assert "ftp://ftp.sra.ebi.ac.uk/" not in output, output
        assert not re.search(r"^executor\.(pollInterval|submitRateLimit)", output, re.M)
        assert "podman.runOptions = '--user 0:0 --group-add keep-groups'" in output
    if "test" in profile.split(","):
        # Every process, whatever it requests.
        assert "process.resourceLimits.cpus = 1\n" in output, output
        assert "process.resourceLimits.memory = '2 GB'" in output, output
        assert "process.resourceLimits.time = '5m'" in output, output


def check_podman_shim(folder: Path) -> None:
    """On NERSC, `podman` is the shim, which hands every argument to podman-hpc unchanged,
    with PATH minus its own folder: podman-hpc runs podman by name itself."""
    folder.mkdir()
    fake = folder / "podman-hpc"
    fake.write_text('#!/bin/sh\nprintf "%s\\n" "$PATH" "$@"\n')
    fake.chmod(0o755)
    shim = ROOT / "scripts/podman-hpc-bin"
    output = subprocess.check_output(
        [str(shim / "podman"), "info", "two words"],
        env={**os.environ, "PATH": f"{shim}:{folder}:{os.environ['PATH']}"},
        text=True,
    )
    path, *arguments = output.splitlines()
    assert arguments == ["info", "two words"], arguments
    assert str(shim) not in path.split(":") and str(folder) in path.split(":"), path
    check_shim_descriptors(folder / "descriptors", shim)


def main() -> None:
    with tempfile.TemporaryDirectory(prefix="genesis-profile-") as temporary:
        folder = Path(temporary)
        jobs: list[Callable[[], object]] = [
            functools.partial(check_default_profiles, folder / "defaults"),
            functools.partial(check_resource_summary, folder / "resources"),
            functools.partial(check_podman_shim, folder / "shim"),
            functools.partial(check_acquire_slot, folder / "acquire-slot"),
        ]
        if not any(shutil.which(tool, path=BASE_PATH) for tool in ("sbatch", "apptainer")):
            jobs.extend(
                [
                    functools.partial(check_default_references, folder / "references"),
                    functools.partial(check_pipeline_references, folder / "pipeline"),
                    functools.partial(check_run_chunks, folder / "chunks"),
                    functools.partial(check_chunk_workers, folder / "workers"),
                    functools.partial(check_submit_pipeline, folder / "submit"),
                    functools.partial(check_submit_workers, folder / "submit-workers"),
                    functools.partial(check_submit_series, folder / "series"),
                    functools.partial(check_series_status, folder / "series-status"),
                    functools.partial(check_shared_ref_lock, folder / "ref-lock"),
                ]
            )
        for profile, executor, runtime in [
            ("local,docker", "local", "docker"),
            ("sherlock", "slurm", "apptainer"),
            ("sherlock,apptainer", "slurm", "apptainer"),
            ("nersc", "slurm", "podman"),
            ("slurm,apptainer", "slurm", "apptainer"),
            ("pbspro,apptainer", "pbspro", "apptainer"),
            ("lsf,apptainer", "lsf", "apptainer"),
            ("sge,apptainer", "sge", "apptainer"),
            # test comes after the others in nextflow.config, so its caps replace theirs.
            ("local,docker,test", "local", "docker"),
            ("nersc,test", "slurm", "podman"),
            # node comes after the Slurm profiles, so its local executor replaces theirs.
            ("nersc,node", "local", "podman"),
        ]:
            jobs.append(functools.partial(check_profile, profile, executor, runtime))
        in_parallel(jobs)
    print(
        "PASS: default profile and references per host, pipeline and series submission, whole-node"
        " runs, chunks and work cleanup, eleven parsed profiles, podman-hpc shim, resource summary"
    )


def check_acquire_slot(folder: Path) -> None:
    """acquire-slot caps concurrent holders via flock and releases immediately on exit or kill."""
    folder.mkdir()
    script = ROOT / "workflows/bin/acquire-slot"
    # Unset GENESIS_DOWNLOAD_LOCK_DIR is a no-op.
    noop = subprocess.run(
        ["bash", "-c", f"unset GENESIS_DOWNLOAD_LOCK_DIR; source '{script}' download-urls 1"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert noop.returncode == 0, noop.stderr

    # 6 concurrent workers sharing 2 slots must never exceed 2 simultaneous holders.
    lock_dir = folder / "locks"
    events = folder / "events"
    events.mkdir()
    env = {
        **os.environ,
        "GENESIS_DOWNLOAD_LOCK_DIR": str(lock_dir),
        "GENESIS_DOWNLOAD_LOCK_POLL": "0.05",
    }
    worker_cmd = (
        f"source '{script}' pool 2; "
        f'touch "{events}/$1.active"; '
        f'active=("{events}"/*.active); '
        f'printf "%d\\n" "${{#active[@]}}" > "{events}/$1.seen"; '
        f"sleep 0.25; "
        f'rm -f "{events}/$1.active"'
    )
    procs = [subprocess.Popen(["bash", "-c", worker_cmd, "_", str(i)], env=env) for i in range(6)]
    for proc in procs:
        assert proc.wait(timeout=30) == 0
    seen = [int((events / f"{i}.seen").read_text().strip()) for i in range(6)]
    assert max(seen) == 2, seen

    # Killing a holder with SIGKILL releases its flock immediately so the next waiter proceeds.
    # Use `exec sleep 30` so bash 3.2 (macOS /bin/bash) replaces itself instead of forking a child
    # that would outlive SIGKILL and keep FD 9 open.
    held_marker = folder / "held"
    holder = subprocess.Popen(
        [
            "bash",
            "-c",
            f"source '{script}' killtest 1; touch '{held_marker}'; exec sleep 30",
        ],
        env=env,
    )
    deadline = time.monotonic() + 10
    while not held_marker.exists():
        assert time.monotonic() < deadline
        time.sleep(0.02)
    waiter = subprocess.Popen(
        ["bash", "-c", f"source '{script}' killtest 1; echo acquired"],
        env=env,
        stdout=subprocess.PIPE,
        text=True,
    )
    time.sleep(0.15)
    assert waiter.poll() is None, "waiter should block while holder is alive"
    holder.kill()
    holder.wait(timeout=5)
    out, _ = waiter.communicate(timeout=10)
    assert waiter.returncode == 0 and out.strip() == "acquired", (waiter.returncode, out)

    # Without flock or python3 on PATH, acquire-slot warns and proceeds unlocked instead of hanging.
    empty_path = folder / "empty-bin"
    empty_path.mkdir()
    no_tools = subprocess.run(
        ["/bin/bash", "-c", f"PATH='{empty_path}'; source '{script}' notools 1; echo ok"],
        env={**env, "PATH": str(empty_path)},
        capture_output=True,
        text=True,
        timeout=10,
        check=False,
    )
    assert no_tools.returncode == 0 and no_tools.stdout.strip() == "ok", no_tools
    assert "proceeding unlocked" in no_tools.stderr, no_tools


if __name__ == "__main__":
    main()
