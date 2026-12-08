"""Calls to the external tools.

Every tool goes through run_tool, which reads its output to the end (a full pipe
can never block it, the Java Rscript defect), applies the timeout the same way
for every tool, and reports a timeout as such rather than losing it.
"""

from __future__ import annotations

import os
import re
import signal
import shutil
import subprocess
import tempfile
import time
from dataclasses import dataclass, field
from importlib import resources
from pathlib import Path

TOOLS = ("RNALalifold", "RNAalifold", "SISSIz", "R-scape")

# Versions whose features have passed the paired hybrid-block test.
# Empty until that test has been run: every version warns until then.
VALIDATED_VERSIONS: dict = {}


@dataclass
class ToolResult:
    status: str        # "ok", "timeout" or "error"
    returncode: int
    stdout: str
    stderr: str
    elapsed_s: float


def run_tool(command: list, timeout_s: int, cwd=None) -> ToolResult:
    """Run one tool to completion or timeout; 0 means no timeout.

    The tool runs in its own session, so on a timeout, or if the caller is
    interrupted, its whole process group is stopped: a wrapper script such as
    mafft-ginsi leaves no children running. Output is read to the end and decoded
    with replacement, so odd bytes cannot crash the caller.
    """
    t0 = time.monotonic()
    try:
        proc = subprocess.Popen(command, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                stdin=subprocess.DEVNULL, start_new_session=True)
    except OSError as exc:
        return ToolResult("error", -1, "", str(exc), time.monotonic() - t0)
    try:
        out, err = proc.communicate(timeout=timeout_s or None)
    except subprocess.TimeoutExpired:
        _kill_group(proc)
        out, err = proc.communicate()
        elapsed = max(time.monotonic() - t0, float(timeout_s))
        return ToolResult("timeout", -1, _text(out), _text(err), elapsed)
    except BaseException:
        _kill_group(proc)        # Ctrl-C or a worker shutting down: leave nothing running
        proc.wait()
        raise
    status = "ok" if proc.returncode == 0 else "error"
    return ToolResult(status, proc.returncode, _text(out), _text(err), time.monotonic() - t0)


def _text(b) -> str:
    return b.decode("utf-8", errors="replace") if b else ""


def _kill_group(proc) -> None:
    try:
        os.killpg(proc.pid, signal.SIGKILL)
    except (ProcessLookupError, PermissionError):
        pass


def find(name: str) -> str:
    path = shutil.which(name)
    if path is None:
        from .errors import ToolError
        raise ToolError(f"cannot find {name} on PATH")
    return path


def sissiz_command(binary: str, alignment_path: str, seed: int) -> list:
    """SISSIz with the Java flags plus the seed."""
    return [binary, "-j", "-t", "--sci", f"--read_seeds={seed}", alignment_path]


def rscape_command(binary: str, stockholm_path: str, seed: int = 42) -> list:
    """R-scape with the Java flags plus an explicit seed, always 42."""
    return [binary, "--lancaster", "--nofigures", "-s", "--seed", str(seed), stockholm_path]


def rnalalifold_command(binary: str, fasta_path: str, prefix: str, max_bp_span: int,
                        id_start: int | None = None) -> list:
    """RNALalifold as the Java pipeline calls it."""
    cmd = [binary, f"--id-prefix={prefix}"]
    if id_start is not None:
        cmd.append(f"--id-start={id_start}")
    return cmd + ["--noLP", f"--maxBPspan={max_bp_span}", "--ribosum_scoring", "--aln-stk",
                  fasta_path]


def rnaalifold_command(binary: str, clustal_path: str, prefix: str) -> list:
    """RNAalifold as ScanItFast calls it."""
    return [binary, "--noLP", "-r", "--noPS", f"--aln-stk={prefix}", f"--id-prefix={prefix}",
            clustal_path]


def mafft_command(binary: str, fasta_path: str, threads: int) -> list:
    return [binary, "--quiet", "--thread", str(threads), fasta_path]


def _version_of(path: str, name: str) -> str:
    flags = {"SISSIz": ["-V"], "R-scape": ["-h"]}.get(name, ["--version"])
    r = run_tool([path] + flags, timeout_s=30)
    text = (r.stdout + "\n" + r.stderr).strip()
    m = re.search(r"(\d+\.\d+(?:\.\d+)?[a-z.]*)", text)
    return f"{name} {m.group(1)}" if m else f"{name} (version not reported)"


def tool_versions(paths: dict) -> dict:
    """The version string of each tool, for the run record."""
    return {name: _version_of(paths[name], name) for name in TOOLS}


@dataclass
class VersionCheck:
    validated: bool
    warnings: list


def check_versions(versions: dict) -> VersionCheck:
    """Warn for each tool version not yet validated by the hybrid-block test."""
    warnings = [f"{name}: {v} has not passed the hybrid-block validation"
                for name, v in sorted(versions.items())
                if v not in VALIDATED_VERSIONS.get(name, ())]
    return VersionCheck(validated=not warnings, warnings=warnings)


def tool_paths(realign: bool = False) -> dict:
    """Locate the tools on PATH, honouring PYECSFINDER_<TOOL> overrides."""
    names = list(TOOLS) + (["mafft-ginsi"] if realign else [])
    paths = {}
    for name in names:
        override = os.environ.get("PYECSFINDER_" + name.upper().replace("-", "_"))
        paths[name] = override or find(name)
    return paths


# Twelve seeds: the bundled SISSIz 3.0 gets the SCI of the check window wrong for
# about 40% of seeds, so twelve right by chance happens about 0.2% of the time.
SCI_CHECK_SEEDS = (11, 23, 37, 41, 53, 67, 79, 83, 97, 101, 113, 127)


@dataclass
class SissizCheck:
    passed: bool
    values: list = field(default_factory=list)
    detail: str = ""


def check_sissiz_sci(binary: str, timeout_s: int = 60) -> SissizCheck:
    """Whether this SISSIz's SCI is independent of the seed (the SCI defect).

    Runs SISSIz on one fixed window shipped with the package, once per seed. The
    unpatched 3.0 build divides by an uninitialised variable and fails this.
    """
    window = Path(str(resources.files("pyecsfinder") / "data" / "sissiz_check.aln"))
    from .features import ParseError, parse_sissiz
    values = []
    with tempfile.TemporaryDirectory(prefix="pyecsf-sci-") as tmp:
        shutil.copy(window, Path(tmp) / window.name)
        for seed in SCI_CHECK_SEEDS:
            r = run_tool(sissiz_command(binary, window.name, seed), timeout_s, cwd=tmp)
            try:
                res = parse_sissiz(r.stdout) if r.status == "ok" else None
            except ParseError:
                res = None
            if res is None:
                return SissizCheck(False, values, f"SISSIz gave no usable result for seed {seed}")
            values.append(res.sci)
    same = all(v == values[0] for v in values)
    sane = values[0] > 0
    detail = "" if same and sane else (
        f"SCI differs between seeds: {sorted(set(values))}" if not same
        else f"SCI is {values[0]}, not positive")
    return SissizCheck(same and sane, values, detail)
