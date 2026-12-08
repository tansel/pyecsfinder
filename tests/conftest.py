"""Test wiring: fake tools and synthetic alignments."""

from __future__ import annotations

import os
import random
import shutil
import stat
import subprocess
import sys
from pathlib import Path

import pytest

# Tests check the forest against R every time; the per-installation cache
# is tested on its own in test_classify.py.
os.environ.setdefault("PYECSFINDER_CACHE", "0")

ROOT = Path(__file__).resolve().parent.parent
FIXTURES = Path(__file__).resolve().parent / "fixtures"
FAKE = Path(__file__).resolve().parent / "fakes" / "fake_tool.py"
TOOL_NAMES = ["RNALalifold", "RNAalifold", "SISSIz", "R-scape", "mafft-ginsi"]

def pytest_configure(config):
    config.addinivalue_line("markers", "realtools: needs RNALalifold, SISSIz, RNAalifold, R-scape")
    config.addinivalue_line("markers", "java: needs the Java reference build (javac, java, R)")
    config.addinivalue_line("markers", "slow: takes more than a few seconds")


# --- fake tools -------------------------------------------------------------

@pytest.fixture
def fake_bin(tmp_path, monkeypatch):
    """A directory of fake tools put first on PATH; returns the call log path."""
    bindir = tmp_path / "fakebin"
    bindir.mkdir()
    for name in TOOL_NAMES:
        p = bindir / name
        p.write_text(f"#!{sys.executable}\nimport os, runpy\nos.environ['FAKE_TOOL_NAME'] = {name!r}\n"
                     f"runpy.run_path({str(FAKE)!r}, run_name='__main__')\n")
        p.chmod(p.stat().st_mode | stat.S_IEXEC)
    monkeypatch.setenv("PATH", f"{bindir}{os.pathsep}{os.environ['PATH']}")
    for name in TOOL_NAMES:
        monkeypatch.delenv("PYECSFINDER_" + name.upper().replace("-", "_"), raising=False)
    log = tmp_path / "calls.log"
    monkeypatch.setenv("FAKE_LOG", str(log))
    for var in ("FAKE_SENSE_FAIL", "FAKE_SISSIZ_SLEEP", "FAKE_SISSIZ_NOLINE", "FAKE_SISSIZ_NAN",
                "FAKE_RSCAPE_FATAL", "FAKE_FAIL", "FAKE_SLEEP", "FAKE_RNAALIFOLD_BAD",
                "FAKE_MAFFT_RENAME", "FAKE_SCI_FOLLOWS_SEED", "FAKE_FAULTS_IN_CHECK", "FAKE_NEAR_DUP"):
        monkeypatch.delenv(var, raising=False)
    return log


# --- synthetic alignments ---------------------------------------------------

def _mutate(rng, seq, rate):
    return "".join(rng.choice("ACGT") if c != "-" and rng.random() < rate else c for c in seq)


def synthetic_maf(path: Path, seed: int = 7) -> Path:
    """Three blocks: + strand, - strand (reference not first), and too few species."""
    rng = random.Random(seed)
    species = ["homo_sapiens", "pan_troglodytes", "gorilla_gorilla", "pongo_abelii",
               "macaca_mulatta", "callithrix_jacchus"]

    def block(n_species, length, ref_first, strand):
        base = "".join(rng.choice("ACGT") for _ in range(length))
        rows = []
        for i, sp in enumerate(species[:n_species]):
            s = list(_mutate(rng, base, 0.12))
            for k in rng.sample(range(5, length - 5), 6):
                s[k] = "-"
            rows.append((sp, "".join(s)))
        if not ref_first:
            rows = rows[1:] + rows[:1]
        lines = ["a score=0"]
        for sp, s in rows:
            n = len(s) - s.count("-")
            src_size = 1_000_000
            start = 10_000 if strand == "+" else 20_000
            lines.append(f"s {sp}.chr7 {start} {n} {strand} {src_size} {s}")
        return "\n".join(lines) + "\n"

    path.write_text("##maf version=1\n\n" + block(6, 130, True, "+") + "\n" +
                    block(6, 110, False, "-") + "\n" + block(3, 100, True, "+") + "\n")
    return path


@pytest.fixture
def small_maf(tmp_path):
    return synthetic_maf(tmp_path / "small.maf")


@pytest.fixture
def example_maf():
    return FIXTURES / "example.maf"
