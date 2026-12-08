"""--legacy matches Java ECSFinder 4fe5ac7 within 1e-9, with the same seeds.

Builds the Java reference from source-raw/ (or source/) at the project root, runs it
on the example alignment with SISSIz wrapped to add --read_seeds (the Java code is
not changed), runs the port with --legacy and the same seed, and compares.

Needs javac, java, the real tools, and R with caret and randomForest for the Java
run's Rscript step. Skipped otherwise. Takes about two minutes.
"""

import csv
import os
import shutil
import stat
import subprocess
from pathlib import Path

import pytest

from conftest import FIXTURES, ROOT
from pyecsfinder import config as cfg, legacy, run, tools
from pyecsfinder.features import FEATURES

SEED = 1234
JAVA_SRC = next((p for p in (ROOT / "source-raw" / "ECSFinder", ROOT / "source" / "ECSFinder")
                 if (p / "src").exists() and (p / "RF").exists()), None)


def _r_ok():
    if not shutil.which("Rscript"):
        return False
    return subprocess.run(["Rscript", "-e", "library(caret); library(randomForest)"],
                          capture_output=True).returncode == 0


pytestmark = [
    pytest.mark.java, pytest.mark.slow,
    pytest.mark.skipif(not (shutil.which("javac") and shutil.which("java")), reason="no JDK"),
    pytest.mark.skipif(not all(shutil.which(t) for t in tools.TOOLS), reason="real tools not on PATH"),
    pytest.mark.skipif(JAVA_SRC is None, reason="Java reference source not present"),
]


def table(path):
    with open(path) as fh:
        return list(csv.DictReader(fh))


def test_legacy_matches_java_on_the_example(tmp_path, monkeypatch):
    if not _r_ok():
        pytest.skip("R caret/randomForest not installed")
    classes = tmp_path / "classes"
    srcs = sorted((JAVA_SRC / "src" / "main" / "java").rglob("*.java"))
    srcs = [s for s in srcs if s.name != "module-info.java"]
    subprocess.run(["javac", "--release", "11", "-d", str(classes)] + list(map(str, srcs)),
                   check=True, capture_output=True)

    wrap = tmp_path / "wrap"
    wrap.mkdir()
    real_sissiz = shutil.which("SISSIz")
    w = wrap / "SISSIz"
    w.write_text(f"#!/bin/sh\nexec {real_sissiz} --read_seeds={SEED} \"$@\"\n")
    w.chmod(w.stat().st_mode | stat.S_IEXEC)
    env = {**os.environ, "PATH": f"{wrap}{os.pathsep}{os.environ['PATH']}"}
    jout = tmp_path / "java"
    subprocess.run(["java", "-cp", str(classes), "ca.smithlab.vandalovejoy.ecsfinder.ECSFinder",
                    "-o", str(jout), "-i", str(FIXTURES / "example.maf"), "-c", "4"],
                   cwd=JAVA_SRC, env=env, check=True, capture_output=True, timeout=1800)

    conf = legacy.apply_legacy(cfg.make_config(threads=4), reference_seed=SEED)
    run.run(FIXTURES / "example.maf", tmp_path / "py", conf)

    def rows(d):
        return {r["name_file"]: {f: float(r[f]) for f in FEATURES} for r in table(d / "final.csv")}

    def labels(d):
        return {r["name_file"]: r["Predicted_Class"] for r in table(d / "predictions.csv")}

    c = legacy.compare_runs(rows(tmp_path / "py"), rows(jout), labels(tmp_path / "py"), labels(jout))
    assert len(rows(jout)) > 0
    assert c.equal, c
