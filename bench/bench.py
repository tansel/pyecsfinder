#!/usr/bin/env python3
"""PyECSFinder benchmarks (bench/PLAN.md).

    python bench/bench.py subset                 fix the 54-file subset and its labels
    python bench/bench.py run ARM [ARM ...]      run arms, one record each in bench/results/
    python bench/bench.py scaling | resume | ucsc  the special benchmarks
    python bench/bench.py analyse                every comparison, from the records only

Tool locations come from environment variables, so the records say exactly what ran:
  BENCH_BIN         directory with RNALalifold, RNAalifold and R-scape
  BENCH_SISSIZ_BUNDLED, BENCH_SISSIZ_PATCHED   the two SISSIz 3.0 builds
  BENCH_JAVA_SRC    the Java ECSFinder tree at 4fe5ac7 (with src/ and RF/)
  BENCH_WORK        scratch directory for run outputs
  R_LIBS_USER       R library with caret and randomForest (for the Java runs)
"""

from __future__ import annotations

import csv
import dataclasses
import hashlib
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BENCH = ROOT / "bench"
RESULTS = Path(os.environ.get("BENCH_RESULTS", BENCH / "results"))   # one folder per machine
HYBRID = Path(os.environ.get("BENCH_HYBRID", Path.home() / "Dev/ECSFinder/hybrid_blocks"))
RFAM = Path(os.environ.get("BENCH_RFAM", Path.home() / "Dev/ECSFinder/rfam_families"))
WORK = Path(os.environ.get("BENCH_WORK", "/tmp/pyecsfinder-bench"))
PY = ROOT / ".venv" / "bin" / "python"
SEED = 1234
WORKERS = 12
FEATURES = ["min_energy", "pseudo_energy", "log_min_evalue", "covarying_bp", "MPI",
            "average_MFE_sample", "sd_sample", "zscore", "sci"]


def sha(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def git_head() -> str:
    return subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True,
                          text=True).stdout.strip()


# --- the subset and its labels ---------------------------------------------------------

def _fasta(p: Path):
    out = []
    for line in p.read_text().splitlines():
        if line.startswith(">"):
            out.append([line[1:].strip(), ""])
        elif out:
            out[-1][1] += line.strip()
    return out


def label_of(maf: Path, category: str):
    """The insert as (start, end) in ungapped human coordinates, or None."""
    fam, num = maf.stem.split("_file_")
    fa = RFAM / category.replace("_output_2025", "") / f"{fam}_file{num}.fasta"
    if not fa.exists():
        return None
    human = next(l.split()[-1] for l in maf.read_text().splitlines()
                 if l.startswith("s") and l.split()[1].startswith("homo"))
    human = human.replace("-", "").upper()
    for _, s in _fasta(fa):
        s = s.replace("-", "").replace(".", "").upper().replace("U", "T")
        i = human.find(s) if s else -1
        if i >= 0:
            return [i, i + len(s)]
    return None


def cmd_subset(per_category: int = 6) -> None:
    files = []
    for cat in sorted(p for p in HYBRID.iterdir() if p.is_dir()):
        picked = 0
        for maf in sorted(cat.glob("*.maf")):
            lab = label_of(maf, cat.name)
            if lab is None:
                continue
            files.append({"path": str(maf), "category": cat.name.replace("_output_2025", ""),
                          "family": maf.stem.split("_file_")[0], "insert": lab})
            picked += 1
            if picked == per_category:
                break
    (BENCH / "data").mkdir(parents=True, exist_ok=True)
    (BENCH / "data" / "subset.json").write_text(json.dumps({"per_category": per_category,
                                                            "files": files}, indent=1) + "\n")
    print(f"subset: {len(files)} files")


def subset() -> list:
    """The fixed subset. Paths were recorded on the Mac; on another machine each file
    is found under BENCH_HYBRID by its category folder and name."""
    files = json.loads((BENCH / "data" / "subset.json").read_text())["files"]
    for f in files:
        p = Path(f["path"])
        if not p.exists():
            f["path"] = str(HYBRID / p.parent.name / p.name)
    return files


def subset_dir() -> Path:
    """The subset as one directory, names prefixed so sorted order is subset order."""
    d = WORK / "subset_in"
    if not d.exists():
        d.mkdir(parents=True)
        for i, f in enumerate(subset()):
            os.symlink(f["path"], d / f"{i:03d}_{Path(f['path']).name}")
    return d


# --- environments ----------------------------------------------------------------------

def sissiz(build: str) -> str:
    return os.environ[f"BENCH_SISSIZ_{build.upper()}"]


def env_for(build: str, seed_wrapper: bool) -> dict:
    """PATH with the shared tools and the chosen SISSIz build (optionally seed-wrapped)."""
    sdir = WORK / f"sissiz_{build}{'_seeded' if seed_wrapper else ''}"
    sdir.mkdir(parents=True, exist_ok=True)
    target = sdir / "SISSIz"
    if seed_wrapper:
        target.write_text(f"#!/bin/sh\nexec {sissiz(build)} --read_seeds={SEED} \"$@\"\n")
        target.chmod(0o755)
    elif not target.exists():
        os.symlink(sissiz(build), target)
    return {**os.environ, "PATH": f"{sdir}{os.pathsep}{os.environ['BENCH_BIN']}{os.pathsep}"
                                  f"{os.environ['PATH']}"}


def timed(cmd: list, env: dict, cwd=None, log=None) -> tuple:
    """Run under /usr/bin/time; returns (exit code, wall seconds, max RSS bytes).

    macOS time takes -l and reports bytes; GNU time takes -v and reports kilobytes.
    Exit codes from 125 up mean the command never ran properly (time itself failed,
    or the program could not be executed), so they stop the benchmark rather than
    being read as a run that found nothing."""
    linux = sys.platform.startswith("linux")
    t0 = time.monotonic()
    with open(log or os.devnull, "w") as fh:
        p = subprocess.run(["/usr/bin/time", "-v" if linux else "-l"] + cmd, env=env, cwd=cwd,
                           stdout=fh, stderr=subprocess.PIPE, text=True)
    wall = time.monotonic() - t0
    if linux:
        m = re.search(r"Maximum resident set size \(kbytes\): (\d+)", p.stderr)
        rss = int(m.group(1)) * 1024 if m else None
    else:
        m = re.search(r"(\d+)\s+maximum resident set size", p.stderr)
        rss = int(m.group(1)) if m else None
    if p.returncode >= 125:
        raise RuntimeError(f"command did not run (exit {p.returncode}): {cmd[:3]}\n{p.stderr[-800:]}")
    return p.returncode, wall, rss


# --- reading outputs into candidate rows -----------------------------------------------------

def read_java_like(out: Path, file_index: int) -> list:
    """final.csv + predictions.csv of one per-file run (Java or port), as candidate rows."""
    if not (out / "final.csv").exists():
        return []
    with open(out / "final.csv") as fh:
        if sum(1 for _ in fh) <= 1:
            return []          # nothing scored; Java's R step then stops without predictions
    preds = {}
    with open(out / "predictions.csv") as fh:
        for r in csv.DictReader(fh):
            preds.setdefault(r["name_file"], []).append(
                (float(r["Predicted_Probabilities"]), r["Predicted_Class"]))
    rows = []
    with open(out / "final.csv") as fh:
        for r in csv.DictReader(fh):
            p = preds.get(r["name_file"], [(None, None)]).pop(0)
            rows.append({"file": file_index, "name": r["name_file"],
                         "features": [float(r[f]) for f in FEATURES],
                         "probability": p[0], "label": p[1]})
    return rows


def read_port_dir(out: Path) -> list:
    """A directory-mode port run: candidate block number b<n> is subset file n-1."""
    rows = []
    with open(out / "final.csv") as fh, open(out / "predictions.csv") as ph:
        preds = list(csv.DictReader(ph))
        for r, p in zip(csv.DictReader(fh), preds):
            assert r["name_file"] == p["name_file"]
            block = int(r["candidate_id"].split(".")[0][1:])
            rows.append({"file": block - 1, "name": r["name_file"],
                         "features": [float(r[f]) for f in FEATURES],
                         "probability": float(p["Predicted_Probabilities"]),
                         "label": p["Predicted_Class"],
                         "interval": [r["chrom"], int(r["start"]), int(r["end"]), r["strand"]]})
    return rows


# --- arms ------------------------------------------------------------------------------------

def java_classes() -> Path:
    out = WORK / "java_classes"
    if not out.exists():
        src = Path(os.environ["BENCH_JAVA_SRC"])
        files = [str(p) for p in (src / "src" / "main" / "java").rglob("*.java")
                 if p.name != "module-info.java"]
        subprocess.run(["javac", "--release", "11", "-d", str(out)] + files, check=True,
                       capture_output=True)
    return out


ARMS = {
    "J-u1": dict(kind="java", sissiz="bundled", seeded=False),
    "J-u2": dict(kind="java", sissiz="bundled", seeded=False),
    "J-s1": dict(kind="java", sissiz="bundled", seeded=True),
    "J-s2": dict(kind="java", sissiz="bundled", seeded=True),
    "P-leg": dict(kind="port-file", sissiz="bundled", args=["--legacy", "--seed", str(SEED)]),
    "P-unp": dict(kind="port-dir", sissiz="bundled", args=["--allow-unpatched-sissiz", "--seed", str(SEED)]),
    "P-def": dict(kind="port-dir", sissiz="patched", args=["--seed", str(SEED)]),
    "P-def-c5": dict(kind="port-dir", sissiz="patched", args=["--seed", str(SEED)], workers=5),
    "P-seed2": dict(kind="port-dir", sissiz="patched", args=["--seed", "999"]),
    "P-legp": dict(kind="port-api", sissiz="patched", fixes="none"),
    "P-fixp": dict(kind="port-api", sissiz="patched", fixes="all"),
    "P-pre": dict(kind="port-dir", sissiz="patched", args=["--seed", str(SEED), "--prefilter"]),
}
# Seed replicates: the SISSIz seed moves about 30% of TP calls (P-def against
# P-seed2), so the patched/unpatched comparison is repeated at matched seeds.
# The GPU SISSIz (sissiz-gpu): the default arm again with
# the GPU build as SISSIz, and the seed-vote study: ten ordinary runs at
# ten seeds, combined only afterwards, in analysis, by their calls.
VOTE_SEEDS = (1234, 999, 1001, 1002, 1003, 2001, 2002, 2003, 2004, 2005)
ARMS |= {"P-gpu": dict(kind="port-dir", sissiz="gpu", args=["--seed", str(SEED)]),
         **{f"P-gpu-s{s}": dict(kind="port-dir", sissiz="gpu", args=["--seed", str(s)])
            for s in VOTE_SEEDS if s != SEED}}
REPLICATE_SEEDS = (999, 1001, 1002, 1003)
ARMS |= {
    **{f"P-def-s{s}": dict(kind="port-dir", sissiz="patched", args=["--seed", str(s)])
       for s in REPLICATE_SEEDS if s != 999},
    **{f"P-unp-s{s}": dict(kind="port-dir", sissiz="bundled",
                          args=["--allow-unpatched-sissiz", "--seed", str(s)])
       for s in REPLICATE_SEEDS},
}


def run_arm(name: str) -> dict:
    spec = ARMS[name]
    workers = spec.get("workers", WORKERS)
    base = WORK / "runs" / name
    if base.exists():
        shutil.rmtree(base)
    base.mkdir(parents=True)
    env = env_for(spec["sissiz"], spec.get("seeded", False))
    files = subset()
    rec = {"arm": name, "spec": spec, "workers": workers, "seed": SEED,
           "port_commit": git_head(), "sissiz_build": spec["sissiz"],
           "sissiz_sha256": sha(sissiz(spec["sissiz"])),
           "tools": {t: os.path.realpath(shutil.which(t, path=env["PATH"]))
                     for t in ("RNALalifold", "RNAalifold", "R-scape", "SISSIz")},
           "n_files": len(files), "per_file": [], "rows": [],
           "machine": os.uname().nodename,
           "gpu_build_commit": os.environ.get("BENCH_GPU_COMMIT") if spec["sissiz"] == "gpu" else None}
    t0 = time.monotonic()
    if spec["kind"] == "java":
        classes = java_classes()
        src = Path(os.environ["BENCH_JAVA_SRC"])
        for i, f in enumerate(files):
            out = base / f"f{i:03d}"
            code, wall, rss = timed(["java", "-cp", str(classes), "ca.smithlab.vandalovejoy.ecsfinder.ECSFinder",
                                     "-o", str(out), "-i", f["path"], "-c", str(workers), "-v"],
                                    env, cwd=src, log=base / f"f{i:03d}.log")
            rec["per_file"].append({"file": i, "exit": code, "wall_s": wall, "max_rss": rss})
            rec["rows"] += read_java_like(out, i)
    elif spec["kind"] == "port-file":
        for i, f in enumerate(files):
            out = base / f"f{i:03d}"
            code, wall, rss = timed([str(ROOT / ".venv/bin/pyecsfinder"), "-i", f["path"], "-o", str(out),
                                     "-c", str(workers)] + spec["args"], env, log=base / f"f{i:03d}.log")
            rec["per_file"].append({"file": i, "exit": code, "wall_s": wall, "max_rss": rss})
            rec["rows"] += read_java_like(out, i)
    elif spec["kind"] == "port-dir":
        out = base / "out"
        code, wall, rss = timed([str(ROOT / ".venv/bin/pyecsfinder"), "-i", str(subset_dir()), "-o", str(out),
                                 "-c", str(workers)] + spec["args"], env, log=base / "run.log")
        rec["per_file"].append({"file": "all", "exit": code, "wall_s": wall, "max_rss": rss})
        rec["rows"] = read_port_dir(out)
        rec["run_json"] = json.loads((out / "run.json").read_text())
    elif spec["kind"] == "port-api":
        out = base / "out"
        code = f"""
import dataclasses, json, sys
from pyecsfinder import config, legacy, run
c = legacy.apply_legacy(config.make_config(threads={workers}), reference_seed={SEED})
if {spec['fixes'] == 'all'!r}:
    c = dataclasses.replace(c, active_fixes=legacy.FIXES)
run.run({str(subset_dir())!r}, {str(out)!r}, c)
"""
        rc, wall, rss = timed([str(PY), "-c", code], env, log=base / "run.log")
        rec["per_file"].append({"file": "all", "exit": rc, "wall_s": wall, "max_rss": rss})
        rec["rows"] = read_port_dir(out)
        rec["run_json"] = json.loads((out / "run.json").read_text())
    rec["wall_s"] = time.monotonic() - t0
    rec["max_rss"] = max((p["max_rss"] or 0) for p in rec["per_file"])
    scored_files = {r["file"] for r in rec["rows"]}
    rec["failed_files"] = [p["file"] for p in rec["per_file"] if p["exit"] != 0
                           and p["file"] in scored_files]
    rec["nonzero_exit_no_candidates"] = [p["file"] for p in rec["per_file"] if p["exit"] != 0
                                         and p["file"] not in scored_files]
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / f"{name}.json").write_text(json.dumps(rec, indent=1) + "\n")
    print(f"{name}: {len(rec['rows'])} scored, {rec['wall_s']:.0f} s, failed files {rec['failed_files']}")
    return rec


# --- special benchmarks ---------------------------------------------------------------------

def cmd_scaling() -> None:
    files = subset()[:5]
    d = WORK / "scaling_in"
    if not d.exists():
        d.mkdir(parents=True)
        for i, f in enumerate(files):
            os.symlink(f["path"], d / f"{i:03d}_{Path(f['path']).name}")
    env = env_for("patched", False)
    rec = {"bench": "scaling", "files": [f["path"] for f in files], "port_commit": git_head(),
           "runs": []}
    for w in (1, 2, 4, 8, 12):
        out = WORK / "scaling" / f"c{w}"
        if out.exists():
            shutil.rmtree(out)
        code, wall, rss = timed([str(ROOT / ".venv/bin/pyecsfinder"), "-i", str(d), "-o", str(out),
                                 "-c", str(w), "--seed", str(SEED)], env)
        rj = json.loads((out / "run.json").read_text())
        rec["runs"].append({"workers": w, "exit": code, "wall_s": wall, "max_rss": rss,
                            "tool_seconds": rj["tool_seconds"], "counts": rj["counts"],
                            "final_sha256": sha(out / "final.csv")})
        print(f"workers {w}: {wall:.0f} s")
    (RESULTS / "scaling.json").write_text(json.dumps(rec, indent=1) + "\n")


def cmd_resume() -> None:
    """Stop a P-def run with SIGINT at about half its expected time, resume, compare."""
    ref = json.loads((RESULTS / "P-def.json").read_text())
    env = env_for("patched", False)
    out = WORK / "resume" / "out"
    if out.parent.exists():
        shutil.rmtree(out.parent)
    out.parent.mkdir(parents=True)
    cmd = [str(ROOT / ".venv/bin/pyecsfinder"), "-i", str(subset_dir()), "-o", str(out),
           "-c", str(WORKERS), "--seed", str(SEED)]
    t0 = time.monotonic()
    p = subprocess.Popen(cmd, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    time.sleep(ref["wall_s"] / 2)
    p.send_signal(signal.SIGINT)
    rc1 = p.wait()
    first = time.monotonic() - t0
    shards_after_stop = len(list((out / "parts").glob("b*.json")))
    t1 = time.monotonic()
    rc2 = subprocess.run(cmd + ["--resume"], env=env, capture_output=True).returncode
    second = time.monotonic() - t1
    ref_out = WORK / "runs" / "P-def" / "out"
    same = {n: sha(out / n) == sha(ref_out / n) for n in
            ("final.csv", "predictions.csv", "drops.tsv", "ecs.bed", "ecs.gff3", "tp_summary.tsv")}
    rec = {"bench": "resume", "port_commit": git_head(), "stop_after_s": ref["wall_s"] / 2,
           "exit_on_stop": rc1, "shards_after_stop": shards_after_stop, "first_part_s": first,
           "resume_exit": rc2, "resume_s": second, "uninterrupted_s": ref["wall_s"],
           "identical_to_uninterrupted": same,
           "blocks_resumed": json.loads((out / "run.json").read_text())["blocks_resumed"]}
    (RESULTS / "resume.json").write_text(json.dumps(rec, indent=1) + "\n")
    print(json.dumps(rec, indent=1))


def ucsc_dialect(src: Path, dst: Path) -> None:
    """The same alignment in UCSC multiz style: an i line after each non-reference s line,
    and one e line per block. Sequences and coordinates are unchanged."""
    lines, first = [], True
    for line in src.read_text().splitlines():
        lines.append(line)
        if line.startswith("a"):
            first = True
        elif line.startswith("s"):
            if not first:
                lines.append(f"i {line.split()[1]} C 0 C 0")
            first = False
        elif not line.strip() and lines[-2:-1] and lines[-2].startswith(("s", "i")):
            lines.insert(len(lines) - 1, "e absent_species.chr1 0 100 + 1000 I")
    dst.write_text("\n".join(lines) + "\n")


def cmd_ucsc() -> None:
    example = Path(os.environ["BENCH_JAVA_SRC"]) / "example" / "test.maf"
    d = WORK / "ucsc"
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    ucsc = d / "test_ucsc.maf"
    ucsc_dialect(example, ucsc)
    rec = {"bench": "ucsc", "port_commit": git_head(), "runs": {}}
    jobs = {
        "java_epo": ("java", example, "bundled", True), "java_ucsc": ("java", ucsc, "bundled", True),
        "port_legacy_ucsc": ("port", ucsc, "bundled", ["--legacy", "--seed", str(SEED)]),
        "port_default_epo": ("port", example, "patched", ["--seed", str(SEED)]),
        "port_default_ucsc": ("port", ucsc, "patched", ["--seed", str(SEED)]),
    }
    for name, (kind, maf, build, extra) in jobs.items():
        out = d / name
        if kind == "java":
            env = env_for(build, True)
            cmd = ["java", "-cp", str(java_classes()), "ca.smithlab.vandalovejoy.ecsfinder.ECSFinder",
                   "-o", str(out), "-i", str(maf), "-c", str(WORKERS), "-v"]
            code, wall, _ = timed(cmd, env, cwd=Path(os.environ["BENCH_JAVA_SRC"]))
        else:
            env = env_for(build, False)
            code, wall, _ = timed([str(ROOT / ".venv/bin/pyecsfinder"), "-i", str(maf), "-o", str(out),
                                   "-c", str(WORKERS)] + extra, env)
        n_blocks = sum(1 for l in (out / "output.maf").read_text().splitlines() if l.startswith("a")) \
            if (out / "output.maf").exists() else 0
        rows = read_java_like(out, 0)
        rec["runs"][name] = {"exit": code, "wall_s": wall, "blocks_read": n_blocks,
                             "scored": len(rows), "tp": sum(r["label"] == "TP" for r in rows),
                             "final_sha256": sha(out / "final.csv") if (out / "final.csv").exists() else None}
        print(name, rec["runs"][name])
    (RESULTS / "ucsc.json").write_text(json.dumps(rec, indent=1) + "\n")


if __name__ == "__main__":
    cmd, args = sys.argv[1], sys.argv[2:]
    if cmd == "subset":
        cmd_subset()
    elif cmd == "run":
        # Arms listed one per line in $BENCH_WORK/skip_arms are skipped, so a queued
        # run can be trimmed without editing a driver script while it executes.
        skip_file = WORK / "skip_arms"
        skip = set(skip_file.read_text().split()) if skip_file.exists() else set()
        for a in args:
            if a in skip:
                print(f"{a}: skipped (listed in {skip_file})")
                continue
            run_arm(a)
    elif cmd == "scaling":
        cmd_scaling()
    elif cmd == "resume":
        cmd_resume()
    elif cmd == "ucsc":
        cmd_ucsc()
    elif cmd == "analyse":
        from analyse import main
        main()
    else:
        sys.exit(__doc__)
