"""One pipeline run: the public entry points.

The work is streamed and sharded by pipeline.py; scoring is in scoring.py. This
module checks the output directory and the tools, writes the manifest that --resume
checks, builds the outputs from the shards, and merges the outputs of array jobs.
"""

from __future__ import annotations

import datetime as dt
import json
import shutil
import sys
from dataclasses import dataclass, field
from pathlib import Path

from . import __version__, classify, maf, outputs, pipeline, scoring, seeds, tools
from .coords import Interval
from .errors import InputError, OutputDirError, UnpatchedSissiz  # noqa: F401  (re-exported)

# Kept here for callers of the 0.1 API.
DROP_REASONS = scoring.DROP_REASONS
drop_reasons = scoring.drop_reasons
Outcome = scoring.Outcome
WindowTask = scoring.WindowTask
score_window = scoring.score_window


@dataclass
class OutputDir:
    path: Path
    exists: bool
    entries: list


def prepare_output_dir(path: Path, fresh: bool = True, resume: bool = False) -> OutputDir:
    """The run's output directory. A directory with an earlier run's outputs is
    refused unless resuming or in legacy mode, where Java appends."""
    path = Path(path)
    if path.exists() and not path.is_dir():
        raise OutputDirError(f"{path} exists and is not a directory")
    if fresh and not resume and path.exists() and any(path.iterdir()):
        raise OutputDirError(f"{path} is not empty: PyECSFinder never appends to an earlier "
                             "run's outputs (use a new directory, or --resume to finish that run)")
    path.mkdir(parents=True, exist_ok=True)
    return OutputDir(path=path, exists=True, entries=sorted(p.name for p in path.iterdir()))


def sissiz_sci_gate(binary: str, config, warnings: list) -> str:
    """Check SISSIz before a run. Returns what the run record states."""
    if config.legacy:
        return "skipped in legacy mode"
    chk = tools.check_sissiz_sci(binary)
    if chk.passed:
        return "passed"
    msg = (f"{binary}: {chk.detail}. This is the unpatched SISSIz 3.0, whose SCI reads uninitialised memory; "
           "apply patches/sissiz-3.0-sci-init.patch from the PyECSFinder repository and rebuild")
    if not config.allow_unpatched_sissiz:
        raise UnpatchedSissiz(msg + ", or pass --allow-unpatched-sissiz to run anyway.")
    warnings.append(msg)
    return "failed, overridden"


def input_files(inputs) -> list:
    """The MAF files to read, sorted: .maf or .maf.gz files, or directories of them."""
    items = inputs if isinstance(inputs, (list, tuple)) else [inputs]
    files = []
    for item in items:
        p = Path(item)
        if p.is_dir():
            found = sorted([*p.glob("*.maf"), *p.glob("*.maf.gz")])
            if not found:
                raise InputError(f"no .maf or .maf.gz files in {p}")
            files.extend(found)
        elif p.is_file():
            if not (p.name.endswith(".maf") or p.name.endswith(".maf.gz")):
                raise InputError(f"{p} does not have the .maf or .maf.gz extension")
            files.append(p)
        else:
            raise InputError(f"{p} does not exist")
    return files


@dataclass
class RunResult:
    out_dir: Path
    n_windows: int = 0
    n_candidates: int = 0
    n_kept: int = 0
    n_dropped: int = 0
    n_timeouts: int = 0
    n_blocks: int = 0
    n_blocks_skipped: int = 0
    n_tp: int = 0
    repeatable: bool = True
    record: dict = field(default_factory=dict)
    warnings: list = field(default_factory=list)
    _cache: dict = field(default_factory=dict, repr=False)

    def summary(self) -> str:
        return (f"{self.n_blocks} blocks, {self.n_windows} windows, {self.n_candidates} candidates: "
                f"{self.n_kept} scored, {self.n_dropped} dropped, {self.n_tp} TP")

    def _load(self) -> None:
        if "outcomes" in self._cache:
            return
        outs, preds = [], []
        for sh in pipeline.read_shards(self.out_dir / "parts"):
            for c in sh["candidates"]:
                iv = Interval(*c["interval"]) if c["interval"] else None
                o = scoring.Outcome(c["id"], c["strand"], c["sense"], c["status"], c["reason"],
                                  c["detail"], c["name_file"], iv, c["features"], c["clustal"],
                                  c["stockholm"], c["structure"], c["timings"] or {})
                outs.append(o)
                if o.status == "kept":
                    preds.append((o, classify.Prediction(c["probability"], c["label"])))
        self._cache["outcomes"], self._cache["predictions"] = outs, preds

    @property
    def outcomes(self) -> list:
        """Every candidate, in output order, loaded from the shards when first asked for."""
        self._load()
        return self._cache["outcomes"]

    @property
    def predictions(self) -> list:
        """(outcome, prediction) for every scored candidate, in output order."""
        self._load()
        return self._cache["predictions"]


def _result(out: Path, counts: dict, record: dict, warnings: list) -> RunResult:
    return RunResult(out_dir=out, n_windows=counts["windows"], n_candidates=counts["candidates"],
                     n_kept=counts["kept"], n_dropped=counts["dropped"], n_timeouts=counts["timeouts"],
                     n_blocks=record.get("blocks_read", counts["blocks_scored"]),
                     n_blocks_skipped=counts["blocks_skipped"], n_tp=counts["tp"],
                     repeatable=record["repeatable"], record=record, warnings=warnings)


def run(inputs, out_dir: Path, config, resume: bool = False) -> RunResult:
    """Run the pipeline on MAF files; with resume, finish an interrupted run."""
    out = prepare_output_dir(out_dir, fresh=config.fix("fresh_outputs"), resume=resume).path
    files = input_files(inputs)
    paths = tools.tool_paths(config.realign)
    versions = tools.tool_versions(paths)
    vcheck = tools.check_versions(versions)
    warnings = list(vcheck.warnings)
    sci_check = sissiz_sci_gate(paths["SISSIz"], config, warnings)
    model = classify.load_model()
    fp = pipeline.fingerprint(config, files, versions, model.sha256, __version__)
    parts = out / "parts"
    if resume:
        pipeline.check_resume(out, fp)
    else:
        parts.mkdir(exist_ok=True)
        (parts / "manifest.json").write_text(json.dumps(fp, indent=1, default=str) + "\n",
                                             encoding="utf-8")
    started = dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")
    progress = pipeline.Progress(out, every_s=5.0 if config.verbose else 30.0,
                                 show=config.verbose or sys.stderr.isatty())
    with open(out / "output.maf", "w", encoding="utf-8") as maf_fh, \
            open(out / "removedLines.txt", "w", encoding="utf-8") as removed_fh:
        maf.write_header(maf_fh)
        pipeline.stream(files, out, config, paths, model, resume, removed_fh, maf_fh, progress)
    if (out / "removedLines.txt").stat().st_size == 0:
        (out / "removedLines.txt").unlink()

    record = {
        "pyecsfinder": __version__, "started": started,
        "finished": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "inputs": [str(f) for f in files], "tool_versions": versions, "tool_paths": paths,
        "versions_validated": vcheck.validated, "sissiz_sci_check": sci_check,
        "run_seed": config.seed, "rscape_seed": seeds.rscape_seed(),
        "model_sha256": model.sha256, "model_backend": model.backend,
        "parameters": config.to_record(), "prefilter": config.prefilter,
        "blocks_read": progress.blocks_read, "blocks_resumed": progress.blocks_resumed,
        "warnings": warnings, "repeatable": True,
    }
    counts = outputs.write_outputs(out, pipeline.read_shards(parts), config, record)
    result = _result(out, counts, record, warnings)
    if not result.repeatable:
        print(f"warning: {counts['timeouts'] + counts['block_timeouts']} timeouts, so this run is "
              "not guaranteed repeatable (see drops.tsv)", file=sys.stderr)
    if config.verbose:
        for w in warnings:
            print(f"warning: {w}", file=sys.stderr)
    return result


def merge_runs(run_dirs: list, out_dir: Path, config) -> RunResult:
    """Merge the outputs of --shard k/N runs into one, as if run whole."""
    dirs = [Path(d) for d in run_dirs]
    manifests = []
    for d in dirs:
        man, rec = d / "parts" / "manifest.json", d / "run.json"
        if not man.exists() or not rec.exists():
            raise OutputDirError(f"{d} is not a finished PyECSFinder run")
        manifests.append((json.loads(man.read_text()), json.loads(rec.read_text())))
    base = dict(manifests[0][0])
    shards = []
    for d, (m, r) in zip(dirs, manifests):
        a, b = dict(m), dict(base)
        a["parameters"] = {k: v for k, v in a["parameters"].items() if k != "shard"}
        b["parameters"] = {k: v for k, v in b["parameters"].items() if k != "shard"}
        if a != b:
            raise OutputDirError(f"{d} was run with different settings, tools, model or inputs")
        shards.append(m["parameters"].get("shard"))
    ns = {s.split("/")[1] for s in shards if s}
    ks = sorted(int(s.split("/")[0]) for s in shards if s)
    if None in shards or len(ns) != 1 or ks != list(range(1, int(next(iter(ns))) + 1)):
        raise OutputDirError(f"the runs must be shards 1/N to N/N exactly once, got {shards}")
    out = prepare_output_dir(out_dir, fresh=True).path
    parts = out / "parts"
    parts.mkdir()
    seen = set()
    for d in dirs:
        for p in sorted((d / "parts").glob("b*.json")):
            if p.name in seen:
                raise OutputDirError(f"block {p.stem} appears in more than one shard")
            seen.add(p.name)
            shutil.copy(p, parts / p.name)
        aln_src = d / "output.maf"
        if aln_src.exists() and not (out / "output.maf").exists():
            shutil.copy(aln_src, out / "output.maf")
    m0, r0 = manifests[0]
    (parts / "manifest.json").write_text(json.dumps({**m0, "parameters": {
        **m0["parameters"], "shard": None}}, indent=1) + "\n")
    record = {**r0, "merged_from": [str(d) for d in dirs], "warnings": r0.get("warnings", []),
              "parameters": {**r0["parameters"], "shard": None}}
    counts = outputs.write_outputs(out, pipeline.read_shards(parts), config, record)
    return _result(out, counts, record, record["warnings"])
