"""The published random forest.

The model is the pinned file final_rf_model.rds. Its 500 trees were
exported once by tools/export_forest.R; they are evaluated in Python only when
they give R's votes exactly on every check row (the training rows, rows placed
on split points, and rows outside the training range). Otherwise the model is
evaluated by Rscript.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import os
import shutil
import tempfile
from dataclasses import dataclass, field
from importlib import resources
from pathlib import Path

from . import tools
from .errors import ModelError, ToolError
from .features import FEATURES

RSCRIPT_TIMEOUT_S = 3600

MODEL_SHA256 = "e0c6b945219232e54828113c8ed2219a2f35b96ce78b071bb22d7d92772dc071"
N_TREES = 500


def data_path(name: str) -> Path:
    return Path(str(resources.files("pyecsfinder") / "data" / name))


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class Forest:
    """The exported trees, as flat arrays per tree."""

    def __init__(self, path: Path):
        trees: dict = {}
        with gzip.open(path, "rt", encoding="utf-8") as fh:
            next(fh)
            for line in fh:
                t, node, left, right, var, split, status, pred = line.rstrip("\n").split("\t")
                trees.setdefault(int(t), []).append(
                    (int(left), int(right), int(var), float(split), int(status), int(pred)))
        self.trees = [trees[k] for k in sorted(trees)]

    def tp_votes(self, x: list) -> int:
        """Number of trees voting TP (class 2) for one feature vector, in FEATURES order.

        randomForest goes left when x[var] <= split, as in its C predict code.
        """
        votes = 0
        for nodes in self.trees:
            k = 0
            while True:
                left, right, var, split, status, pred = nodes[k]
                if status == -1:
                    votes += pred == 2
                    break
                k = (left if x[var - 1] <= split else right) - 1
        return votes


@dataclass
class BackendCheck:
    rows: list
    mismatches: int = 0
    first_mismatch: str = ""


@dataclass
class Model:
    path: Path
    sha256: str
    n_trees: int
    classes: list
    backend: str
    forest: Forest | None = None
    check: BackendCheck | None = field(default=None, repr=False)


def load_check_rows(path: Path) -> list:
    rows = []
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        rd = csv.reader(fh, delimiter="\t")
        header = next(rd)
        if header[1:-1] != FEATURES:
            raise ModelError(f"{path}: check file features {header[1:-1]} differ from {FEATURES}")
        for r in rd:
            rows.append((r[0], [float(v) for v in r[1:-1]], int(r[-1])))
    return rows


def choose_backend(forest: Forest, check: BackendCheck) -> str:
    """Python only if every check row gets exactly R's votes; else Rscript."""
    check.mismatches = 0
    for kind, x, r_votes in check.rows:
        if forest.tp_votes(x) != r_votes:
            check.mismatches += 1
            if not check.first_mismatch:
                check.first_mismatch = f"{kind} row {x}"
    return "python" if check.mismatches == 0 else "rscript"


def _cache_file(*paths: Path) -> Path | None:
    """Where the backend check for these exact files is remembered, or None if disabled."""
    if os.environ.get("PYECSFINDER_CACHE", "1") == "0":
        return None
    base = Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache") / "pyecsfinder"
    key = hashlib.sha256("".join(sha256(p) for p in paths).encode()).hexdigest()[:32]
    return base / f"backend-{key}.json"


def load_model(path: Path | None = None, backend: str = "auto") -> Model:
    """Load the published model, refusing any other file.

    The Python trees are used only if they give R's votes on every check row. That
    check is remembered per checksum of the model, the trees and the check rows, so
    it runs once per installation, not once per run.
    """
    path = Path(path) if path else data_path("final_rf_model.rds")
    digest = sha256(path)
    if digest != MODEL_SHA256:
        raise ModelError(f"{path} is not the published model (SHA-256 {digest})")
    forest, check = None, None
    if backend in ("auto", "python"):
        forest = Forest(data_path("forest.tsv.gz"))
        cache = _cache_file(path, data_path("forest.tsv.gz"), data_path("forest_check.tsv.gz"))
        cached = None
        if cache is not None and cache.exists():
            try:
                cached = json.loads(cache.read_text())["backend"]
            except (OSError, ValueError, KeyError):
                cached = None
        if cached in ("python", "rscript"):
            chosen = cached
        else:
            check = BackendCheck(rows=load_check_rows(data_path("forest_check.tsv.gz")))
            chosen = choose_backend(forest, check)
            if cache is not None:
                try:
                    cache.parent.mkdir(parents=True, exist_ok=True)
                    cache.write_text(json.dumps({"backend": chosen, "model_sha256": digest}))
                except OSError:
                    pass
        if backend == "python" and chosen != "python":
            raise ModelError("Python trees disagree with R on the check rows")
    else:
        chosen = "rscript"
    if chosen == "rscript" and shutil.which("Rscript") is None:
        raise ToolError("the Rscript backend is needed but Rscript is not on PATH")
    return Model(path=path, sha256=digest, n_trees=N_TREES, classes=["FP", "TP"],
                 backend=chosen, forest=forest if chosen == "python" else None, check=check)


def prepare_row(features: dict) -> dict:
    """The R script's input repairs: -inf log E-value to -1e6, missing pair count to 0."""
    row = dict(features)
    if row["log_min_evalue"] == -math.inf:
        row["log_min_evalue"] = -1000000.0
    if row["covarying_bp"] is None or (isinstance(row["covarying_bp"], float)
                                       and math.isnan(row["covarying_bp"])):
        row["covarying_bp"] = 0
    return row


@dataclass
class Prediction:
    probability: float
    label: str


def _rscript_probabilities(model: Model, rows: list) -> list:
    with tempfile.TemporaryDirectory() as tmp:
        inp, out = Path(tmp) / "features.csv", Path(tmp) / "pred.csv"
        with open(inp, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["row"] + FEATURES)
            for i, r in enumerate(rows):
                w.writerow([i] + [repr(float(r[f])) for f in FEATURES])
        r = tools.run_tool(["Rscript", str(data_path("predict.R")), str(model.path), str(inp),
                            str(out)], RSCRIPT_TIMEOUT_S)
        if r.status != "ok":
            raise ToolError(f"Rscript backend {r.status}:\n" + r.stdout[-2000:] + r.stderr[-2000:])
        with open(out) as fh:
            rd = csv.DictReader(fh)
            probs = {int(r["row"]): float(r["probability"]) for r in rd}
    return [probs[i] for i in range(len(rows))]


def predict(model: Model, rows: list, threshold: float) -> list:
    """P(TP) for each feature row, TP when it reaches the threshold."""
    rows = [prepare_row(r) for r in rows]
    if not rows:
        return []
    if model.backend == "python":
        probs = [model.forest.tp_votes([float(r[f]) for f in FEATURES]) / model.n_trees
                 for r in rows]
    else:
        probs = _rscript_probabilities(model, rows)
    return [Prediction(p, "TP" if p >= threshold else "FP") for p in probs]
