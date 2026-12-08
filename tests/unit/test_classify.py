"""The published random forest."""

import math
import shutil
import subprocess

import pytest

from pyecsfinder import classify
from pyecsfinder.features import FEATURES


@pytest.fixture(scope="module")
def model():
    return classify.load_model()


def test_python_trees_reproduce_r_exactly(model):
    """Contract: pyecsfinder.classify.choose_backend: Python only if every check row matches."""
    assert model.backend == "python"
    assert model.check.mismatches == 0
    kinds = {k for k, _, _ in model.check.rows}
    assert kinds == {"train", "split", "outside"} and len(model.check.rows) == 4236


def test_one_wrong_vote_selects_rscript(model):
    """Contract: pyecsfinder.classify.choose_backend: a single mismatch selects Rscript."""
    kind, x, votes = model.check.rows[0]
    check = classify.BackendCheck(rows=[(kind, x, votes + 1)] + model.check.rows[1:5])
    assert classify.choose_backend(classify.Forest(classify.data_path("forest.tsv.gz")), check) == "rscript"
    assert check.mismatches == 1 and check.first_mismatch.startswith("train")


def test_load_model_refuses_another_file(tmp_path):
    """Contract: pyecsfinder.classify.load_model: only the published model."""
    fake = tmp_path / "final_rf_model.rds"
    fake.write_bytes(b"not the model")
    with pytest.raises(ValueError, match="not the published model"):
        classify.load_model(fake)


def test_model_identity(model):
    """Contract: pyecsfinder.classify.load_model: checksum, 500 trees, FP/TP."""
    assert model.sha256 == classify.MODEL_SHA256 and model.n_trees == 500
    assert model.classes == ["FP", "TP"]


def test_prepare_row_repairs():
    """Contract: pyecsfinder.classify.prepare_row: the R script's input repairs."""
    base = dict.fromkeys(FEATURES, 1.0)
    assert classify.prepare_row({**base, "log_min_evalue": -math.inf})["log_min_evalue"] == -1e6
    assert classify.prepare_row({**base, "covarying_bp": None})["covarying_bp"] == 0
    assert classify.prepare_row({**base, "covarying_bp": float("nan")})["covarying_bp"] == 0
    assert classify.prepare_row(base) == base


def test_predict_threshold_is_inclusive(model):
    """Contract: pyecsfinder.classify.predict: TP exactly when p >= threshold."""
    kind, x, votes = model.check.rows[0]
    row = dict(zip(FEATURES, x))
    p = votes / 500
    assert classify.predict(model, [row], p)[0].label == "TP"
    assert classify.predict(model, [row], min(1.0, p + 0.001))[0].label == "FP"
    assert classify.predict(model, [], 0.5) == []


def test_training_set_operating_point(model):
    """The default threshold on the training rows gives the review's numbers: 5.2% FPR, 29.1% TPR.

    These are out-of-bag figures in R; in-sample votes are higher, so this pins only that
    the threshold is applied as R applies it, on the stored votes.
    """
    train = [(x, v) for k, x, v in model.check.rows if k == "train"]
    preds = classify.predict(model, [dict(zip(FEATURES, x)) for x, _ in train], 0.679)
    assert all((p.label == "TP") == (v / 500 >= 0.679) for p, (_, v) in zip(preds, train))


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not installed")
def test_rscript_backend_agrees_with_python(model):
    """Fallback: the Rscript backend gives the same probabilities (needs caret)."""
    probe = subprocess.run(["Rscript", "-e", "library(caret); library(randomForest)"],
                           capture_output=True)
    if probe.returncode != 0:
        pytest.skip("caret or randomForest not installed for Rscript")
    rows = [dict(zip(FEATURES, x)) for _, x, _ in model.check.rows[::400]]
    r_model = classify.load_model(backend="rscript")
    assert r_model.backend == "rscript"
    py = classify.predict(model, rows, 0.679)
    rs = classify.predict(r_model, rows, 0.679)
    assert [p.probability for p in py] == pytest.approx([p.probability for p in rs], abs=1e-12)


def test_backend_check_is_cached_per_checksum(tmp_path, monkeypatch):
    """The 4,236-row check runs once per model, trees and check-file checksum."""
    monkeypatch.setenv("PYECSFINDER_CACHE", "1")
    monkeypatch.setenv("XDG_CACHE_HOME", str(tmp_path))
    first = classify.load_model()
    assert first.check is not None and first.backend == "python"
    files = list((tmp_path / "pyecsfinder").glob("backend-*.json"))
    assert len(files) == 1
    second = classify.load_model()
    assert second.check is None and second.backend == "python"
    files[0].write_text("not json")
    assert classify.load_model().check is not None      # a bad cache entry is ignored


def test_rscript_backend_needs_rscript(monkeypatch, tmp_path):
    from pyecsfinder.errors import ToolError
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(ToolError, match="Rscript"):
        classify.load_model(backend="rscript")
