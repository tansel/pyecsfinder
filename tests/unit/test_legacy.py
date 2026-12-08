"""Legacy mode, parity comparison and the tool-version bar."""

import math

import pytest

from pyecsfinder import config as cfg, legacy


def test_fixes_are_the_recorded_five():
    """Contract: pyecsfinder.legacy.fixes."""
    assert legacy.fixes() == ["both_strands", "gap_first_start", "minus_strand_offset",
                              "reference_row", "fresh_outputs", "reverse_strand_columns",
                              "maf_blocks"]


def test_apply_legacy():
    """Contract: pyecsfinder.legacy.apply_legacy: no fixes, the reference seed."""
    c = legacy.apply_legacy(cfg.make_config(seed=5, threshold=0.5), reference_seed=99)
    assert c.legacy and c.active_fixes == () and c.seed == 99 and c.threshold == 0.5


F = {"a": 1.0, "b": -2.0}


def test_compare_runs_equal_and_each_way_of_differing():
    """Contract: pyecsfinder.legacy.compare_runs."""
    same = legacy.compare_runs({"x": F}, {"x": dict(F)}, {"x": "TP"}, {"x": "TP"})
    assert same.equal and same.max_rel_diff == 0.0
    close = legacy.compare_runs({"x": {"a": 1.0 + 1e-12, "b": -2.0}}, {"x": F}, {}, {})
    assert close.equal
    far = legacy.compare_runs({"x": {"a": 1.0 + 1e-6, "b": -2.0}}, {"x": F}, {}, {})
    assert not far.equal and far.worst == "x:a"
    assert legacy.compare_runs({"x": F, "y": F}, {"x": F}, {}, {}).n_only_python == 1
    assert legacy.compare_runs({}, {"x": F}, {}, {}).n_only_java == 1
    assert legacy.compare_runs({"x": F}, {"x": F}, {"x": "TP"}, {"x": "FP"}).n_label_mismatch == 1


def test_compare_runs_special_values():
    nan = {"a": math.nan, "b": math.inf}
    assert legacy.compare_runs({"x": nan}, {"x": dict(nan)}, {}, {}).equal
    assert not legacy.compare_runs({"x": {"a": 0.0, "b": math.inf}}, {"x": nan}, {}, {}).equal


def key(i):
    return ("chr1", i, i + 60, "+")


def test_version_bar_passes_and_fails():
    """Contract: pyecsfinder.legacy.version_bar: 99% calls and 1% median."""
    old = {key(i): ("TP" if i % 3 else "FP", {"a": 1.0, "b": 2.0}) for i in range(200)}
    new = {k: (lab, {"a": 1.001, "b": 2.0}) for k, (lab, _) in old.items()}
    good = legacy.version_bar(538, 538, new, old)
    assert good.passed and good.call_agreement == 1.0 and good.n_unpaired == 0
    flipped = dict(new)
    for k in list(flipped)[:3]:
        flipped[k] = ("FP" if flipped[k][0] == "TP" else "TP", flipped[k][1])
    bad = legacy.version_bar(538, 538, flipped, old)
    assert not bad.passed and bad.n_disagree == 3
    drift = {k: (lab, {"a": 1.05, "b": 2.1}) for k, (lab, _) in old.items()}
    assert not legacy.version_bar(538, 538, drift, old).passed


def test_version_bar_counts_unpaired_candidates():
    """Contract: pyecsfinder.legacy.version_bar: one side only counts as a disagreement."""
    old = {key(i): ("TP", {"a": 1.0}) for i in range(100)}
    new = {key(i): ("TP", {"a": 1.0}) for i in range(1, 101)}
    r = legacy.version_bar(538, 538, new, old)
    assert r.n_unpaired == 2 and r.n_disagree == 2 and r.call_agreement == pytest.approx(1 - 2 / 101)


def test_version_bar_needs_every_counted_block():
    """Contract: pyecsfinder.legacy.version_bar: pre n_blocks == expected_blocks > 0."""
    for n, expected in ((10, 538), (0, 0)):
        with pytest.raises(Exception) as exc:
            legacy.version_bar(n, expected, {}, {})
        # the contract's Violation when contracts are enforced, else the function's own check
        assert "Violation" in type(exc.value).__name__ or isinstance(exc.value, ValueError)


def test_count_hybrid_blocks(tmp_path):
    """Contract: pyecsfinder.legacy.count_hybrid_blocks: counts */*.maf only."""
    for fam in ("tRNA", "miRNA"):
        (tmp_path / fam).mkdir()
        for i in range(3):
            (tmp_path / fam / f"b{i}.maf").write_text("")
        (tmp_path / fam / "notes.txt").write_text("")
    assert legacy.count_hybrid_blocks(tmp_path) == 6
