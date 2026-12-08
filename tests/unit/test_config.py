"""Run parameters, Java defaults and the paper preset."""

import dataclasses

import pytest

from pyecsfinder import config as cfg
from pyecsfinder.legacy import FIXES


def test_java_defaults_are_the_java_values():
    """Contract: pyecsfinder.config.java_defaults: the Java defaults, unchanged."""
    c = cfg.java_defaults()
    assert (c.threshold, c.sszr, c.threads, c.max_gaps, c.min_mpi) == (0.679, -3.0, 4, 50, 50)
    assert (c.max_bp_span, c.max_block, c.overlap, c.timeout_s) == (300, 5000, 300, 300)
    assert c.ref == "homo" and not c.realign and not c.merge_overlaps and not c.legacy
    assert c.active_fixes == FIXES and c.rscape_seed == 42


def test_paper_preset_changes_only_three_settings():
    """Contract: pyecsfinder.config.paper_preset: only sszr, realign, merge_overlaps change."""
    base = cfg.make_config(threshold=0.5, seed=99, max_bp_span=200, threads=2)
    p = cfg.paper_preset(base)
    changed = {f.name for f in dataclasses.fields(base) if getattr(base, f.name) != getattr(p, f.name)}
    assert changed == {"sszr", "realign", "merge_overlaps"}
    assert (p.sszr, p.realign, p.merge_overlaps) == (0.0, True, True)


@pytest.mark.parametrize("values,fragment", [
    ({"threshold": 1.5}, "threshold"),
    ({"threshold": -0.1}, "threshold"),
    ({"threshold": "0.5"}, "threshold must be a number"),
    ({"threads": 0}, "threads"),
    ({"max_gaps": 101}, "max_gaps"),
    ({"min_mpi": -1}, "min_mpi"),
    ({"max_bp_span": 0}, "max_bp_span"),
    ({"max_block": 0}, "max_block"),
    ({"overlap": 5000}, "overlap"),
    ({"overlap": 100, "max_block": 100}, "overlap"),
    ({"overlap": -1}, "overlap"),
    ({"timeout_s": -5}, "timeout_s"),
    ({"seed": 0}, "seed"),
    ({"seed": 2147483648}, "seed"),
    ({"seed": True}, "seed must be an integer"),
    ({"rscape_seed": 7}, "rscape_seed"),
    ({"ref": ""}, "ref"),
    ({"realign": "yes"}, "realign"),
    ({"active_fixes": ("both_strands", "made_up")}, "unknown fixes"),
    ({"colour": "blue"}, "unknown parameters"),
])
def test_check_params_rejects_each_bad_value(values, fragment):
    """Contract: pyecsfinder.config.check_params: one message per problem."""
    msgs = cfg.check_params(values)
    assert any(fragment in m for m in msgs), msgs


def test_check_params_accepts_boundaries():
    """Contract: pyecsfinder.config.check_params: the edges of each range are valid."""
    edges = {"threshold": 0.0, "threads": 1, "max_gaps": 100, "min_mpi": 0, "max_bp_span": 1,
             "max_block": 2, "overlap": 1, "timeout_s": 0, "seed": 2147483647}
    assert cfg.check_params(edges) == []
    assert cfg.check_params({"threshold": 1.0, "seed": 1}) == []


def test_make_config_reports_every_problem_at_once():
    """Contract: pyecsfinder.config.check_params: all messages, not just the first."""
    with pytest.raises(ValueError) as exc:
        cfg.make_config(threshold=2.0, threads=0, seed=0)
    text = str(exc.value)
    assert "threshold" in text and "threads" in text and "seed" in text


def test_injection_like_strings_are_plain_values():
    """Security: a -ref value is a pattern, never executed or used as a path."""
    for ref in ["'; DROP TABLE x; --", "<script>alert(1)</script>", "../../etc/passwd", "$(rm -rf /)"]:
        c = cfg.make_config(ref=ref)
        assert c.ref == ref


def test_record_and_fix_lookup():
    """Contract: pyecsfinder.config.RunConfig: class invariants hold on every method."""
    c = cfg.make_config(active_fixes=("both_strands",))
    assert c.fix("both_strands") and not c.fix("fresh_outputs")
    rec = c.to_record()
    assert rec["active_fixes"] == ["both_strands"] and rec["seed"] == cfg.DEFAULT_SEED
