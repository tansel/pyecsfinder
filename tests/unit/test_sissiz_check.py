"""The start-up SISSIz check (tools.check_sissiz_sci, run.sissiz_sci_gate)."""

import json

import pytest

from pyecsfinder import cli, config as cfg, legacy, run, tools


def test_check_passes_when_sci_ignores_the_seed(fake_bin):
    """Contract: pyecsfinder.tools.check_sissiz_sci: twelve seeds, one positive SCI."""
    c = tools.check_sissiz_sci("SISSIz")
    assert c.passed and len(c.values) == 12 and len(set(c.values)) == 1


def test_check_fails_when_sci_follows_the_seed(fake_bin, monkeypatch):
    """The unpatched SISSIz 3.0 behaviour is detected."""
    monkeypatch.setenv("FAKE_SCI_FOLLOWS_SEED", "1")
    c = tools.check_sissiz_sci("SISSIz")
    assert not c.passed and "differs between seeds" in c.detail


def test_check_fails_when_sissiz_gives_nothing(fake_bin, monkeypatch):
    monkeypatch.setenv("FAKE_FAULTS_IN_CHECK", "1")
    monkeypatch.setenv("FAKE_SISSIZ_NOLINE", "1")
    c = tools.check_sissiz_sci("SISSIz")
    assert not c.passed and "no usable result" in c.detail
    monkeypatch.delenv("FAKE_SISSIZ_NOLINE")
    monkeypatch.setenv("FAKE_SISSIZ_NAN", "1")
    assert not tools.check_sissiz_sci("SISSIz").passed


def test_unpatched_sissiz_refuses_the_run(small_maf, tmp_path, fake_bin, monkeypatch):
    """Outside legacy mode, a seed-dependent SCI stops the run before any work."""
    monkeypatch.setenv("FAKE_SCI_FOLLOWS_SEED", "1")
    with pytest.raises(run.UnpatchedSissiz, match="sissiz-3.0-sci-init.patch"):
        run.run(small_maf, tmp_path / "o", cfg.make_config(threads=1))
    assert not (tmp_path / "o" / "final.csv").exists()


def test_override_is_recorded(small_maf, tmp_path, fake_bin, monkeypatch):
    """--allow-unpatched-sissiz runs, and the run record and warnings say so."""
    monkeypatch.setenv("FAKE_SCI_FOLLOWS_SEED", "1")
    res = run.run(small_maf, tmp_path / "o", cfg.make_config(threads=1, allow_unpatched_sissiz=True))
    rec = json.loads((tmp_path / "o" / "run.json").read_text())
    assert rec["sissiz_sci_check"] == "failed, overridden"
    assert any("unpatched SISSIz" in w for w in res.warnings)


def test_legacy_skips_the_check(small_maf, tmp_path, fake_bin, monkeypatch):
    """Legacy mode makes no check; the Java reference used the unpatched build."""
    monkeypatch.setenv("FAKE_SCI_FOLLOWS_SEED", "1")
    conf = legacy.apply_legacy(cfg.make_config(threads=1), reference_seed=9)
    run.run(small_maf, tmp_path / "o", conf)
    assert json.loads((tmp_path / "o" / "run.json").read_text())["sissiz_sci_check"] == \
        "skipped in legacy mode"
    assert "sissiz_check.aln" not in fake_bin.read_text()


def test_passing_check_is_recorded(small_maf, tmp_path, fake_bin):
    run.run(small_maf, tmp_path / "o", cfg.make_config(threads=1))
    assert json.loads((tmp_path / "o" / "run.json").read_text())["sissiz_sci_check"] == "passed"


def test_cli_explains_the_refusal(small_maf, tmp_path, fake_bin, monkeypatch, capsys):
    monkeypatch.setenv("FAKE_SCI_FOLLOWS_SEED", "1")
    assert cli.main(["-i", str(small_maf), "-o", str(tmp_path / "o"), "-c", "1"]) == 2
    err = capsys.readouterr().err
    assert "unpatched SISSIz 3.0" in err and "--allow-unpatched-sissiz" in err
    assert cli.main(["-i", str(small_maf), "-o", str(tmp_path / "o2"), "-c", "1",
                     "--allow-unpatched-sissiz"]) == 0
