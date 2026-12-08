"""Command line and library API."""

import pytest

from pyecsfinder import api, cli, config as cfg, seeds


def conf(*argv):
    return cli.config_from_args(cli.parser().parse_args(["-i", "x.maf", "-o", "out", *argv]))


def test_java_flags_and_defaults():
    c = conf()
    assert c == cfg.java_defaults()
    c = conf("-c", "8", "-g", "30", "-sszr", "-5", "-mpi", "70", "-ref", "/^hg38\\./", "-maxbp", "150",
             "-threshold", "0.8", "-mafft", "-maxblock", "1000", "-overlap", "100", "-v")
    assert (c.threads, c.max_gaps, c.sszr, c.min_mpi, c.ref, c.max_bp_span, c.threshold) == \
        (8, 30, -5.0, 70, "/^hg38\\./", 150, 0.8)
    assert c.realign and c.max_block == 1000 and c.overlap == 100 and c.verbose


def test_paper_and_legacy_flags():
    p = conf("--paper")
    assert (p.sszr, p.realign, p.merge_overlaps) == (0.0, True, True)
    l = conf("--legacy", "--seed", "55")
    assert l.legacy and l.active_fixes == () and l.seed == 55


def test_random_seed_is_valid():
    s = conf("--seed", "random").seed
    assert 1 <= s <= seeds.SEED_MAX


@pytest.mark.parametrize("argv,fragment", [
    (["-threshold", "1.5"], "threshold"),
    (["-overlap", "5000"], "overlap"),
    (["--seed", "abc"], "--seed"),
    (["--seed", "0"], "seed"),
    (["-c", "0"], "threads"),
])
def test_bad_values_exit_2_with_a_message(argv, fragment, capsys):
    assert cli.main(["-i", "x.maf", "-o", "out", *argv]) == 2
    assert fragment in capsys.readouterr().err


def test_missing_required_arguments():
    with pytest.raises(SystemExit) as exc:
        cli.main(["-o", "out"])
    assert exc.value.code == 2


def test_missing_input_is_an_error(tmp_path, fake_bin, capsys):
    assert cli.main(["-i", str(tmp_path / "none.maf"), "-o", str(tmp_path / "o")]) == 2
    assert "does not exist" in capsys.readouterr().err


def test_block_flags_without_mafft_warn(small_maf, tmp_path, fake_bin, capsys):
    rc = cli.main(["-i", str(small_maf), "-o", str(tmp_path / "o"), "-c", "1", "-maxblock", "900"])
    out = capsys.readouterr()
    assert rc == 0 and "only apply with -mafft" in out.err and "candidates" in out.out


def test_api_scan_and_score(small_maf, tmp_path, fake_bin):
    res = api.scan(small_maf, tmp_path / "o", threads=1, threshold=0.0)
    assert res.n_kept > 0
    probs = api.score([o.features for o, _ in res.predictions], threshold=0.0)
    assert [p.probability for p in probs] == [p.probability for _, p in res.predictions]
    with pytest.raises(TypeError):
        api.scan(small_maf, tmp_path / "o2", config=cfg.java_defaults(), threads=2)
    assert api.load_model().backend == "python"
