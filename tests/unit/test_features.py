"""Features and tool-output parsing."""

import math

import pytest

from pyecsfinder import coords, features as F


def test_feature_names_are_the_java_columns():
    """Contract: pyecsfinder.features.feature_names."""
    assert F.feature_names() == ["min_energy", "pseudo_energy", "log_min_evalue", "covarying_bp",
                                 "MPI", "average_MFE_sample", "sd_sample", "zscore", "sci"]


def test_java_length_is_interval_length_minus_one():
    """Contract: pyecsfinder.features.java_length."""
    assert F.java_length(coords.Interval("c", 272, 426, "+")) == 153


REAL_SISSIZ = ("TREE: ((a:0.1,b:0.2):0.1,c:0.3);sissiz-di\tone.aln\t5\t51\t0.5922\t0.6018\t0.0274\t"
               "0.7554\tnan\t-9.79\t-11.57\t4.04\t0.44")


def test_parse_sissiz_reads_the_java_columns():
    r = F.parse_sissiz("# header\n" + REAL_SISSIZ + "\n")
    assert (r.sci, r.background_mean, r.background_sd, r.zscore) == (0.7554, -11.57, 4.04, 0.44)
    assert F.parse_sissiz("no tree line") is None
    assert F.parse_sissiz("TREE: x;sissiz-di\t1\t2") is None          # too few fields


def test_parse_sissiz_refuses_what_java_refuses():
    """Java's parseDouble rejects "nan": such a candidate is a tool error, as in Java."""
    bad = REAL_SISSIZ.replace("\t0.7554\t", "\tnan\t")
    with pytest.raises(F.ParseError):
        F.parse_sissiz(bad)
    assert F.java_parse_double("NaN") != F.java_parse_double("NaN")   # Java's own spelling works
    assert F.java_parse_double("-1.5e3") == -1500.0


def test_parse_rnaalifold_takes_the_last_energy_line():
    out = "CGUA\n((..)) ( -5.54 = -4.00 +  -1.54)\n((..)) (-12.30 = -10.50 +  -1.80)\n"
    e = F.parse_rnaalifold(out)
    assert (e.mfe, e.covariation) == (-10.5, -1.8)
    assert F.parse_rnaalifold("nothing") == F.Energies(0.0, 0.0)


def test_parse_rscape_files(tmp_path):
    (tmp_path / "x_1_0001.helixcov").write_text(
        "# aggregated LANCASTER  E-value: 0.204586 P-value: 0.06\n#  E-value: 0.01 \n")
    (tmp_path / "x_1_0001.power").write_text("# BPAIRS observed to covary 3\n")
    r = F.parse_rscape(tmp_path, "x.1")
    assert (r.min_evalue, r.covarying_pairs) == (0.01, 3.0)


def test_parse_rscape_missing_and_empty_files(tmp_path):
    """No helix file: E-value None (9999 later). A helix file with no E-value: Java's MAX_VALUE."""
    r = F.parse_rscape(tmp_path, "none")
    assert (r.min_evalue, r.covarying_pairs) == (None, 0.0)
    (tmp_path / "e_0001.helixcov").write_text("# no values here\n")
    assert F.parse_rscape(tmp_path, "e").min_evalue == F.JAVA_MAX


def test_build_features_normalisation():
    """Contract: pyecsfinder.features.build_features: Java normalisation."""
    f = F.build_features(F.Energies(-30.0, -6.0), F.RscapeResult(None, 2),
                         F.SissizResult(0.8, -20.0, 3.5, -4.2), mpi=72.39, length=150)
    assert f == {"min_energy": -0.2, "pseudo_energy": -0.04, "log_min_evalue": math.log10(9999),
                 "covarying_bp": 2, "MPI": 72.3, "average_MFE_sample": -20.0 / 150,
                 "sd_sample": 3.5, "zscore": -4.2, "sci": 0.8}


def test_build_features_evalue_edges():
    s = F.SissizResult(0.8, -20.0, 3.5, -4.2)
    zero = F.build_features(F.Energies(0, 0), F.RscapeResult(0.0, 0), s, 50.0, 10)
    assert zero["log_min_evalue"] == -math.inf
    big = F.build_features(F.Energies(0, 0), F.RscapeResult(F.JAVA_MAX, 0), s, 50.0, 10)
    assert big["log_min_evalue"] == pytest.approx(308.2547155599167)
