"""Window statistics and filters (Java ScanItFast, first half)."""

import math
import re

import pytest

from pyecsfinder import candidate

HOMO = re.compile("homo", re.I)


def rows(*seqs, names=None):
    names = names or ["homo_sapiens.c", "pan_tro.c", "gor_gor.c", "pon_abe.c", "mac_mul.c"][:len(seqs)]
    return list(zip(names, seqs))


def test_normalise_species():
    assert candidate.normalise_species("homo_sapiensAACT01.5_RF00017") == "homo_sapiensAACT01"
    assert candidate.normalise_species("hg38.chr1") == "hg38"
    assert candidate.normalise_species("mouse") == "mouse"


def test_trunc_and_java_double():
    assert candidate.trunc(85.27, 1) == 85.2 and candidate.trunc(-0.19, 1) == -0.1
    assert candidate.trunc(float("nan"), 1) == 0.0
    assert candidate.java_double(92.0) == "92.0" and candidate.java_double(0.16) == "0.16"
    assert candidate.java_double(0.0) == "0.0"


def test_hand_computed_statistics():
    """MPI, sd, entropy, GC and gap content on a 4x4 alignment worked by hand."""
    seqs = ["AAAA", "AAAA", "AAAC", "AA-C"]
    st, reason = candidate.window_stats(rows(*seqs), HOMO)
    assert reason is None and st.n_seqs == 4
    # column identities: 1, 1, 3/6 (gap pairs count), 2/6
    col = [1.0, 1.0, 3 / 6, 2 / 6]
    assert st.mpi == pytest.approx(100 * sum(col) / 4)
    mean = sum(col) / 4
    assert st.mpi_sd == pytest.approx(math.sqrt(sum((c - mean) ** 2 for c in col) / 3))
    assert st.gc == pytest.approx(100 * 2 / 15)
    assert st.gaps == pytest.approx(100 * 1 / 16)
    h = lambda ps: -sum(p * math.log2(p) for p in ps if p)
    # columns: AAAA, AAAA, AAA- (gap counts as a symbol), AACC
    assert st.shannon == pytest.approx((0 + 0 + h([3 / 4, 1 / 4]) + h([2 / 4, 2 / 4])) / 4)


def test_reverse_complement_rows():
    st, _ = candidate.window_stats(rows("ACGT", "ACGA", "ACGG", "ACGC"), HOMO)
    assert st.reverse == ["ACGT", "TCGT", "CCGT", "GCGT"]


def test_gappy_rows_removed_then_too_few():
    """Rows with half or more gaps or N go; three or fewer rows left is the gap filter."""
    st, reason = candidate.window_stats(rows("ACGTAC", "AC----", "ACGTAC", "NNNNAC", "ACGTAC"), HOMO)
    assert st is None and reason == "gap filter"


def test_duplicate_species_kept_once():
    st, reason = candidate.window_stats(
        rows("ACGT", "ACGT", "ACGA", "ACGG", "ACGC",
             names=["homo_s.1", "homo_s.2", "pan_t.c", "gor_g.c", "pon_a.c"]), HOMO)
    assert st.n_seqs == 4 and st.names[0] == "homo_s"


def test_no_reference_species():
    st, reason = candidate.window_stats(
        rows("ACGT", "ACGA", "ACGG", "ACGC", names=["pan_t.c", "gor_g.c", "pon_a.c", "mac_m.c"]), HOMO)
    assert reason == "no reference row"


def test_java_quirk_invalid_character_reads_as_a():
    st, _ = candidate.window_stats(rows("ACGU", "ACGA", "ACGG", "ACGC"), HOMO)
    assert st.forward[0] == "ACGA"


def _rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def test_reverse_strand_loses_its_own_gap_columns():
    """Each reverse row is the reverse complement of the
    forward row after the forward all-gap columns are removed."""
    seqs = ["A-CGTT", "A-CGTA", "A-CGTC", "A-CGTG"]
    st, _ = candidate.window_stats(rows(*seqs), HOMO)
    assert st.forward[0] == "ACGTT" and st.reverse[0] == "AACGT"
    assert st.reverse == [_rc(f) for f in st.forward]


def test_legacy_reverse_strand_drops_mirrored_columns():
    """--legacy (the reverse-strand defect): Java removes the forward indices from the reversed rows."""
    seqs = ["A-CGTT", "A-CGTA", "A-CGTC", "A-CGTG"]
    st, _ = candidate.window_stats(rows(*seqs), HOMO, reverse_strand_columns=False)
    assert st.forward[0] == "ACGTT"
    # The reverse complement of A-CGTT is AACG-T. Removing the gap column gives
    # AACGT; Java removes index 1 instead, keeping the gap and losing an A.
    assert st.reverse[0] == "ACG-T"


def test_reverse_rows_are_true_reverse_complements_on_random_windows():
    """With the fix, reverse rows always equal rc(forward)."""
    import random
    rng = random.Random(17)
    for _ in range(200):
        L = rng.randint(8, 40)
        gapcols = set(rng.sample(range(L), rng.randint(0, 3)))
        base = [rng.choice("ACGT") for _ in range(L)]
        seqs = []
        for _ in range(5):
            s = [("-" if c in gapcols else rng.choice("ACGT-") if rng.random() < 0.1 else base[c])
                 for c in range(L)]
            seqs.append("".join(s))
        st, reason = candidate.window_stats(rows(*seqs), HOMO)
        if st is not None:
            assert st.reverse == [_rc(f) for f in st.forward]


def test_bed_stem_matches_java_format():
    st, _ = candidate.window_stats(rows("ACGTACGT", "ACGTACGA", "ACGTACGG", "ACGTACGC", "ACGTACGT"), HOMO)
    stem = st.bed_stem("chr5", 273, 426)
    parts = stem.split("_")
    assert parts[:4] == ["chr5", "273", "426", "5"] and len(parts) == 9
    assert all(re.fullmatch(r"-?\d+\.\d+", p) for p in parts[4:])


def test_clustal_layout():
    text = candidate.clustal(["a_very_long_species_name_here", "b"], ["AC-G", "ACGG"])
    lines = text.split("\n")
    assert lines[0] == "CLUSTAL format " and lines[2] == "a_very_long_species_" + " " * 5 + "AC-G"
    assert lines[3] == "b" + " " * 24 + "ACGG"


def test_sums_follow_java_not_python():
    """Python 3.12 sum() is compensated; Java adds left to right. Parity needs Java's."""
    col = [0.1] * 10 + [1e-17] * 3
    naive = 0.0
    for v in col:
        naive += v
    assert candidate.java_sum(col) == naive
    assert candidate.java_sum(col) != sum(col) or naive == sum(col)
    assert candidate.java_sum([]) == 0.0
