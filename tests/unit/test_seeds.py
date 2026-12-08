"""Seeds."""

import os
import subprocess
import sys

from pyecsfinder import config as cfg, legacy, seeds


def test_derive_seed_is_stable_across_processes():
    """Contract: pyecsfinder.seeds.derive_seed: same in any process."""
    here = seeds.derive_seed(1234, "b1.p1.r3.c10-80:sense")
    code = "from pyecsfinder import seeds; print(seeds.derive_seed(1234, 'b1.p1.r3.c10-80:sense'))"
    for hashseed in ("0", "1", "random"):
        out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                             env={**os.environ, "PYTHONHASHSEED": hashseed, "PYECSFINDER_ENFORCE": "0"},
                             check=True).stdout.strip()
        assert int(out) == here


def test_derive_seed_golden_value():
    """Contract: pyecsfinder.seeds.derive_seed: a pinned value, so a change is noticed."""
    assert seeds.derive_seed(1, "x") == 1979823449


def test_derive_seed_range_and_spread():
    """Contract: pyecsfinder.seeds.derive_seed: 1 to 2^31-1, never 0."""
    got = {seeds.derive_seed(s, f"c{i}") for s in (1, 2147483647) for i in range(500)}
    assert all(1 <= x <= seeds.SEED_MAX for x in got)
    assert len(got) == 1000
    assert seeds.derive_seed(5, "a") != seeds.derive_seed(5, "b")
    assert seeds.derive_seed(5, "a") != seeds.derive_seed(6, "a")


def test_legacy_uses_one_constant_seed():
    """Contract: pyecsfinder.seeds.sissiz_seed: legacy mode passes the run seed itself."""
    c = legacy.apply_legacy(cfg.java_defaults(), reference_seed=777)
    assert {seeds.sissiz_seed(c, f"w{i}") for i in range(20)} == {777}
    d = cfg.make_config(seed=777)
    assert len({seeds.sissiz_seed(d, f"w{i}") for i in range(20)}) == 20


def test_rscape_seed_is_42():
    """Contract: pyecsfinder.seeds.rscape_seed: always stated, 42."""
    assert seeds.rscape_seed() == 42
