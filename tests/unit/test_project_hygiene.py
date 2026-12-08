"""Project-level checks: no secrets, data files intact, every fix documented."""

import hashlib
import re
from pathlib import Path

from conftest import ROOT

SRC = ROOT / "src" / "pyecsfinder"


def test_no_hardcoded_secrets():
    """Security: no credentials, keys or tokens in the source tree."""
    pattern = re.compile(r"(api[_-]?key|secret|password|token|BEGIN (RSA|EC|OPENSSH) PRIVATE)"
                         r"\s*[:=]\s*['\"][^'\"]{8,}", re.I)
    hits = [f"{p}:{i}" for p in SRC.rglob("*.py")
            for i, line in enumerate(p.read_text().splitlines(), 1) if pattern.search(line)]
    assert not hits, hits


def test_package_data_matches_its_checksums():
    """The model and the exported forest are the files that were checked in."""
    for line in (SRC / "data" / "SHA256SUMS").read_text().splitlines():
        digest, name = line.split()
        assert hashlib.sha256((SRC / "data" / name).read_bytes()).hexdigest() == digest, name


def test_every_fix_is_documented():
    """Each deliberate difference from Java has a comment saying what it fixes."""
    src = (SRC / "legacy.py").read_text()
    from pyecsfinder.legacy import FIXES
    for fix in FIXES:
        line = next(l for l in src.splitlines() if f'"{fix}"' in l and "#" in l)
        assert line.split("#", 1)[1].strip(), fix
