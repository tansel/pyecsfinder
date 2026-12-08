"""Where every random number comes from."""

from __future__ import annotations

import hashlib

SEED_MAX = 2147483647  # SISSIz reads its seed as a C int and aborts on 0


def derive_seed(run_seed: int, candidate_id: str) -> int:
    """A candidate's SISSIz seed: stable across processes, machines and Python versions.

    Uses SHA-256, never the built-in hash(), which is salted per process.
    """
    digest = hashlib.sha256(f"{run_seed}\x1f{candidate_id}".encode()).digest()
    return int.from_bytes(digest[:8], "big") % SEED_MAX + 1


def sissiz_seed(config, candidate_id: str) -> int:
    """The seed passed to SISSIz: the run seed itself in legacy mode, else derived."""
    if config.legacy:
        return config.seed
    return derive_seed(config.seed, candidate_id)


def rscape_seed() -> int:
    """R-scape's seed, always stated."""
    return 42
