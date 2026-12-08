"""PyECSFinder: evolutionarily conserved RNA structures from genome alignments.

A Python reimplementation of ECSFinder (Gaonac'h-Lovejoy et al., NAR 2025,
gkaf780).
"""

__version__ = "0.1.1"

from .api import scan, score, load_model, vote_runs  # noqa: E402

__all__ = ["scan", "score", "load_model", "vote_runs", "__version__"]
