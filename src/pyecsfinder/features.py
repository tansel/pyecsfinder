"""The nine model features and the tool-output parsers.

Names, order and normalisation are the Java final.csv's, including its
quirks: MPI truncated to one decimal, energies over (interval length - 1), and
an E-value of 9999 when R-scape writes no helix file.
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from pathlib import Path

FEATURES = ["min_energy", "pseudo_energy", "log_min_evalue", "covarying_bp", "MPI",
            "average_MFE_sample", "sd_sample", "zscore", "sci"]
JAVA_MAX = 1.7976931348623157e308   # Double.MAX_VALUE: Java's "no match" minimum
NO_HELIX_EVALUE = 9999.0


def feature_names() -> list:
    return list(FEATURES)


def java_length(interval) -> int:
    """Java's divisor: name_file end minus start, one less than the interval length."""
    return interval.end - interval.start - 1


@dataclass
class SissizResult:
    sci: float
    background_mean: float
    background_sd: float
    zscore: float


@dataclass
class Energies:
    mfe: float           # RNAalifold's energy term
    covariation: float   # its covariation (pseudo-energy) term


@dataclass
class RscapeResult:
    min_evalue: float | None   # None when R-scape wrote no helix file
    covarying_pairs: float


class ParseError(ValueError):
    """Tool output that Java could not have parsed either."""


def java_parse_double(text: str) -> float:
    """Double.parseDouble: refuses "nan"/"inf" spellings Python would accept."""
    t = text.strip()
    if t in ("NaN", "Infinity", "-Infinity", "+Infinity"):
        return float(t.replace("Infinity", "inf"))
    if not re.fullmatch(r"[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?[dDfF]?", t):
        raise ParseError(f"not a Java double: {text!r}")
    return float(t.rstrip("dDfF"))


def parse_sissiz(stdout: str) -> SissizResult | None:
    """The fields Java reads from SISSIz: the line after "TREE...;" with >12 fields."""
    for line in stdout.splitlines():
        if line.startswith("TREE"):
            parts = line.split(";")
            if len(parts) > 1 and parts[1].strip().startswith("sissiz"):
                tab = parts[1].strip().split()
                if len(tab) <= 12:
                    return None
                return SissizResult(sci=java_parse_double(tab[7]),
                                    background_mean=java_parse_double(tab[10]),
                                    background_sd=java_parse_double(tab[11]),
                                    zscore=java_parse_double(tab[12]))
    return None


_ENERGY = re.compile(r"\(([^=]+)=([^+]+)\+([^)]+)\)")


def parse_rnaalifold(stdout: str) -> Energies:
    """FilterOutput.processTxtFile: the last "(total = energy + covariation)" line."""
    e = Energies(0.0, 0.0)
    for line in stdout.splitlines():
        m = _ENERGY.search(line)
        if m:
            e = Energies(java_parse_double(m.group(2).replace(")", "")),
                         java_parse_double(m.group(3).replace(")", "")))
    return e


def consensus_structure(stdout: str) -> str:
    """The dot-bracket consensus structure on RNAalifold's energy line, or ""."""
    for line in reversed(stdout.splitlines()):
        if _ENERGY.search(line):
            token = line.split(" (", 1)[0].strip()
            if token and set(token) <= set(".()[]{}<>,_|-"):
                return token
    return ""


def _min_matching(path: Path, prefix: str) -> float:
    """FilterOutput.processFile: the minimum value after prefix, or Java's MAX_VALUE."""
    pat = re.compile(re.escape(prefix) + r"([^ ]*)")
    vals = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        m = pat.search(line)
        if m:
            vals.append(java_parse_double(m.group(1)))
    return min(vals) if vals else JAVA_MAX


def parse_rscape(workdir: Path, stem: str) -> RscapeResult:
    """R-scape's helix E-value and covarying pair count, from its output files."""
    clean = stem.replace(".", "_")
    helix = workdir / f"{clean}_0001.helixcov"
    power = workdir / f"{clean}_0001.power"
    ev = _min_matching(helix, "E-value: ") if helix.exists() else None
    cov = _min_matching(power, "# BPAIRS observed to covary ") if power.exists() else 0.0
    return RscapeResult(min_evalue=ev, covarying_pairs=cov)


def build_features(energies: Energies, rscape: RscapeResult, sissiz: SissizResult,
                   mpi: float, length: int) -> dict:
    """One candidate's nine features, in final.csv order."""
    ev = NO_HELIX_EVALUE if rscape.min_evalue is None else rscape.min_evalue
    log_ev = math.log10(ev) if ev > 0 else (-math.inf if ev == 0 else math.nan)
    return {
        "min_energy": energies.mfe / length,
        "pseudo_energy": energies.covariation / length,
        "log_min_evalue": log_ev,
        "covarying_bp": rscape.covarying_pairs,
        "MPI": math.floor(10 * mpi) / 10,
        "average_MFE_sample": sissiz.background_mean / length,
        "sd_sample": sissiz.background_sd,
        "zscore": sissiz.zscore,
        "sci": sissiz.sci,
    }
