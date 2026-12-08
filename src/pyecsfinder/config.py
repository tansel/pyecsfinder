"""Run parameters, the Java defaults and the paper preset."""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass, field

from .errors import ConfigError
from .legacy import FIXES

SEED_MAX = 2147483647
DEFAULT_SEED = 1234  # documented default run seed


@dataclass(frozen=True)
class RunConfig:
    """Validated run parameters. Build one with make_config(), never directly."""

    threshold: float = 0.679
    sszr: float = -3.0
    threads: int = 4
    max_gaps: int = 50
    min_mpi: int = 50
    max_bp_span: int = 300
    max_block: int = 5000
    overlap: int = 300
    timeout_s: int = 300
    seed: int = DEFAULT_SEED
    rscape_seed: int = 42
    ref: str = "homo"
    realign: bool = False
    merge_overlaps: bool = False
    legacy: bool = False
    allow_unpatched_sissiz: bool = False
    regions: str | None = None          # BED file: only blocks overlapping these
    chroms: tuple = ()                  # only blocks on these reference contigs
    shard: tuple | None = None          # (k, N): only blocks with (number - 1) % N == k - 1
    prefilter: bool = False             # skip near-duplicate windows before SISSIz
    active_fixes: tuple = field(default=FIXES)
    verbose: bool = False

    def to_record(self) -> dict:
        """The parameters as written to the run record."""
        rec = dataclasses.asdict(self)
        rec["active_fixes"] = list(self.active_fixes)
        rec["chroms"] = list(self.chroms)
        rec["shard"] = None if self.shard is None else f"{self.shard[0]}/{self.shard[1]}"
        return rec

    def fix(self, name: str) -> bool:
        """Whether a deliberate difference from Java is switched on."""
        return name in self.active_fixes


def _field_defaults() -> dict:
    return {f.name: f.default for f in dataclasses.fields(RunConfig)}


def check_params(values: dict) -> list:
    """One message per problem in a set of parameter values; empty when valid."""
    v = {**_field_defaults(), **values}
    msgs = []

    def num(name, kind):
        x = v[name]
        if kind is int and (isinstance(x, bool) or not isinstance(x, int)):
            msgs.append(f"{name} must be an integer, got {x!r}")
            return None
        if kind is float and (isinstance(x, bool) or not isinstance(x, (int, float))):
            msgs.append(f"{name} must be a number, got {x!r}")
            return None
        return x

    t = num("threshold", float)
    if t is not None and not (0.0 <= t <= 1.0):
        msgs.append(f"threshold must be between 0 and 1, got {t}")
    num("sszr", float)
    th = num("threads", int)
    if th is not None and th < 1:
        msgs.append(f"threads must be at least 1, got {th}")
    for name in ("max_gaps", "min_mpi"):
        x = num(name, int)
        if x is not None and not (0 <= x <= 100):
            msgs.append(f"{name} must be between 0 and 100, got {x}")
    for name in ("max_bp_span", "max_block"):
        x = num(name, int)
        if x is not None and x < 1:
            msgs.append(f"{name} must be at least 1, got {x}")
    ov, mb = num("overlap", int), v["max_block"]
    if ov is not None and isinstance(mb, int) and not (0 <= ov < mb):
        msgs.append(f"overlap must be at least 0 and smaller than max_block, got {ov} and {mb}")
    to = num("timeout_s", int)
    if to is not None and to < 0:
        msgs.append(f"timeout_s must be 0 (no timeout) or more, got {to}")
    sd = num("seed", int)
    if sd is not None and not (1 <= sd <= SEED_MAX):
        msgs.append(f"seed must be between 1 and {SEED_MAX}, got {sd}")
    if v["rscape_seed"] != 42:
        msgs.append("rscape_seed is fixed at 42")
    if not isinstance(v["ref"], str) or not v["ref"]:
        msgs.append("ref must be a non-empty species name or /regex/")
    sh = v["shard"]
    if sh is not None and not (isinstance(sh, tuple) and len(sh) == 2
                               and all(isinstance(x, int) and not isinstance(x, bool) for x in sh)
                               and 1 <= sh[0] <= sh[1]):
        msgs.append(f"shard must be k/N with 1 <= k <= N, got {sh!r}")
    if v["regions"] is not None and not isinstance(v["regions"], str):
        msgs.append("regions must be the path of a BED file")
    if not isinstance(v["chroms"], tuple) or not all(isinstance(c, str) and c for c in v["chroms"]):
        msgs.append("chroms must be a tuple of contig names")
    for name in ("realign", "merge_overlaps", "legacy", "verbose", "allow_unpatched_sissiz",
                 "prefilter"):
        if not isinstance(v[name], bool):
            msgs.append(f"{name} must be true or false")
    unknown = [f for f in v["active_fixes"] if f not in FIXES]
    if unknown:
        msgs.append(f"unknown fixes: {', '.join(map(str, unknown))}")
    extra = sorted(set(values) - set(_field_defaults()))
    if extra:
        msgs.append(f"unknown parameters: {', '.join(extra)}")
    return msgs


def make_config(paper: bool = False, **values) -> RunConfig:
    """Build a RunConfig, refusing invalid values with every message at once.

    legacy=True is applied through legacy.apply_legacy (every fix off, the run seed as
    the one SISSIz seed) and paper=True through paper_preset, so no half-legacy or
    half-paper configuration can be built.
    """
    v = dict(values)
    legacy_mode = v.pop("legacy", False)
    for key in ("active_fixes", "chroms"):
        if key in v and isinstance(v[key], list):
            v[key] = tuple(v[key])
    if isinstance(v.get("shard"), list):
        v["shard"] = tuple(v["shard"])
    msgs = check_params({**v, "legacy": legacy_mode} if legacy_mode is not False else v)
    if msgs:
        raise ConfigError("; ".join(msgs))
    conf = RunConfig(**v)
    if paper:
        conf = paper_preset(conf)
    if legacy_mode is True:
        from .legacy import apply_legacy
        conf = apply_legacy(conf, reference_seed=conf.seed)
    return conf


def java_defaults() -> RunConfig:
    """The Java ECSFinder defaults, unchanged."""
    return RunConfig()


def paper_preset(base: RunConfig) -> RunConfig:
    """The paper's training conditions: only the three differing settings change."""
    return dataclasses.replace(base, sszr=0.0, realign=True, merge_overlaps=True)
