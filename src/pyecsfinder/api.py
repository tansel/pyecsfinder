"""The library API: the same pipeline the CLI runs, callable from Python."""

from __future__ import annotations

from pathlib import Path


def load_model(backend: str = "auto"):
    """The published random forest, on the Python backend when it matches R exactly."""
    from . import classify
    return classify.load_model(backend=backend)


def scan(inputs, out_dir, config=None, **params):
    """Run the whole pipeline on MAF files or a directory of them; returns a RunResult.

    config is a RunConfig; params build one from the Java defaults when it is None.
    """
    from . import config as cfg
    from . import run
    if config is None:
        config = cfg.make_config(**params)
    elif params:
        raise TypeError("give either config or parameters, not both")
    return run.run(inputs, Path(out_dir), config)


def score(feature_rows: list, threshold: float = 0.679, model=None) -> list:
    """Classify rows of the nine features (dicts keyed by feature name)."""
    from . import classify
    model = model or classify.load_model()
    return classify.predict(model, feature_rows, threshold)


def vote_runs(run_dirs, out_dir, vote_min=None):
    """Combine runs made with different seeds by a vote on their TP calls.

    A window is called when more than half the runs call it TP, or at least
    vote_min of them; returns a VoteResult. See pyecsfinder.vote.
    """
    from . import vote
    return vote.vote_runs(run_dirs, Path(out_dir), vote_min=vote_min)
