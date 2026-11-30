"""Stage-Dock: recover the top-`x` % of a full ensemble docking campaign cheaply."""
from __future__ import annotations

from .core import (STOP_CANDIDATES, STOP_DEPTH, STOP_STABILITY, Result,
                   stage_dock, survivor_multiplier)
from .data import Task, load_task
from .estimator import debias_mean, plain_mean
from .metrics import evaluate
from .schedule import base_ladder, depth_ladder
from .stability import rank_stability

__all__ = [
    "Task", "load_task",
    "debias_mean", "plain_mean",
    "base_ladder", "depth_ladder",
    "rank_stability",
    "evaluate",
    "Result", "stage_dock", "survivor_multiplier",
    "STOP_DEPTH", "STOP_STABILITY", "STOP_CANDIDATES",
]

__version__ = "1.0.0"
