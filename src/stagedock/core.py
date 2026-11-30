"""Stage-Dock, Algorithm 1: the top-`x` % from a few dockings per ligand."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .estimator import debias_mean, plain_mean
from .schedule import depth_ladder
from .stability import DEDUP, rank_stability

__all__ = ["Result", "stage_dock", "survivor_multiplier", "STOP_DEPTH",
           "STOP_STABILITY", "STOP_CANDIDATES"]

STOP_DEPTH = "depth=M"
#: "w/o ACS" only; the test sits after the docking step, so one more rung is observed
STOP_CANDIDATES = "alive<=k"
STOP_STABILITY = "stability>=c"


def survivor_multiplier(m, adaptive_cap):
    # a stability test on k survivors is uninformative, so ACS needs the 2k floor
    if m is not None:
        return float(m)
    return 2.0 if adaptive_cap else 1.0


@dataclass
class Result:
    selected: np.ndarray
    est: np.ndarray
    dockings: int
    dockings_per_ligand: float
    depth: int
    rounds: int  # elimination rounds only, not all observation rounds
    stop_reason: str
    n_survivors: int


def stage_dock(task, seed=0, c=0.94, eta=2.0, m=None, B=6,
               one_more_view=True, adaptive_cap=True, correction=True,
               stability_scheme=DEDUP, trace=None, probe=None):
    """Run Algorithm 1 on `task`; the arguments after `B` are experiment switches."""
    # one default_rng(seed) stream draws perm and then every resample, so the call
    # order below is part of the algorithm
    S = task.S
    N, M, k = task.N, task.M, task.k
    est_fn = debias_mean if correction else plain_mean
    floor = max(k, int(np.ceil(survivor_multiplier(m, adaptive_cap) * k)))
    rng = np.random.default_rng(seed)
    perm = np.argsort(rng.random((N, M)), axis=1)
    mask = np.zeros((N, M), dtype=bool)
    alive = np.arange(N)
    ladder = depth_ladder(1, eta, M, [1] if one_more_view else [])

    dockings, depth, rounds, stop_reason = 0, 0, 0, STOP_DEPTH
    for step, next_depth in enumerate(ladder):
        need = next_depth - depth
        if need > 0:
            rows = np.repeat(alive, need)
            cols = perm[np.ix_(alive, np.arange(depth, next_depth))]
            mask[rows, cols.ravel()] = True
            dockings += len(alive) * need
            if trace is not None:
                flat = cols.ravel()
                trace.append({"step": len(trace), "rows": rows.copy(),
                              "cols": flat.copy(), "pairs": int(flat.size),
                              "structures": int(len(np.unique(flat)))})
        depth = next_depth
        if probe is not None:
            probe(step, depth, mask, alive)
        if depth >= M:
            stop_reason = STOP_DEPTH
            break
        if not adaptive_cap and len(alive) <= k:
            stop_reason = STOP_CANDIDATES
            break
        # psi is identically 1 at depth 1: every resample draws the same one cell
        if adaptive_cap and depth >= 2:
            psi = rank_stability(S, perm, alive, depth, k, B, rng,
                                 scheme=stability_scheme, correction=correction)
            if psi >= c:
                stop_reason = STOP_STABILITY
                break
        est = est_fn(S, mask)
        nkeep = min(len(alive), max(floor, int(np.ceil(len(alive) / eta))))
        if nkeep < len(alive):
            alive = alive[np.argsort(est[alive])[:nkeep]]
            rounds += 1

    est = est_fn(S, mask)
    selected = alive[np.argsort(est[alive])[:k]]
    return Result(selected=selected, est=est, dockings=int(dockings),
                  dockings_per_ligand=dockings / N, depth=int(depth),
                  rounds=int(rounds), stop_reason=stop_reason,
                  n_survivors=int(len(alive)))
