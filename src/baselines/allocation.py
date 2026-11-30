"""Ligand-axis allocation baselines: two bandit rules that never prune."""

from __future__ import annotations

import numpy as np

from stagedock.estimator import debias_mean

from .bai import as_result, observation_paths

__all__ = ["reversible_ucb", "roulette_wheel"]


def _record(trace, rows, cols):
    # same record format as bai.observe_next, which neither rule below goes through
    if trace is None:
        return
    rows = np.asarray(rows).ravel()
    cols = np.asarray(cols).ravel()
    if not cols.size:
        return
    trace.append({"step": len(trace), "rows": rows.copy(), "cols": cols.copy(),
                  "pairs": int(cols.size),
                  "structures": int(len(np.unique(cols)))})


def reversible_ucb(task, seed=0, budget_per_ligand=5.0, c=1.0, warm=1,
                   batch_size=5000, trace=None):
    """Reversible UCB over ligands, ported from the rUCB reference at b=8; batch_size
    is a porting constant."""
    S, N, M = task.S, task.N, task.M
    _, perm, mask, nobs = observation_paths(task, seed)
    budget = int(budget_per_ligand * N)
    mask[np.arange(N)[:, None], perm[:, :warm]] = True
    nobs[:] = warm
    calls, rounds = N * warm, 0
    _record(trace, np.repeat(np.arange(N), warm), perm[:, :warm])
    stop = "budget"
    while calls < budget:
        est = debias_mean(S, mask)
        sd = np.nanstd(est[np.isfinite(est)])
        lcb = est - c * sd / np.sqrt(np.maximum(nobs, 1))
        lcb[nobs >= M] = np.inf
        batch = min(batch_size, budget - calls)
        cand = np.argsort(lcb)[:batch]
        cand = cand[nobs[cand] < M]
        if not len(cand):
            stop = "candidates exhausted"
            break
        cols = perm[cand, nobs[cand]]
        mask[cand, cols] = True
        nobs[cand] += 1
        calls += len(cand)
        rounds += 1
        _record(trace, cand, cols)
    return as_result(task, debias_mean(S, mask), calls, nobs, rounds, stop, N)


def roulette_wheel(task, seed=0, budget_per_ligand=5.0, gamma=0.1, warm=1,
                   batch=5000, trace=None):
    """Roulette-wheel (Boltzmann) selection, after Zhao et al. (2025), ported at b=8;
    batch is a porting constant."""
    S, N, M = task.S, task.N, task.M
    rng, perm, mask, nobs = observation_paths(task, seed)
    budget = int(budget_per_ligand * N)
    mask[np.arange(N)[:, None], perm[:, :warm]] = True
    nobs[:] = warm
    calls, rounds = N * warm, 0
    _record(trace, np.repeat(np.arange(N), warm), perm[:, :warm])
    stop = "budget"
    while calls < budget:
        est = debias_mean(S, mask)
        ok = np.isfinite(est)
        sd = np.nanstd(est[ok])
        y = -(est - np.nanmean(est[ok])) / max(sd, 1e-9)
        y = np.where(np.isfinite(y), y, -1e9)
        y[nobs >= M] = -1e9
        p = np.exp(np.clip(y / gamma, -700, 700))
        tot = p.sum()
        if not np.isfinite(tot) or tot <= 0:
            stop = "degenerate weights"
            break
        p /= tot
        take = min(batch, budget - calls)
        sel = rng.choice(N, size=take, replace=True, p=p)
        sel = np.unique(sel)
        sel = sel[nobs[sel] < M]
        if not len(sel):
            stop = "candidates exhausted"
            break
        cols = perm[sel, nobs[sel]]
        mask[sel, cols] = True
        nobs[sel] += 1
        calls += len(sel)
        rounds += 1
        _record(trace, sel, cols)
    return as_result(task, debias_mean(S, mask), calls, nobs, rounds, stop, N)
