"""Rank stability psi of the Adaptive Cap Strategy, Eq. (4)."""
from __future__ import annotations

import numpy as np

from .estimator import debias_mean, plain_mean

__all__ = ["rank_stability", "DEDUP", "WEIGHTED"]

#: released scheme: a repeated cell counts once
DEDUP = "dedup"
#: default-off: a cell drawn twice weighs twice
WEIGHTED = "weighted"


def _weighted_mean(S, W, correction):
    S = np.asarray(S, dtype=float)
    W = np.asarray(W, dtype=float)
    n = W.sum(axis=1)
    if correction:
        tot = W.sum(axis=0)
        b = np.zeros(S.shape[1])
        seen = tot > 0
        if seen.any():
            b[seen] = (W[:, seen] * S[:, seen]).sum(axis=0) / tot[seen]
            # centred over the drawn structures only, matching debias_mean
            b[seen] -= b[seen].mean()
        Z = W * np.where(W > 0, S - b[None, :], 0.0)
    else:
        Z = W * np.where(W > 0, S, 0.0)
    est = np.full(S.shape[0], np.inf)
    ok = n > 0
    est[ok] = Z[ok].sum(axis=1) / n[ok]
    return est


def rank_stability(S, perm, alive, depth, k, B, rng, scheme=DEDUP, correction=True):
    """Mean pairwise overlap of the `B` resampled top-`k` sets; 0.0 at `B` = 1."""
    if scheme not in (DEDUP, WEIGHTED):
        raise ValueError("unknown scheme %r; choose 'dedup' or 'weighted'" % (scheme,))
    N, M = S.shape
    alive = np.asarray(alive)
    na = len(alive)
    rows = np.repeat(alive, depth)
    est_fn = debias_mean if correction else plain_mean
    sets = []
    for _ in range(B):
        idx = rng.integers(0, depth, size=(na, depth))
        cc = np.take_along_axis(perm[alive, :depth], idx, axis=1)
        if scheme == WEIGHTED:
            W = np.bincount(rows * M + cc.ravel(),
                            minlength=N * M).reshape(N, M)
            est = _weighted_mean(S, W, correction)
        else:
            m2 = np.zeros((N, M), dtype=bool)
            m2[rows, cc.ravel()] = True
            est = est_fn(S, m2)
        sets.append(set(np.argsort(est)[:k].tolist()))
    overlaps = [len(sets[p] & sets[q]) / k
                for p in range(B) for q in range(p + 1, B)]
    return float(np.mean(overlaps)) if overlaps else 0.0
