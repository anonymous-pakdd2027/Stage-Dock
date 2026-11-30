"""Structure-offset-corrected per-ligand estimator, Eq. (2)."""
from __future__ import annotations

import numpy as np

__all__ = ["debias_mean", "plain_mean"]


def debias_mean(S, mask):
    """Offset-corrected per-ligand mean, Eq. (2); nothing observed gives `inf`."""
    S = np.asarray(S, dtype=float)
    mask = np.asarray(mask, dtype=bool)
    M = S.shape[1]
    b = np.zeros(M)
    for j in range(M):
        col = mask[:, j]
        if col.any():
            b[j] = S[col, j].mean()
    seen = mask.any(axis=0)
    if seen.any():
        # centred over the observed structures only, not over all M
        b[seen] -= b[seen].mean()
    Z = np.where(mask, S - b[None, :], 0.0)
    k = mask.sum(axis=1)
    est = np.full(S.shape[0], np.inf)
    ok = k > 0
    est[ok] = Z[ok].sum(axis=1) / k[ok]
    return est


def plain_mean(S, mask):
    """Per-ligand mean with no offset; nothing observed gives `inf`."""
    S = np.asarray(S, dtype=float)
    mask = np.asarray(mask, dtype=bool)
    Z = np.where(mask, S, 0.0)
    k = mask.sum(axis=1)
    est = np.full(S.shape[0], np.inf)
    ok = k > 0
    est[ok] = Z[ok].sum(axis=1) / k[ok]
    return est
