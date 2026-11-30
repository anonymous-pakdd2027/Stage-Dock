"""Reduced-ensemble baselines and the full-ensemble reference point."""

from __future__ import annotations

import numpy as np

from stagedock.core import Result
from stagedock.estimator import debias_mean

__all__ = ["structure_distances", "stratified", "rcs_qr", "full_ensemble"]


def structure_distances(task, distances=None):
    """Pairwise structure distance; without `distances` the surrogate
    1 - corr(S[:, j], S[:, l]) is used."""
    M = task.M
    if distances is not None:
        D = np.asarray(distances, dtype=float)
        if D.shape != (M, M):
            raise ValueError(f"distances must be ({M}, {M}), got {D.shape}")
        D = 0.5 * (D + D.T)
        np.fill_diagonal(D, 0.0)
        return D
    C = np.corrcoef(task.S, rowvar=False)
    C = np.where(np.isfinite(C), C, 0.0)
    D = 1.0 - C
    D = 0.5 * (D + D.T)
    np.fill_diagonal(D, 0.0)
    return np.clip(D, 0.0, None)


def _fixed_columns(task, cols, label):
    cols = list(dict.fromkeys(int(c) for c in cols))
    mask = np.zeros((task.N, task.M), dtype=bool)
    mask[:, cols] = True
    est = debias_mean(task.S, mask)
    order = np.argsort(np.where(np.isfinite(est), est, np.inf), kind="stable")
    dockings = task.N * len(cols)
    return Result(
        selected=order[:task.k],
        est=est,
        dockings=dockings,
        dockings_per_ligand=float(len(cols)),
        depth=len(cols),
        rounds=0,
        stop_reason=label,
        n_survivors=task.N,
    )


def stratified(task, seed=0, n_structures=8, nclust=6, distances=None):
    """Stratified selection after Xie et al., ported at n_structures=8: Neyman
    allocation over average-linkage clusters."""
    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform

    rng = np.random.default_rng(seed)
    D = structure_distances(task, distances)
    Z = linkage(squareform(D, checks=False), method="average")
    lab = fcluster(Z, nclust, criterion="maxclust")
    # the pilot sample is uncharged, as in the reference, which favours this baseline
    pilot = rng.choice(task.N, min(200, task.N), replace=False)
    uq = np.unique(lab)
    w = []
    for c in uq:
        idx = np.where(lab == c)[0]
        w.append(len(idx) * (np.nanstd(task.S[np.ix_(pilot, idx)]) + 1e-9))
    w = np.array(w) / np.sum(w)
    cols = []
    for ci, c in enumerate(uq):
        idx = np.where(lab == c)[0]
        n = min(max(int(round(w[ci] * n_structures)),
                    1 if n_structures >= len(uq) else 0), len(idx))
        if n:
            cols += list(rng.choice(idx, n, replace=False))
    cols = cols[:n_structures] if len(cols) > n_structures else (cols or [0])
    return _fixed_columns(task, cols, "fixed reduced ensemble")


def rcs_qr(task, seed=0, n_structures=8, distances=None):
    """RCS-QR after Amaro et al., ported at n_structures=8: classical MDS on its
    min(M - 1, 20) leading eigenvectors, then QR with column pivoting on X.T."""
    from scipy.linalg import qr

    D = structure_distances(task, distances)
    n = len(D)
    J = np.eye(n) - np.ones((n, n)) / n
    Bm = -0.5 * J @ (D ** 2) @ J
    w, V = np.linalg.eigh(Bm)
    idx = np.argsort(-w)[:min(n - 1, 20)]
    X = V[:, idx] * np.sqrt(np.clip(w[idx], 0, None))
    _, _, piv = qr(X.T, pivoting=True)
    return _fixed_columns(task, list(piv[:n_structures]), "fixed reduced ensemble")


def full_ensemble(task, seed=0):
    """Full ensemble docking; task.full is used instead of debias_mean, which agrees
    but could reorder ties."""
    return Result(
        selected=task.truth,
        est=task.full,
        dockings=task.N * task.M,
        dockings_per_ligand=float(task.M),
        depth=task.M,
        rounds=0,
        stop_reason="full ensemble",
        n_survivors=task.N,
    )
