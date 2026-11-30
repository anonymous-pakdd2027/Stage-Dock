"""Accuracy metrics of one run: recall, Spearman `rho` and Kendall `tau`."""
from __future__ import annotations

import numpy as np
from scipy.stats import kendalltau, spearmanr

__all__ = ["evaluate"]


def evaluate(task, est, selected=None):
    """Ranks are taken over all `N` but compared over the true top-`k` only, so a missed
    ligand keeps its bad predicted rank."""
    est = np.asarray(est, dtype=float)
    est = np.where(np.isfinite(est), est, np.inf)
    N, k = task.N, task.k

    order = np.argsort(est, kind="mergesort")
    pred_rank = np.empty(N, dtype=float)
    pred_rank[order] = np.arange(1, N + 1)

    true_order = np.argsort(task.full)
    true_rank = np.empty(N, dtype=float)
    true_rank[true_order] = np.arange(1, N + 1)

    win = true_order[:k]
    if selected is None:
        chosen = set(order[:k].tolist())
    else:
        chosen = set(int(i) for i in np.asarray(selected).ravel().tolist())

    recall = sum(1 for i in win.tolist() if i in chosen) / k
    rho = float(spearmanr(true_rank[win], pred_rank[win]).statistic)
    tau = float(kendalltau(true_rank[win], pred_rank[win]).statistic)
    return {"recall": recall, "spearman_rho": rho, "kendall_tau": tau}
