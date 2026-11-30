"""Top-k best-arm identification baselines, and the observation protocol they share."""

from __future__ import annotations

import numpy as np

from stagedock.core import Result
from stagedock.estimator import debias_mean

__all__ = [
    "observation_paths",
    "observe_next",
    "observe_depth",
    "as_result",
    "mu_se",
    "successive_rejects",
    "lucb_k",
    "ucb_e",
    "ugape",
    "batch_racing",
    "hyperband",
    "sequential_halving",
]


def observation_paths(task, seed=0):
    """Ligand i observes structures in the order perm[i]; shared by every baseline."""
    rng = np.random.default_rng(seed)
    perm = np.argsort(rng.random((task.N, task.M)), axis=1)
    return (rng, perm, np.zeros((task.N, task.M), dtype=bool),
            np.zeros(task.N, dtype=int))


def observe_next(perm, mask, nobs, rows, trace=None):
    """Observe one more structure per ligand in rows; returns the cost in pairs."""
    rows = np.asarray(rows)
    act = rows[nobs[rows] < perm.shape[1]]
    if not len(act):
        return 0
    cols = perm[act, nobs[act]]
    mask[act, cols] = True
    nobs[act] += 1
    if trace is not None:
        trace.append({"step": len(trace), "rows": act.copy(), "cols": cols.copy(),
                      "pairs": int(len(act)),
                      "structures": int(len(np.unique(cols)))})
    return len(act)


def observe_depth(perm, mask, nobs, rows, steps, trace=None):
    cost = 0
    for _ in range(int(steps)):
        got = observe_next(perm, mask, nobs, rows, trace=trace)
        if got == 0:
            break
        cost += got
    return cost


def as_result(task, est, dockings, nobs, rounds, stop_reason, n_survivors):
    est = np.asarray(est, dtype=float)
    order = np.argsort(np.where(np.isfinite(est), est, np.inf), kind="stable")
    return Result(
        selected=order[:task.k],
        est=est,
        dockings=int(dockings),
        dockings_per_ligand=float(dockings) / task.N,
        depth=int(np.max(nobs)) if len(np.atleast_1d(nobs)) else 0,
        rounds=int(rounds),
        stop_reason=str(stop_reason),
        n_survivors=int(n_survivors),
    )


def mu_se(S, mask, z=1.0, n0=2.0):
    """Per-ligand mean and confidence half-width on the debiased residuals."""
    N, M = S.shape
    b = np.zeros(M)
    for j in range(M):
        col = mask[:, j]
        if col.any():
            b[j] = S[col, j].mean()
    seen = mask.any(axis=0)
    if seen.any():
        b[seen] -= b[seen].mean()
    Z = np.where(mask, S - b[None, :], 0.0)
    n = mask.sum(axis=1).astype(float)
    ok = n > 0
    mu = np.full(N, np.inf)
    mu[ok] = Z[ok].sum(axis=1) / n[ok]
    Zc = np.where(mask, Z - mu[:, None], 0.0)
    var = np.zeros(N)
    var[ok] = (Zc[ok] ** 2).sum(axis=1) / n[ok]
    sd = np.sqrt(var)
    # Pooling the SD towards the median keeps a ligand observed once from collapsing to
    # a zero interval; the finite-population correction is what guarantees termination.
    two = n >= 2
    s0 = float(np.median(sd[two])) if two.any() else 0.5
    s0 = s0 if np.isfinite(s0) and s0 > 0 else 0.5
    nn = np.maximum(n, 1.0)
    s2 = (nn * sd ** 2 + n0 * s0 ** 2) / (nn + n0)
    fpc = np.sqrt(np.maximum((M - nn) / max(M - 1, 1), 0.0))
    se = z * np.sqrt(s2) / np.sqrt(nn) * fpc + 1e-12
    return mu, se


def successive_rejects(task, seed=0, budget_per_ligand=5.0, phases=8, warm=1,
                       trace=None):
    """Successive Rejects, top-k variant (Audibert, Bubeck & Munos, COLT 2010), ported
    at b=8, with its twice-floored per-phase depth."""
    S, N, M, k = task.S, task.N, task.M, task.k
    _, perm, mask, nobs = observation_paths(task, seed)
    budget = int(budget_per_ligand * N)
    calls, rounds = 0, 0
    for _ in range(warm):
        calls += observe_next(perm, mask, nobs, np.arange(N), trace=trace)
    alive = np.arange(N)
    sizes = np.unique(np.geomspace(N, k, phases + 1).astype(int))[::-1]
    stop = "budget"
    for p, nkeep in enumerate(sizes[1:], 1):
        left = budget - calls
        if left <= 0:
            stop = "budget"
            break
        if len(alive) <= k:
            stop = "survivors <= k"
            break
        per = max(1, left // (len(sizes) - p) // max(1, len(alive)))
        for _ in range(per):
            if calls >= budget:
                break
            calls += observe_next(perm, mask, nobs, alive, trace=trace)
        est = debias_mean(S, mask)
        alive = alive[np.argsort(est[alive])[:max(k, nkeep)]]
        rounds += 1
    while calls < budget and len(alive):
        got = observe_next(perm, mask, nobs, alive, trace=trace)
        if got == 0:
            stop = "depth=M"
            break
        calls += got
    return as_result(task, debias_mean(S, mask), calls, nobs, rounds, stop, len(alive))


def lucb_k(task, seed=0, budget_per_ligand=5.0, c=1.0, warm=1, batch=1500,
           exhaust_fix=False, trace=None):
    """LUCB-K, from PAC subset selection (Kalyanakrishnan et al., ICML 2012), ported at
    b=8; exhaust_fix=True filters fully observed ligands before boundary selection."""
    S, N, M, k = task.S, task.N, task.M, task.k
    _, perm, mask, nobs = observation_paths(task, seed)
    budget, calls, rounds = int(budget_per_ligand * N), 0, 0
    for _ in range(warm):
        calls += observe_next(perm, mask, nobs, np.arange(N), trace=trace)
    half = max(1, batch // 2)
    stop = "budget"
    while calls < budget:
        est = debias_mean(S, mask)
        ok = np.isfinite(est)
        sd = np.nanstd(est[ok]) if ok.any() else 1.0
        r = c * sd / np.sqrt(np.maximum(nobs, 1))
        lo, hi = est - r, est + r
        order = np.argsort(est)
        top, rest = order[:k], order[k:]
        if exhaust_fix:
            top, rest = top[nobs[top] < M], rest[nobs[rest] < M]
        a_ = top[np.argsort(-hi[top])[:half]]
        b_ = rest[np.argsort(lo[rest])[:half]]
        cand = np.unique(np.concatenate([a_, b_]))
        cand = cand[nobs[cand] < M]
        if not len(cand):
            stop = "candidates exhausted"
            break
        cand = cand[:max(1, budget - calls)]
        calls += observe_next(perm, mask, nobs, cand, trace=trace)
        rounds += 1
    return as_result(task, debias_mean(S, mask), calls, nobs, rounds, stop, N)


def ucb_e(task, seed=0, budget_per_ligand=5.0, a=1.0, warm=1, batch=3000,
          trace=None):
    """UCB-E, fixed-budget exploration (Audibert, Bubeck & Munos, COLT 2010); warm is
    charged to the budget, unlike in the reference."""
    S, N, M = task.S, task.N, task.M
    _, perm, mask, nobs = observation_paths(task, seed)
    budget = int(budget_per_ligand * N)
    calls, rounds = 0, 0
    for _ in range(warm):
        calls += observe_next(perm, mask, nobs, np.arange(N), trace=trace)
    stop = "budget"
    while calls < budget:
        est = debias_mean(S, mask)
        ok = np.isfinite(est)
        sd = np.nanstd(est[ok]) if ok.any() else 1.0
        ucb = -est + sd * np.sqrt(a / np.maximum(nobs, 1))
        ucb[nobs >= M] = -np.inf
        cand = np.argsort(-ucb)[:min(batch, budget - calls)]
        cand = cand[nobs[cand] < M]
        if not len(cand):
            stop = "candidates exhausted"
            break
        calls += observe_next(perm, mask, nobs, cand, trace=trace)
        rounds += 1
    return as_result(task, debias_mean(S, mask), calls, nobs, rounds, stop, N)


def ugape(task, seed=0, budget_per_ligand=5.0, z=1.0, warm=2, trace=None):
    """UGapE, gap-based adaptive allocation (Gabillon et al., NeurIPS 2012), ported at
    z=4, b=8; the budget cap is a porting addition."""
    S, N, M, k = task.S, task.N, task.M, task.k
    _, perm, mask, nobs = observation_paths(task, seed)
    budget, calls, rounds = int(budget_per_ligand * N), 0, 0
    for _ in range(warm):
        calls += observe_next(perm, mask, nobs, np.arange(N), trace=trace)
    stop = "budget"
    while calls < budget:
        mu, se = mu_se(S, mask, z)
        lcb, ucb = mu - se, mu + se
        order = np.argsort(mu, kind="stable")
        thK, thK1 = mu[order[k - 1]], mu[order[min(k, N - 1)]]
        amb = (lcb <= thK1) & (ucb >= thK) & (nobs < M)
        idx = np.where(amb)[0]
        if len(idx) == 0:
            stop = "no ambiguous ligands"
            break
        if calls + len(idx) > budget:
            idx = idx[np.argsort(se[idx])[::-1][:budget - calls]]
        calls += observe_next(perm, mask, nobs, idx, trace=trace)
        rounds += 1
    return as_result(task, debias_mean(S, mask), calls, nobs, rounds, stop, N)


def batch_racing(task, seed=0, budget_per_ligand=5.0, z=1.0, g=1, warm=2,
                 trace=None):
    """BatchRacing with confidence intervals (Jun et al., AISTATS 2016), ported at
    z=4, g=2, b=8; the budget cap is a porting addition."""
    S, N, M, k = task.S, task.N, task.M, task.k
    _, perm, mask, nobs = observation_paths(task, seed)
    budget, calls, rounds = int(budget_per_ligand * N), 0, 0
    for _ in range(warm):
        calls += observe_next(perm, mask, nobs, np.arange(N), trace=trace)
    alive = np.ones(N, dtype=bool)
    accepted = np.zeros(N, dtype=bool)
    stop = "budget"
    while calls < budget:
        mu, se = mu_se(S, mask, z)
        lcb, ucb = mu - se, mu + se
        cand = np.where(alive)[0]
        if len(cand) <= k:
            stop = "survivors <= k"
            break
        o = cand[np.argsort(mu[cand], kind="stable")]
        Kth_ucb = ucb[o[k - 1]]
        K1_lcb = lcb[o[min(k, len(o) - 1)]]
        alive &= ~(alive & (lcb > Kth_ucb))
        accepted |= alive & (ucb < K1_lcb)
        idx = np.where(alive & ~accepted & (nobs < M))[0]
        if len(idx) == 0:
            stop = "all decided"
            break
        for _ in range(g):
            if calls >= budget:
                break
            room = budget - calls
            take = idx if len(idx) <= room else idx[np.argsort(se[idx])[::-1][:room]]
            calls += observe_next(perm, mask, nobs, take, trace=trace)
        rounds += 1
    return as_result(task, debias_mean(S, mask), calls, nobs, rounds, stop,
                     int(alive.sum()))


def hyperband(task, seed=0, brackets=((1, 2), (2, 2), (3, 2)), cache=False,
              stats=None, trace=None):
    """Successive-halving brackets, each on its own mask over the same seeded structure
    order; cache=True charges a repeated pair once, to the bracket that first asks."""
    S, N, M, k = task.S, task.N, task.M, task.k
    _, perm, _, _ = observation_paths(task, seed)
    total, rounds, depth = 0, 0, 0
    requested = 0
    union_mask = np.zeros((N, M), dtype=bool)
    surv = set()
    for (w, eta) in brackets:
        mask = np.zeros((N, M), dtype=bool)
        nobs = np.zeros(N, dtype=int)
        alive = np.arange(N)
        # union_mask holds exactly the cells of the earlier brackets at this point
        earlier = union_mask.copy()
        cap = max(2, int(round(M * 0.94))) if len(brackets) == 2 else M
        floor = int(round(1.1 * k)) if len(brackets) == 2 else k
        sched, b = [w], w * eta
        while b < cap:
            sched.append(b)
            b *= eta
        if sched[-1] != cap:
            sched.append(cap)
        prev = 0
        for d in sched:
            d = min(d, cap)
            seen = mask.copy() if cache else None
            got = observe_depth(perm, mask, nobs, alive, d - prev, trace=trace)
            requested += got
            # a bracket never asks twice for one of its cells, so added == requested
            total += (int(np.count_nonzero(mask & ~seen & ~earlier)) if cache else got)
            prev = d
            if d >= cap:
                break
            est = debias_mean(S, mask)
            nk = max(floor, len(alive) // eta)
            if nk < len(alive):
                alive = alive[np.argsort(est[alive])[:nk]]
                rounds += 1
        depth = max(depth, int(nobs.max()))
        surv |= set(alive.tolist())
        union_mask |= mask
    if stats is not None:
        unique = int(np.count_nonzero(union_mask))
        stats["requested_pairs"] = int(requested)
        stats["unique_pairs"] = unique
        stats["repeated_pairs"] = int(requested) - unique
        stats["charged_pairs"] = int(total)
    return as_result(task, debias_mean(S, union_mask), total, [depth], rounds,
                     "brackets complete", len(surv))


def sequential_halving(task, seed=0, budget_per_ligand=5.0, s_step=1,
                       correction=False, trace=None):
    """Successive Halving, top-k (Karnin, Koren & Somekh, ICML 2013), ported at b=8;
    s_step is kept for signature compatibility with the reference and is ignored."""
    S, N, M, k = task.S, task.N, task.M, task.k
    _, perm, mask, nobs = observation_paths(task, seed)
    budget, calls, rounds = int(budget_per_ligand * N), 0, 0
    alive = np.arange(N)
    H = max(1, int(np.ceil(np.log2(max(N / k, 2)))))
    stop = "schedule complete"
    for _ in range(H):
        b = max(1, int(np.floor(budget / (len(alive) * H))))
        calls += observe_depth(perm, mask, nobs, alive, b, trace=trace)
        # The released rule is the plain observed mean; correction=True uses Eq. (2).
        mu = (debias_mean(S, mask) if correction
              else np.where(mask, S, 0.0).sum(axis=1) / np.maximum(nobs, 1))
        keep = max(int(np.ceil(len(alive) / 2)), k)
        alive = alive[np.argsort(mu[alive])[:keep]]
        rounds += 1
        if len(alive) <= k:
            stop = "survivors <= k"
            break
    return as_result(task, debias_mean(S, mask), calls, nobs, rounds, stop, len(alive))
