"""Fast sanity tests for Stage-Dock; runs under pytest or as a plain script."""
from __future__ import annotations

import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from stagedock import (STOP_DEPTH, STOP_STABILITY, Task, debias_mean, depth_ladder,
                       evaluate, load_task, rank_stability, stage_dock)

MATRIX_DIRS = (os.path.join(ROOT, "data"), os.path.join(ROOT, "partial", "out"))


def available_matrices():
    found = []
    for base in MATRIX_DIRS:
        if not os.path.isdir(base):
            continue
        for name in sorted(os.listdir(base)):
            path = os.path.join(base, name)
            if any(os.path.exists(os.path.join(path, n))
                   for n in ("score_matrix.csv.gz", "score_matrix.csv")):
                found.append((name, path))
        if found:
            break
    return found


def synthetic_task(N=200, M=8, x=2.5, k_min=5, seed=7):
    rng = np.random.default_rng(seed)
    ligand_effect = rng.normal(0.0, 0.8, size=(N, 1))
    structure_effect = rng.normal(0.0, 0.5, size=(1, M))
    noise = rng.normal(0.0, 0.3, size=(N, M))
    S = -8.0 + ligand_effect + structure_effect + noise
    return Task(S=S, ligands=["L%04d" % i for i in range(N)],
                structures=["S%02d" % j for j in range(M)], x=x, k_min=k_min)


def separated_task(N=200, M=8, x=2.5, k_min=5, seed=11, gap=12.0):
    """The `k` best ligands are `gap` kcal/mol ahead, so no resample of the observed
    cells can reorder the top-`k` set."""
    task = synthetic_task(N=N, M=M, x=x, k_min=k_min, seed=seed)
    S = task.S.copy()
    S[:task.k] -= gap
    return Task(S=S, ligands=task.ligands, structures=task.structures,
                x=x, k_min=k_min)


def test_depth_ladder_with_one_more_view():
    assert depth_ladder(1, 2, 63, [1]) == [2, 3, 5, 9, 17, 33, 63]
    assert depth_ladder(1, 2, 32, [1]) == [2, 3, 5, 9, 17, 32]
    assert depth_ladder(1, 2, 8, [1]) == [2, 3, 5, 8]


def test_depth_ladder_without_one_more_view():
    assert depth_ladder(1, 2, 63, []) == [1, 2, 4, 8, 16, 32, 63]
    assert depth_ladder(1, 2, 32, []) == [1, 2, 4, 8, 16, 32]
    assert depth_ladder(1, 2, 8, []) == [1, 2, 4, 8]


def test_depth_ladder_invariants():
    for M in (2, 3, 5, 8, 17, 63, 180, 495):
        for extra in ([], [1]):
            ladder = depth_ladder(1, 2, M, extra)
            assert ladder[-1] == M
            assert all(b < a for b, a in zip(ladder, ladder[1:]))
            assert ladder[0] == min(1 + len(extra), M)


def test_debias_mean_equals_row_mean_when_fully_observed():
    task = synthetic_task()
    mask = np.ones_like(task.S, dtype=bool)
    est = debias_mean(task.S, mask)
    assert np.allclose(est, task.S.mean(axis=1))
    assert np.allclose(est, task.full)


def test_debias_mean_marks_unobserved_ligands_as_infinite():
    task = synthetic_task()
    mask = np.ones_like(task.S, dtype=bool)
    mask[3] = False
    est = debias_mean(task.S, mask)
    assert np.isinf(est[3])
    assert np.isfinite(np.delete(est, 3)).all()
    assert est.shape == (task.N,)


def test_full_depth_recovers_the_full_ensemble_exactly():
    """`m` is set so the survivor floor `max(k, ceil(m * k))` equals N: nothing is ever
    eliminated, so depth M observes every cell."""
    task = synthetic_task()
    result = stage_dock(task, seed=0, m=task.N / task.k, adaptive_cap=False)
    assert result.depth == task.M
    assert result.rounds == 0
    assert result.n_survivors == task.N
    assert result.stop_reason == STOP_DEPTH
    assert result.dockings == task.N * task.M
    assert result.dockings_per_ligand == task.M
    assert np.allclose(result.est, task.full)
    metrics = evaluate(task, result.est, result.selected)
    assert metrics["recall"] == 1.0
    # A perfect ordering comes back as 1.0 only to within floating-point round-off.
    assert np.isclose(metrics["spearman_rho"], 1.0)
    assert np.isclose(metrics["kendall_tau"], 1.0)


def test_rank_stability_is_one_for_an_unambiguous_top_k():
    task = separated_task()
    rng = np.random.default_rng(0)
    perm = np.argsort(rng.random((task.N, task.M)), axis=1)
    psi = rank_stability(task.S, perm, np.arange(task.N), 2, task.k, 6, rng)
    assert psi == 1.0


def test_rank_stability_is_zero_without_a_pair():
    """`B = 1` leaves no pair to compare, which reads as not stable and never stops."""
    task = separated_task()
    rng = np.random.default_rng(0)
    perm = np.argsort(rng.random((task.N, task.M)), axis=1)
    assert rank_stability(task.S, perm, np.arange(task.N), 2, task.k, 1, rng) == 0.0


def test_adaptive_cap_stops_early_on_an_unambiguous_task():
    task = separated_task(M=64)
    result = stage_dock(task, seed=0, c=0.94)
    assert result.stop_reason == "stability>=c"
    assert result.depth < task.M
    assert evaluate(task, result.est, result.selected)["recall"] == 1.0


def test_real_matrices_satisfy_the_result_invariants():
    """Does nothing when no matrix is present. Recall is not pinned: these are not the
    matrices behind the reported tables, so the attainable recall differs."""
    found = available_matrices()
    if not found:
        return
    for name, path in found:
        task = load_task(path, x=1.0)
        assert task.N > 0 and task.M > 0
        assert len(task.ligands) == task.N
        assert len(task.structures) == task.M
        assert task.k == min(task.N, max(20, round(task.N / 100)))

        result = stage_dock(task, seed=0, c=0.94)
        assert result.dockings_per_ligand <= task.M, name
        assert result.dockings == int(round(result.dockings_per_ligand * task.N)), name
        assert task.k <= result.n_survivors <= task.N, name
        assert 2 <= result.depth <= task.M, name
        assert len(result.selected) == task.k, name
        assert result.stop_reason in (STOP_DEPTH, STOP_STABILITY, "alive<=k"), name

        metrics = evaluate(task, result.est, result.selected)
        assert 0.0 <= metrics["recall"] <= 1.0, name


def test_a_higher_threshold_never_costs_fewer_dockings():
    """Does nothing when no matrix is present; a stricter `c` reads no fewer cells."""
    found = available_matrices()
    if not found:
        return
    name, path = found[0]
    task = load_task(path, x=1.0)
    costs = [stage_dock(task, seed=0, c=c).dockings_per_ligand
             for c in (0.85, 0.90, 0.94, 0.99)]
    assert costs == sorted(costs), \
        "%s: dockings per ligand went %s as c rose" % (name, costs)


if __name__ == "__main__":
    failures = 0
    for name, fn in sorted(dict(globals()).items()):
        if name.startswith("test_") and callable(fn):
            try:
                fn()
            except Exception as exc:                      # noqa: BLE001
                failures += 1
                print("FAIL  %s: %s: %s" % (name, type(exc).__name__, exc))
            else:
                print("ok    %s" % name)
    print("%d test(s) failed" % failures if failures else "all tests passed")
    sys.exit(1 if failures else 0)
