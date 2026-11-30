"""Observation depth ladder `d_r`, Eq. (3): 2, 3, 5, 9, ..., M, not 1, 2, 4, 8."""
from __future__ import annotations

import numpy as np

__all__ = ["base_ladder", "depth_ladder"]


def base_ladder(warmup, eta, cap):
    cap = int(cap)
    eta = float(eta)
    if eta <= 1.0:
        raise ValueError("eta must be greater than 1; the depth ladder would not grow")
    out, v = [], float(warmup)
    while True:
        iv = int(np.ceil(v))
        if iv >= cap:
            break
        out.append(iv)
        v *= eta
    out.append(cap)
    return sorted(set(out))


def depth_ladder(warmup, eta, cap, extra=()):
    # extra accumulates across rounds: [1] turns 1, 2, 4, 8 into 2, 3, 5, 9 (Eq. (3))
    cap = int(cap)
    extra = list(extra)
    base = list(base_ladder(warmup, eta, cap))
    out, acc = [], 0
    for r, nb in enumerate(base):
        acc += extra[r] if r < len(extra) else 0
        out.append(min(nb + acc, cap))
        if out[-1] >= cap:
            break
    if out[-1] < cap:
        out.append(cap)
    fixed = []
    for v in out:
        if not fixed or v > fixed[-1]:
            fixed.append(int(v))
    return fixed
