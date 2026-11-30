"""Baseline implementations for matrix-based ensemble docking evaluation."""

from __future__ import annotations

from .allocation import reversible_ucb, roulette_wheel
from .bai import (as_result, batch_racing, hyperband, lucb_k, mu_se,
                  observation_paths, observe_depth, observe_next,
                  sequential_halving, successive_rejects, ucb_e, ugape)
from .reduced import full_ensemble, rcs_qr, stratified, structure_distances

__all__ = [
    "BASELINES",
    "ALIASES",
    "resolve",
    "run",
    "observation_paths", "observe_next", "observe_depth", "as_result", "mu_se",
    "structure_distances",
    "successive_rejects", "lucb_k", "ucb_e", "ugape", "batch_racing", "hyperband",
    "sequential_halving", "reversible_ucb", "roulette_wheel", "stratified",
    "rcs_qr", "full_ensemble",
]


BASELINES = {
    "Full ensemble (baseline)":        (full_ensemble, {}),
    "Hyperband (1 bracket)":           (hyperband, {"brackets": ((1, 3),)}),
    "UGapE (z = 4, b = 8)":            (ugape, {"z": 4.0, "budget_per_ligand": 8.0}),
    "SH (b = 8)":                 (sequential_halving, {"budget_per_ligand": 8.0}),
    "BatchRacing (z = 4, g = 2, b = 8)": (batch_racing, {"z": 4.0, "g": 2,
                                                         "budget_per_ligand": 8.0}),
    "LUCB (b = 8)":                    (lucb_k, {"budget_per_ligand": 8.0}),
    "SR (b = 8)":                      (successive_rejects, {"budget_per_ligand": 8.0}),
    "RWS (b = 8)":                     (roulette_wheel, {"budget_per_ligand": 8.0}),
    "rUCB (b = 8)":                    (reversible_ucb, {"budget_per_ligand": 8.0}),
    "Xie et al. (M' = 8)":             (stratified, {"n_structures": 8}),
    "Amaro et al. (M' = 8)":           (rcs_qr, {"n_structures": 8}),
    "Hyperband (2 brackets)":          (hyperband, {"brackets": ((1, 2), (2, 2))}),
    # not a Table 1 row; b = 8 matches the other budget rows
    "UCB-E":                           (ucb_e, {"budget_per_ligand": 8.0}),
}

ALIASES = {
    "full": "Full ensemble (baseline)",
    "full-ensemble": "Full ensemble (baseline)",
    "hb1": "Hyperband (1 bracket)",
    "hyperband-1": "Hyperband (1 bracket)",
    "hb2": "Hyperband (2 brackets)",
    "hyperband-2": "Hyperband (2 brackets)",
    "ugape": "UGapE (z = 4, b = 8)",
    "sh": "SH (b = 8)",
    "batchracing": "BatchRacing (z = 4, g = 2, b = 8)",
    "batch-racing": "BatchRacing (z = 4, g = 2, b = 8)",
    "lucb": "LUCB (b = 8)",
    "lucb-k": "LUCB (b = 8)",
    "lucbk": "LUCB (b = 8)",
    "sr": "SR (b = 8)",
    "rws": "RWS (b = 8)",
    "rucb": "rUCB (b = 8)",
    "xie": "Xie et al. (M' = 8)",
    "stratified": "Xie et al. (M' = 8)",
    "amaro": "Amaro et al. (M' = 8)",
    "rcs-qr": "Amaro et al. (M' = 8)",
    "rcsqr": "Amaro et al. (M' = 8)",
    "ucb-e": "UCB-E",
    "ucbe": "UCB-E",
}


#: by codepoint, so every source file stays ASCII
PRIME = chr(0x2032)


def _norm(name):
    return " ".join(str(name).replace(PRIME, "'").split()).lower()


_NORMALISED = {_norm(key): key for key in BASELINES}
_NORMALISED.update({_norm(short): key for short, key in ALIASES.items()})


def resolve(name, extra=None):
    """Map a label or alias to its canonical BASELINES key."""
    table = dict(_NORMALISED)
    if extra:
        table.update({_norm(key): value for key, value in extra.items()})
    key = _norm(name)
    if key in table:
        return table[key]
    raise KeyError(f"unknown method {name!r}; choose from: "
                   + ", ".join(sorted(set(table.values()))))


def run(name, task, seed=0, **overrides):
    """Run one baseline at its registered setting; overrides replace single params."""
    fn, params = BASELINES[resolve(name)]
    return fn(task, seed=seed, **{**params, **overrides})
