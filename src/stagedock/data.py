"""Task container and score-matrix loader; every method consumes the same `Task`."""
from __future__ import annotations

import os
from dataclasses import dataclass
from functools import cached_property

import numpy as np
import pandas as pd

__all__ = ["Task", "load_task", "MATRIX_FILENAMES", "STRUCTURES_FILENAME",
           "SCORE_MIN", "SCORE_MAX"]

#: tried in order
MATRIX_FILENAMES = ("score_matrix.csv.gz", "score_matrix.csv")
STRUCTURES_FILENAME = "structures.txt"

#: QC window on the docking score in kcal/mol, closed interval
SCORE_MIN, SCORE_MAX = -20.0, 0.0


@dataclass
class Task:
    """`S` is `(N, M)` in kcal/mol, ligands by structures, lower is better."""

    S: np.ndarray
    ligands: list
    structures: list
    x: float = 1.0
    k_min: int = 20

    @property
    def N(self):
        return int(self.S.shape[0])

    @property
    def M(self):
        return int(self.S.shape[1])

    @property
    def k(self):
        return int(min(self.N, max(self.k_min, int(round(self.x * self.N / 100.0)))))

    @cached_property
    def full(self):
        return self.S.mean(axis=1)

    @cached_property
    def truth(self):
        # ties follow argsort order, as in the algorithm
        return np.argsort(self.full)[:self.k]


def load_task(path, x=1.0, k_min=20):
    """`path` is a target directory or the CSV; `N` is the post-QC ligand count."""
    if os.path.isdir(path):
        csv_path = next(
            (os.path.join(path, n) for n in MATRIX_FILENAMES
             if os.path.exists(os.path.join(path, n))),
            os.path.join(path, MATRIX_FILENAMES[0]),
        )
        struct_path = os.path.join(path, STRUCTURES_FILENAME)
    else:
        csv_path = path
        struct_path = os.path.join(os.path.dirname(path), STRUCTURES_FILENAME)
    if not os.path.exists(csv_path):
        raise FileNotFoundError(csv_path)

    frame = pd.read_csv(csv_path, index_col=0)
    kept = frame.mask((frame < SCORE_MIN) | (frame > SCORE_MAX)).dropna()
    if kept.shape[0] == 0:
        raise ValueError("no ligand survived the QC rule in %s" % csv_path)

    structures = [str(c) for c in kept.columns]
    if os.path.exists(struct_path):
        with open(struct_path, encoding="utf-8") as handle:
            listed = [line.strip() for line in handle if line.strip()]
        if listed != structures:
            raise ValueError(
                "%s lists %d structures that do not match the %d matrix columns"
                % (struct_path, len(listed), len(structures)))

    S = np.ascontiguousarray(kept.to_numpy(dtype=float))
    ligands = [str(i) for i in kept.index]
    return Task(S=S, ligands=ligands, structures=structures, x=float(x),
                k_min=int(k_min))
