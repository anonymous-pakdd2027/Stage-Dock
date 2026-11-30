#!/usr/bin/env python3
"""Drift of the structure-offset term b_j of Eq. (2) under adaptive observation."""
from __future__ import annotations

import argparse
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "src"))

import numpy as np
import pandas as pd

from stagedock import load_task, stage_dock
from stagedock.data import MATRIX_FILENAMES, STRUCTURES_FILENAME
from stagedock.estimator import debias_mean

#: One raw row per target, seed and observation round.
COLUMNS = ["target", "N", "M", "k", "realised_ratio_pct", "seed", "step", "depth",
           "n_survivors", "n_eliminated", "n_struct_observed", "n_struct_survivors",
           "n_struct_common", "ligands_per_structure_observed_mean",
           "ligands_per_structure_observed_min",
           "ligands_per_structure_survivors_mean",
           "ligands_per_structure_survivors_min",
           "mae_observed", "rmse_observed", "maxdev_observed",
           "mae_survivors", "rmse_survivors", "maxdev_survivors",
           "b_full_sd", "b_full_range", "rel_mae_observed", "rel_mae_survivors",
           "final_round", "stop_reason", "final_depth"]

#: One aggregate row per observation depth, pooled over targets and seeds.
AGG_COLUMNS = ["depth", "runs", "runs_pct", "mean_survivors",
               "mean_ligands_per_structure_observed",
               "mean_ligands_per_structure_survivors",
               "mae_observed", "rmse_observed", "maxdev_observed",
               "worst_maxdev_observed",
               "mae_survivors", "rmse_survivors", "maxdev_survivors",
               "worst_maxdev_survivors", "mean_b_full_sd",
               "rel_mae_observed", "rel_mae_survivors"]

ALL_TARGETS = "all"

#: 14 x 10 seeds = 140 instrumented runs took 1 min 42 s on one core of a 32-core host
#: with eight such jobs in flight; scaling it elsewhere is a guide, not a measurement.
ALL_TARGETS_MINUTES = 1.7
MEASURED_TARGETS = 14
MEASURED_SEEDS = 10

TARGETS_NOTE = """\
targets
  A target is any directory holding a score matrix: --data-dir defaults to data/ and
  then to partial/out, where
  partial/assemble.py writes the matrices you docked yourself.
"""

EPILOG = TARGETS_NOTE + """  --targets all runs every target found; a comma-separated
  list runs those targets. Deviations are in kcal/mol. --out and --raw-out have no
  default, so without them nothing is written."""


def parse_seeds(text):
    """Accepts "0-9", "0,3,7" or a mix of the two."""
    seeds = []
    for part in str(text).split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part[1:]:
            lo, hi = part.split("-", 1)
            lo, hi = int(lo), int(hi)
            if hi < lo:
                raise argparse.ArgumentTypeError("empty seed range %r" % (part,))
            seeds.extend(range(lo, hi + 1))
        else:
            seeds.append(int(part))
    if not seeds:
        raise argparse.ArgumentTypeError("no seed given")
    return seeds


def ensemble_size(path):
    listing = os.path.join(path, STRUCTURES_FILENAME)
    if os.path.exists(listing):
        with open(listing, encoding="utf-8") as handle:
            count = sum(1 for line in handle if line.strip())
        if count:
            return count
    for name in MATRIX_FILENAMES:
        matrix = os.path.join(path, name)
        if os.path.exists(matrix):
            return int(pd.read_csv(matrix, index_col=0, nrows=0).shape[1])
    return 0


def available_targets(data_dir):
    """Ascending ensemble size M, which is the order every table is printed in."""
    if not os.path.isdir(data_dir):
        return []
    found = []
    for name in sorted(os.listdir(data_dir)):
        path = os.path.join(data_dir, name)
        if os.path.isdir(path) and any(
                os.path.exists(os.path.join(path, n)) for n in MATRIX_FILENAMES):
            found.append((ensemble_size(path), name))
    return [name for _, name in sorted(found)]


def default_data_dir(root):
    for candidate in (os.path.join(root, "data"), os.path.join(root, "partial", "out")):
        if available_targets(candidate):
            return candidate
    return os.path.join(root, "data")


def resolve_targets(spec, data_dir):
    included = available_targets(data_dir)
    shown = os.path.basename(os.path.normpath(data_dir))
    if str(spec).strip().lower() == ALL_TARGETS:
        if not included:
            raise FileNotFoundError(
                "--targets all found no target data under %r" % (shown,))
        return [(name, os.path.join(data_dir, name)) for name in included]
    listed = ", ".join(included) if included else "none found"
    missing = ("no data for target %%r: included targets are %s; %r runs every one "
               "of them. data/README.md explains how to add another."
               % (listed, ALL_TARGETS))
    pairs = []
    for want in str(spec).split(","):
        want = want.strip()
        if not want:
            continue
        found = next((path for path in (os.path.join(data_dir, want), want)
                      if os.path.exists(path)), None)
        if found is None:
            raise FileNotFoundError(missing % (want,))
        pairs.append((os.path.basename(os.path.normpath(want)), found))
    if not pairs:
        raise FileNotFoundError(missing % (spec,))
    return pairs


def print_table(headers, rows, align):
    widths = []
    for i in range(len(headers)):
        cells = [len(str(r[i])) for r in rows] + [len(str(headers[i]))]
        widths.append(max(cells))

    def line(cells):
        out = []
        for cell, width, how in zip(cells, widths, align):
            out.append(str(cell).ljust(width) if how == "l" else str(cell).rjust(width))
        return "  ".join(out).rstrip()

    print(line(headers))
    print("  ".join("-" * w for w in widths).rstrip())
    for row in rows:
        print(line(row))


def structure_offsets(S, mask):
    """b_j of Eq. (2) over the cells in mask, in kcal/mol; centred over the observed
    structures only, and a structure nobody observed keeps b_j = 0.
    """
    S = np.asarray(S, dtype=float)
    mask = np.asarray(mask, dtype=bool)
    b = np.zeros(S.shape[1])
    for j in range(S.shape[1]):
        col = mask[:, j]
        if col.any():
            b[j] = S[col, j].mean()
    seen = mask.any(axis=0)
    if seen.any():
        b[seen] -= b[seen].mean()
    return b


def check_offsets(rng, n=40, m=7, trials=5):
    """Raises unless structure_offsets is the vector debias_mean works with: a
    mismatch would mean this script measures something the algorithm never uses.
    """
    for _ in range(trials):
        S = rng.normal(-8.0, 1.5, size=(n, m))
        mask = rng.random((n, m)) < 0.3
        mask[0] = False                     # a ligand that observed nothing
        mask[:, 0] = False                  # a structure nobody observed
        b = structure_offsets(S, mask)
        count = mask.sum(axis=1)
        ok = count > 0
        Z = np.where(mask, S - b[None, :], 0.0)
        rebuilt = np.full(n, np.inf)
        rebuilt[ok] = Z[ok].sum(axis=1) / count[ok]
        reference = debias_mean(S, mask)
        gap = float(np.abs(rebuilt[ok] - reference[ok]).max()) if ok.any() else 0.0
        if not gap < 1e-12:
            raise AssertionError(
                "structure_offsets disagrees with debias_mean by %.3e" % gap)
    return True


def centred(b, where):
    v = np.asarray(b, dtype=float)[where]
    return v - v.mean() if v.size else v


def deviation_stats(estimate, reference):
    """Returns (MAE, RMSE, max absolute deviation) of estimate - reference."""
    if estimate.size == 0:
        return float("nan"), float("nan"), float("nan")
    err = estimate - reference
    return (float(np.abs(err).mean()),
            float(np.sqrt(np.mean(err ** 2))),
            float(np.abs(err).max()))


class OffsetProbe:
    """One row per observation round. stage_dock(..., probe=...) calls it after each
    round's observation with the live mask and survivor set; it only reads them.
    """

    def __init__(self, task, target, seed):
        self.S = np.asarray(task.S, dtype=float)
        self.target = target
        self.seed = int(seed)
        self.N, self.M, self.k = task.N, task.M, task.k
        self.ratio = 100.0 * task.k / task.N
        # at full depth every ligand observed every structure, so the column mean is
        # b_j of Eq. (2) up to the centring applied in __call__
        self.b_full = self.S.mean(axis=0)
        self.rows = []

    def __call__(self, step, depth, mask, alive):
        survivor = np.zeros(mask.shape[0], dtype=bool)
        survivor[alive] = True
        mask_survivors = mask & survivor[:, None]
        seen_observed = mask.any(axis=0)
        seen_survivors = mask_survivors.any(axis=0)
        # centre every vector on the structures both sets cover, so one that only one
        # side has observed injects no error
        common = seen_observed & seen_survivors
        full = centred(self.b_full, common)
        observed = centred(structure_offsets(self.S, mask), common)
        survivors = centred(structure_offsets(self.S, mask_survivors), common)
        mae_o, rmse_o, max_o = deviation_stats(observed, full)
        mae_s, rmse_s, max_s = deviation_stats(survivors, full)
        count_observed = mask.sum(axis=0)[common]
        count_survivors = mask_survivors.sum(axis=0)[common]
        spread = float(full.std()) if full.size else float("nan")
        self.rows.append(dict(
            target=self.target, N=self.N, M=self.M, k=self.k,
            realised_ratio_pct=self.ratio, seed=self.seed, step=int(step),
            depth=int(depth), n_survivors=int(len(alive)),
            n_eliminated=int(self.N - len(alive)),
            n_struct_observed=int(seen_observed.sum()),
            n_struct_survivors=int(seen_survivors.sum()),
            n_struct_common=int(common.sum()),
            ligands_per_structure_observed_mean=float(count_observed.mean()),
            ligands_per_structure_observed_min=int(count_observed.min()),
            ligands_per_structure_survivors_mean=float(count_survivors.mean()),
            ligands_per_structure_survivors_min=int(count_survivors.min()),
            mae_observed=mae_o, rmse_observed=rmse_o, maxdev_observed=max_o,
            mae_survivors=mae_s, rmse_survivors=rmse_s, maxdev_survivors=max_s,
            b_full_sd=spread,
            b_full_range=float(full.max() - full.min()) if full.size else float("nan"),
            rel_mae_observed=mae_o / spread, rel_mae_survivors=mae_s / spread,
            final_round=False, stop_reason="", final_depth=0))

    def finish(self, result):
        for row in self.rows:
            row["stop_reason"] = result.stop_reason
            row["final_depth"] = int(result.depth)
        if self.rows:
            self.rows[-1]["final_round"] = True
        return self.rows


def run_target(name, path, seeds, args):
    task = load_task(path, x=args.x, k_min=args.k_min)
    rows = []
    for seed in seeds:
        probe = OffsetProbe(task, name, seed)
        result = stage_dock(task, seed=seed, c=args.c, eta=args.eta, m=args.m,
                            B=args.B, probe=probe)
        rows.extend(probe.finish(result))
    return task, rows


def aggregate(frame, n_runs):
    """Pool by observation depth; n_runs is the target x seed count."""
    out = []
    for depth, part in frame.groupby("depth", sort=True):
        out.append(dict(
            depth=int(depth), runs=int(len(part)),
            runs_pct=100.0 * len(part) / n_runs,
            mean_survivors=part["n_survivors"].mean(),
            mean_ligands_per_structure_observed=part[
                "ligands_per_structure_observed_mean"].mean(),
            mean_ligands_per_structure_survivors=part[
                "ligands_per_structure_survivors_mean"].mean(),
            mae_observed=part["mae_observed"].mean(),
            rmse_observed=part["rmse_observed"].mean(),
            maxdev_observed=part["maxdev_observed"].mean(),
            worst_maxdev_observed=part["maxdev_observed"].max(),
            mae_survivors=part["mae_survivors"].mean(),
            rmse_survivors=part["rmse_survivors"].mean(),
            maxdev_survivors=part["maxdev_survivors"].mean(),
            worst_maxdev_survivors=part["maxdev_survivors"].max(),
            mean_b_full_sd=part["b_full_sd"].mean(),
            rel_mae_observed=part["rel_mae_observed"].mean(),
            rel_mae_survivors=part["rel_mae_survivors"].mean()))
    return pd.DataFrame(out, columns=AGG_COLUMNS)


def print_aggregate(agg):
    headers = ["depth", "runs", "survivors", "lig/struct obs", "lig/struct surv",
               "MAE obs", "RMSE obs", "max obs", "MAE surv", "RMSE surv",
               "max surv", "b_full SD"]
    align = "rrrrrrrrrrrr"
    rows = []
    for _, r in agg.iterrows():
        rows.append([int(r["depth"]), int(r["runs"]),
                     "%.1f" % r["mean_survivors"],
                     "%.1f" % r["mean_ligands_per_structure_observed"],
                     "%.1f" % r["mean_ligands_per_structure_survivors"],
                     "%.4f" % r["mae_observed"], "%.4f" % r["rmse_observed"],
                     "%.4f" % r["maxdev_observed"],
                     "%.4f" % r["mae_survivors"], "%.4f" % r["rmse_survivors"],
                     "%.4f" % r["maxdev_survivors"],
                     "%.4f" % r["mean_b_full_sd"]])
    print_table(headers, rows, align)


def build_parser():
    parser = argparse.ArgumentParser(
        description="Measure how far the offsets b_j built from the adaptively "
                    "observed cells drift from the full-matrix offsets.",
        epilog=EPILOG.strip(),
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--targets", default=ALL_TARGETS,
                        help="target names under --data-dir, or 'all'; %d targets x %d "
                             "seeds took %.1f min on one core (default: all)"
                             % (MEASURED_TARGETS, MEASURED_SEEDS,
                                ALL_TARGETS_MINUTES))
    parser.add_argument("--data-dir", default=None,
                        help="directory holding <target>/score_matrix.csv, relative "
                             "to the repository root unless absolute")
    parser.add_argument("--x", type=float, default=1.0,
                        help="top ratio x in percent; default: 1.0")
    parser.add_argument("--k-min", type=int, default=20,
                        help="lower bound on the top-k size; default: 20")
    parser.add_argument("--c", type=float, default=0.94,
                        help="rank-stability threshold (default: 0.94)")
    parser.add_argument("--eta", type=float, default=2.0,
                        help="pruning halving factor (default: 2.0)")
    parser.add_argument("--m", type=float, default=2.0,
                        help="survivor floor multiplier; default: 2.0")
    parser.add_argument("--B", type=int, default=6,
                        help="bootstrap resamples per stability test; default: 6")
    parser.add_argument("--seeds", type=parse_seeds, default="0-9",
                        help="seeds to pool over, as a range or a list (default: 0-9)")
    parser.add_argument("--out", default=None,
                        help="write the per-depth aggregate CSV to this path")
    parser.add_argument("--raw-out", default=None,
                        help="write one CSV row per target, seed and round to this "
                             "path")
    return parser


def write_frame(frame, path, what):
    directory = os.path.dirname(os.path.abspath(path))
    if directory:
        os.makedirs(directory, exist_ok=True)
    frame.to_csv(path, index=False)
    print("wrote %d %s rows to %s" % (len(frame), what, path))


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    data_dir = default_data_dir(ROOT) if args.data_dir is None \
        else (args.data_dir if os.path.isabs(args.data_dir)
              else os.path.join(ROOT, args.data_dir))
    try:
        targets = resolve_targets(args.targets, data_dir)
    except FileNotFoundError as exc:
        parser.error(exc.args[0] if exc.args else str(exc))
    seeds = args.seeds if isinstance(args.seeds, list) else parse_seeds(args.seeds)
    check_offsets(np.random.default_rng(0))

    print("Structure-offset drift of Eq. (2) under adaptive observation, on %d "
          "target(s)" % len(targets))
    print("x = %.3g %%   k_min = %d   c = %.3g   eta = %.3g   m = %.3g   B = %d   "
          "seeds = %d" % (args.x, args.k_min, args.c, args.eta, args.m, args.B,
                          len(seeds)))
    print("structure_offsets agrees with stagedock.estimator.debias_mean; b_full is "
          "read only after")
    print("each round through the default-off probe hook and enters no decision.")
    print()
    print("per target: rounds probed and the means over its rounds and seeds")
    headers = ["target", "N", "M", "k", "k/N %", "rounds", "MAE obs", "MAE surv",
               "worst max obs", "worst max surv"]
    align = "lrrrrrrrrr"

    rows, summary = [], []
    for name, path in targets:
        task, part = run_target(name, path, seeds, args)
        rows.extend(part)
        block = pd.DataFrame(part, columns=COLUMNS)
        summary.append([name, format(task.N, ","), task.M, task.k,
                        "%.2f" % (100.0 * task.k / task.N),
                        len(block) / len(seeds),
                        "%.4f" % block["mae_observed"].mean(),
                        "%.4f" % block["mae_survivors"].mean(),
                        "%.4f" % block["maxdev_observed"].max(),
                        "%.4f" % block["maxdev_survivors"].max()])
    print_table(headers, summary, align)

    frame = pd.DataFrame(rows, columns=COLUMNS)
    agg = aggregate(frame, len(targets) * len(seeds))
    print()
    print("per observation depth, pooled over %d targets x %d seeds = %d runs; "
          "deviations in kcal/mol"
          % (len(targets), len(seeds), len(targets) * len(seeds)))
    print_aggregate(agg)
    print()
    print("MAE / RMSE / max are the per-run values averaged over the runs that "
           "reached that depth;")
    print("b_full SD is the spread of the reference offsets over the same "
          "structures, i.e. the scale")
    print("the deviations should be read against. The runs column shows how many of "
          "the %d runs" % (len(targets) * len(seeds)))
    print("reached each depth, so the deeper rows describe a self-selected subset.")

    if args.raw_out:
        write_frame(frame, args.raw_out, "raw")
    if args.out:
        write_frame(agg, args.out, "aggregate")
    return 0


if __name__ == "__main__":
    sys.exit(main())
