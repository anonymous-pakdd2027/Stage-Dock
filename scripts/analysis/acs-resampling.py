#!/usr/bin/env python3
"""Resampling scheme of the Adaptive Cap Strategy: shipped dedup against weighted."""
from __future__ import annotations

import argparse
import copy
import hashlib
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "src"))

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

import stagedock.core as core
from stagedock import STOP_STABILITY, evaluate, load_task, stage_dock
from stagedock.data import MATRIX_FILENAMES, STRUCTURES_FILENAME
from stagedock.schedule import depth_ladder
from stagedock.stability import DEDUP, WEIGHTED, rank_stability

#: Shipped default first; the second entry labels the `scheme` column of both CSVs.
SCHEMES = [(DEDUP, "dedup (shipped)"), (WEIGHTED, "weighted")]

#: Run-level columns of --raw-out; the per-depth columns are appended after them.
BASE_COLUMNS = ["target", "N", "M", "k", "k_min", "selection_ratio_pct", "x", "c",
                "eta", "m", "B", "scheme", "seed", "dockings", "dockings_per_ligand",
                "depth", "rounds", "n_survivors", "stop_reason", "stability_stop",
                "recall", "selected_sha", "psi_tests", "psi_mean", "psi_last",
                "psi_alt_mean", "trajectory_verified"]

#: Columns of --out. A block fills the columns it defines and leaves the rest empty.
AGGREGATE_COLUMNS = ["block", "scheme", "depth", "metric", "n",
                     "dockings_per_ligand", "recall", "final_depth", "rounds",
                     "stability_stop_runs", "stability_stop_rate", "psi_mean",
                     "pairs_identical_to_dedup",
                     "paired_delta_mean", "pairs_differing", "wilcoxon_p_targets",
                     "psi_dedup", "psi_weighted", "psi_delta", "frac_weighted_lower",
                     "distinct_cells_measured", "distinct_cells_expected",
                     "retention_measured", "retention_expected"]

#: Run-level quantities compared pair by pair, same target and same seed.
PAIRED_METRICS = ["recall", "dockings_per_ligand", "depth", "rounds"]

ALL_TARGETS = "all"

EPILOG = """\
targets
  A target is any directory holding a score matrix: --data-dir defaults to data/ and
  then to partial/out. --targets all runs every target found; a comma-separated list
  runs only those.

protocol
  k = min(N, max(k_min, round(x * N / 100))), so the k_min floor binds only where
  round(x * N / 100) falls below it; k / N is printed per target rather than assumed
  equal to x. docs/SUPPLEMENTARY.md has the protocol."""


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
                raise argparse.ArgumentTypeError(f"empty seed range {part!r}")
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


def resolve_targets(targets, data_dir):
    included = available_targets(data_dir)
    shown = os.path.basename(os.path.normpath(data_dir))
    if str(targets).strip().lower() == ALL_TARGETS:
        if not included:
            raise FileNotFoundError(
                f"--targets all found no target data under {shown!r}")
        return [(name, os.path.join(data_dir, name)) for name in included]
    pairs = []
    for raw in str(targets).split(","):
        name = raw.strip()
        if not name:
            continue
        found = None
        for candidate in (os.path.join(data_dir, name), name):
            if os.path.exists(candidate):
                found = candidate
                break
        if found is None:
            listed = ", ".join(included) if included else "none found"
            raise FileNotFoundError(
                f"no data for target {name!r}: looked for "
                f"{os.path.join(shown, name)!r} and for it as a path. Included "
                f"targets: {listed}; '{ALL_TARGETS}' runs every one of them.")
        pairs.append((os.path.basename(os.path.normpath(name)), found))
    if not pairs:
        raise FileNotFoundError("--targets named no target")
    return pairs


def print_table(headers, rows, align):
    widths = [max(len(str(headers[i])), *(len(str(r[i])) for r in rows)) if rows
              else len(str(headers[i])) for i in range(len(headers))]
    def line(cells):
        out = []
        for cell, width, how in zip(cells, widths, align):
            out.append(str(cell).ljust(width) if how == "l" else str(cell).rjust(width))
        return "  ".join(out).rstrip()
    print(line(headers))
    print("  ".join("-" * w for w in widths).rstrip())
    for row in rows:
        print(line(row))


def expected_distinct(depth):
    """E[U_d] = d * (1 - (1 - 1/d)**d), the distinct cells left when d draws with
    replacement from d observed cells are collapsed. E[U_d] / d falls from 0.75 at
    d = 2 towards 1 - 1/e, so the collapsed sample has no fixed size."""
    depth = int(depth)
    return depth * (1.0 - (1.0 - 1.0 / depth) ** depth)


def distinct_per_row(idx):
    """Distinct draws per row. A path perm[i, :depth] holds distinct structures, so
    distinct indices and distinct cells are the same count."""
    ordered = np.sort(idx, axis=1)
    return 1 + (np.diff(ordered, axis=1) > 0).sum(axis=1)


def clone_rng(state):
    """A fresh generator carrying `state`, so it reproduces the same draws."""
    generator = np.random.default_rng()
    generator.bit_generator.state = copy.deepcopy(state)
    return generator


def make_recorder(record, alt_scheme):
    """Stand-in for rank_stability that records every test and returns its value.

    The real call goes first with the generator it was given, so the generator advances
    as in an uninstrumented run; the other aggregation and the replay then work on
    clones of the state taken before it, which is what makes the comparison
    fixed-state.
    """
    def recorder(S, perm, alive, depth, k, B, rng, scheme=DEDUP, correction=True):
        state = copy.deepcopy(rng.bit_generator.state)
        psi = rank_stability(S, perm, alive, depth, k, B, rng,
                             scheme=scheme, correction=correction)
        psi_alt = rank_stability(S, perm, alive, depth, k, B, clone_rng(state),
                                 scheme=alt_scheme, correction=correction)
        replay = clone_rng(state)
        cells = [distinct_per_row(replay.integers(0, depth, size=(len(alive), depth)))
                 for _ in range(B)]
        record.append(dict(depth=int(depth), alive=int(len(alive)), psi=float(psi),
                           psi_alt=float(psi_alt),
                           cells=float(np.mean([c.mean() for c in cells]))))
        return psi
    return recorder


def signature(result):
    """Everything a run decides, for the check that instrumentation changed nothing."""
    return (int(result.dockings), int(result.depth), int(result.rounds),
            str(result.stop_reason), int(result.n_survivors),
            tuple(sorted(int(i) for i in result.selected)),
            np.asarray(result.est, dtype=float).tobytes())


def other_scheme(scheme):
    return WEIGHTED if scheme == DEDUP else DEDUP


def selection_sha(selected):
    """Short digest of the top-k set, so two runs can be compared from --raw-out."""
    joined = ",".join(str(int(i)) for i in sorted(selected))
    return hashlib.sha256(joined.encode()).hexdigest()[:16]


def run_scheme(task, name, scheme, label, seeds, args):
    rows = []
    for seed in seeds:
        reference = stage_dock(task, seed=seed, c=args.c, eta=args.eta, m=args.m,
                               B=args.B, stability_scheme=scheme)
        record = []
        core.rank_stability = make_recorder(record, other_scheme(scheme))
        try:
            result = stage_dock(task, seed=seed, c=args.c, eta=args.eta, m=args.m,
                                B=args.B, stability_scheme=scheme)
        finally:
            core.rank_stability = rank_stability
        if signature(reference) != signature(result):
            raise RuntimeError(
                "recording the stability tests changed the run on %s seed %d; the "
                "measurement would not describe the released behaviour"
                % (name, seed))
        metrics = evaluate(task, result.est, result.selected)
        psi = [r["psi"] for r in record]
        row = dict(
            target=name, N=task.N, M=task.M, k=task.k, k_min=task.k_min,
            selection_ratio_pct=100.0 * task.k / task.N, x=args.x, c=args.c,
            eta=args.eta, m=args.m, B=args.B, scheme=label, seed=int(seed),
            dockings=result.dockings,
            dockings_per_ligand=result.dockings_per_ligand,
            depth=result.depth, rounds=result.rounds,
            n_survivors=result.n_survivors, stop_reason=result.stop_reason,
            stability_stop=bool(result.stop_reason == STOP_STABILITY),
            selected_sha=selection_sha(result.selected), psi_tests=len(record),
            psi_mean=float(np.mean(psi)) if psi else np.nan,
            psi_last=float(psi[-1]) if psi else np.nan,
            psi_alt_mean=float(np.mean([r["psi_alt"] for r in record]))
            if record else np.nan,
            trajectory_verified=True, **metrics)
        for entry in record:
            row["psi_d%d" % entry["depth"]] = entry["psi"]
            row["psi_alt_d%d" % entry["depth"]] = entry["psi_alt"]
            row["cells_d%d" % entry["depth"]] = entry["cells"]
            row["alive_d%d" % entry["depth"]] = entry["alive"]
        rows.append(row)
    return rows


def order_columns(frame):
    depths = sorted({int(name.split("_d")[-1]) for name in frame.columns
                     if "_d" in name and name.split("_d")[-1].isdigit()})
    extra = []
    for depth in depths:
        for prefix in ("psi", "psi_alt", "cells", "alive"):
            column = "%s_d%d" % (prefix, depth)
            if column in frame.columns:
                extra.append(column)
    return frame[[c for c in BASE_COLUMNS if c in frame.columns] + extra]


def run_rows(frame, seeds):
    """The `run` block: macro means over the per-target seed means."""
    columns = ["dockings_per_ligand", "recall", "depth", "rounds", "psi_mean"]
    base = frame[frame["scheme"] == SCHEMES[0][1]]
    rows = []
    for _, label in SCHEMES:
        part = frame[frame["scheme"] == label]
        means = part.groupby("target", sort=False)[columns].mean().mean()
        stops = int(part["stability_stop"].sum())
        same = ""
        if label != SCHEMES[0][1]:
            merged = part.merge(base, on=["target", "seed"], suffixes=("", "_base"))
            same = int((merged["selected_sha"] == merged["selected_sha_base"]).sum())
        rows.append(dict(
            block="run", scheme=label, n=len(part),
            dockings_per_ligand=means["dockings_per_ligand"],
            recall=means["recall"], final_depth=means["depth"],
            rounds=means["rounds"], stability_stop_runs=stops,
            stability_stop_rate=stops / float(len(part)),
            psi_mean=means["psi_mean"], pairs_identical_to_dedup=same))
    return rows


def paired_rows(frame):
    """The `paired` block: weighted - dedup on the same target and seed. The Wilcoxon
    test runs over the per-target means, so a target is the independent unit."""
    keys = ["target", "seed"]
    base = frame[frame["scheme"] == SCHEMES[0][1]].set_index(keys).sort_index()
    alt = frame[frame["scheme"] == SCHEMES[1][1]].set_index(keys).sort_index()
    if not base.index.equals(alt.index):
        raise RuntimeError("the two schemes did not run the same target/seed pairs")
    rows = []
    for metric in PAIRED_METRICS:
        delta = alt[metric] - base[metric]
        per_target = delta.groupby("target").mean()
        pvalue = np.nan
        if len(per_target) > 1 and float(np.abs(per_target).max()) > 0:
            pvalue = float(wilcoxon(per_target, zero_method="zsplit").pvalue)
        rows.append(dict(block="paired", metric=metric, n=len(delta),
                         paired_delta_mean=float(delta.mean()),
                         pairs_differing=int((delta != 0).sum()),
                         wilcoxon_p_targets=pvalue))
    return rows


def depth_rows(frame, depths):
    own, fixed, cells = [], [], []
    base_label, alt_label = SCHEMES[0][1], SCHEMES[1][1]
    for depth in depths:
        psi_base = frame.loc[frame["scheme"] == base_label, "psi_d%d" % depth].dropna()
        psi_alt_run = frame.loc[frame["scheme"] == alt_label,
                                "psi_d%d" % depth].dropna()
        own.append(dict(block="psi_trajectory", depth=depth,
                        n=int(min(len(psi_base), len(psi_alt_run))),
                        psi_dedup=psi_base.mean(), psi_weighted=psi_alt_run.mean(),
                        psi_delta=psi_alt_run.mean() - psi_base.mean()))
        # fixed state: the other aggregation recomputed from a clone of the generator
        # state at that same test
        part = frame[frame["scheme"] == base_label]
        pair = part[["psi_d%d" % depth, "psi_alt_d%d" % depth]].dropna()
        left = pair["psi_d%d" % depth]
        right = pair["psi_alt_d%d" % depth]
        fixed.append(dict(block="psi_fixed_state", depth=depth, n=len(pair),
                          psi_dedup=left.mean(), psi_weighted=right.mean(),
                          psi_delta=(right - left).mean(),
                          frac_weighted_lower=float((right < left).mean())))
        measured = part["cells_d%d" % depth].dropna()
        cells.append(dict(block="distinct_cells", depth=depth, n=len(measured),
                          distinct_cells_measured=measured.mean(),
                          distinct_cells_expected=expected_distinct(depth),
                          retention_measured=measured.mean() / float(depth),
                          retention_expected=expected_distinct(depth) / float(depth)))
    return own + fixed + cells


def tested_depths(frame):
    return sorted({int(name[len("psi_d"):]) for name in frame.columns
                   if name.startswith("psi_d") and name[len("psi_d"):].isdigit()})


def print_run_block(aggregate):
    part = aggregate[aggregate["block"] == "run"]
    headers = ["scheme", "runs", "D/N", "recall", "depth", "rounds", "psi>=c",
               "mean psi", "same as dedup"]
    rows = []
    for _, row in part.iterrows():
        rows.append([row["scheme"], int(row["n"]),
                     "%.2f" % row["dockings_per_ligand"],
                     "%.4f" % row["recall"], "%.2f" % row["final_depth"],
                     "%.2f" % row["rounds"],
                     "%d/%d" % (int(row["stability_stop_runs"]), int(row["n"])),
                     "%.4f" % row["psi_mean"],
                     "" if row["pairs_identical_to_dedup"] == ""
                     else "%d/%d" % (int(row["pairs_identical_to_dedup"]),
                                     int(row["n"]))])
    print_table(headers, rows, "lrrrrrrrr")


def print_paired_block(aggregate):
    part = aggregate[aggregate["block"] == "paired"]
    headers = ["quantity", "pairs", "mean delta", "pairs differing", "Wilcoxon p"]
    rows = []
    for _, row in part.iterrows():
        pvalue = row["wilcoxon_p_targets"]
        rows.append([row["metric"], int(row["n"]),
                     "%+.6f" % row["paired_delta_mean"],
                     "%d/%d" % (int(row["pairs_differing"]), int(row["n"])),
                     "n/a" if pvalue == "" or not np.isfinite(pvalue)
                     else "%.4f" % pvalue])
    print_table(headers, rows, "lrrrr")


def print_depth_block(aggregate):
    own = aggregate[aggregate["block"] == "psi_trajectory"].set_index("depth")
    fixed = aggregate[aggregate["block"] == "psi_fixed_state"].set_index("depth")
    cells = aggregate[aggregate["block"] == "distinct_cells"].set_index("depth")
    headers = ["d", "tests", "psi dedup", "psi weighted", "psi weighted", "d psi",
               "w lower", "distinct", "E[U_d]", "retention"]
    second = ["", "", "(own run)", "(own run)", "(fixed)", "(fixed)", "(fixed)",
              "measured", "formula", "measured"]
    rows = [second]
    for depth in cells.index:
        rows.append([int(depth), int(fixed.loc[depth, "n"]),
                     "%.4f" % own.loc[depth, "psi_dedup"],
                     "%.4f" % own.loc[depth, "psi_weighted"],
                     "%.4f" % fixed.loc[depth, "psi_weighted"],
                     "%+.4f" % fixed.loc[depth, "psi_delta"],
                     "%.3f" % fixed.loc[depth, "frac_weighted_lower"],
                     "%.4f" % cells.loc[depth, "distinct_cells_measured"],
                     "%.4f" % cells.loc[depth, "distinct_cells_expected"],
                     "%.4f" % cells.loc[depth, "retention_measured"]])
    print_table(headers, rows, "rrrrrrrrrr")


def build_parser():
    parser = argparse.ArgumentParser(
        description="Compare the shipped dedup aggregation of the Adaptive Cap "
                    "Strategy against the default-off multiplicity-weighted one.",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--targets", default=ALL_TARGETS,
                        help="comma-separated target names under --data-dir, or "
                             "'all' (default: all)")
    parser.add_argument("--data-dir", default=None,
                        help="directory holding <target>/score_matrix.csv, relative "
                             "to the repository root unless absolute")
    parser.add_argument("--seeds", type=parse_seeds, default="0-9",
                        help="seeds to average over, as a range or a list "
                             "(default: 0-9)")
    parser.add_argument("--x", type=float, default=1.0,
                        help="top ratio x in percent (default: 1.0)")
    parser.add_argument("--k-min", type=int, default=20,
                        help="lower bound on the top-k size (default: 20)")
    parser.add_argument("--c", type=float, default=0.94,
                        help="rank-stability threshold (default: 0.94)")
    parser.add_argument("--eta", type=float, default=2.0,
                        help="halving factor (default: 2.0)")
    parser.add_argument("--m", type=float, default=2.0,
                        help="survivor floor multiplier (default: 2.0)")
    parser.add_argument("--B", type=int, default=6,
                        help="bootstrap resamples per stability test (default: 6)")
    parser.add_argument("--out", default=None,
        help="write the aggregate CSV here; omitted, nothing is written")
    parser.add_argument("--raw-out", default=None,
        help="write one CSV row per target and seed here; omitted, nothing is written")
    return parser


def write_csv(frame, path):
    directory = os.path.dirname(os.path.abspath(path))
    if directory:
        os.makedirs(directory, exist_ok=True)
    frame.to_csv(path, index=False)
    inside = os.path.relpath(path, ROOT)
    print("wrote %d rows to %s"
          % (len(frame), path if inside.startswith(os.pardir) else inside))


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

    print("Adaptive Cap Strategy resampling scheme: %s against %s"
          % (SCHEMES[0][1], SCHEMES[1][1]))
    print("x = %.3g %%   k_min = %d   c = %.3g   eta = %.3g   m = %.3g   B = %d   "
          "seeds = %d" % (args.x, args.k_min, args.c, args.eta, args.m, args.B,
                          len(seeds)))
    print("%d targets x %d schemes x %d seeds = %d runs; each run is repeated "
          "uninstrumented and the two trajectories compared."
          % (len(targets), len(SCHEMES), len(seeds),
             len(targets) * len(SCHEMES) * len(seeds)))
    print()
    print("per target, k / N is the realised selection ratio; it equals x unless the "
          "k_min floor binds")
    header = "%-8s  %5s  %4s  %4s  %8s  %s" % ("target", "N", "M", "k", "k/N %",
                                               "stability ladder")
    print(header)
    print("-" * len(header))

    rows = []
    for name, path in targets:
        task = load_task(path, x=args.x, k_min=args.k_min)
        ladder = [d for d in depth_ladder(1, args.eta, task.M, [1]) if 2 <= d < task.M]
        for scheme, label in SCHEMES:
            rows.extend(run_scheme(task, name, scheme, label, seeds, args))
        print("%-8s  %5s  %4d  %4d  %8.2f  %s"
              % (name, format(task.N, ","), task.M, task.k,
                 100.0 * task.k / task.N,
                 ", ".join(str(d) for d in ladder)), flush=True)

    frame = order_columns(pd.DataFrame(rows))
    depths = tested_depths(frame)
    aggregate = pd.DataFrame(run_rows(frame, seeds) + paired_rows(frame)
                             + depth_rows(frame, depths))
    aggregate = aggregate.reindex(columns=AGGREGATE_COLUMNS).fillna("")

    print()
    print("run level, macro means over the %d per-target means of %d seeds each"
          % (len(targets), len(seeds)))
    print_run_block(aggregate)
    print()
    print("paired over the %d (target, seed) pairs; the test treats a target as the "
          "independent unit" % (len(targets) * len(seeds)))
    print_paired_block(aggregate)
    print()
    print("round-wise psi and the collapsed sample, pooled over the stability tests "
          "at each depth")
    print_depth_block(aggregate)
    print()
    print("'psi weighted (fixed)' is recomputed at the shipped run's own observation "
          "mask and drawn")
    print("index array, so it differs from 'psi dedup (own run)' only by duplicate "
          "handling.")
    print()

    out = None if args.out is None else (
        args.out if os.path.isabs(args.out) else os.path.join(ROOT, args.out))
    raw_out = None if args.raw_out is None else (
        args.raw_out if os.path.isabs(args.raw_out)
        else os.path.join(ROOT, args.raw_out))
    if raw_out is not None:
        write_csv(frame, raw_out)
    if out is not None:
        write_csv(aggregate, out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
