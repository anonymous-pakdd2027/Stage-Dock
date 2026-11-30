#!/usr/bin/env python3
"""Sensitivity of Stage-Dock to the rank-stability threshold `c`, swept over a grid."""
from __future__ import annotations

import argparse
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

import pandas as pd

from stagedock import STOP_STABILITY, evaluate, load_task, stage_dock
from stagedock.data import MATRIX_FILENAMES, STRUCTURES_FILENAME

# the reported table collapses 0.98 and 0.99 into one row; they gave identical values
C_VALUES = [0.85, 0.88, 0.90, 0.92, 0.93, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99]

C_DEFAULT = 0.94

COLUMNS = ["target", "N", "M", "k", "x", "c", "eta", "m", "B",
           "one_more_view", "adaptive_cap", "seed", "dockings",
           "dockings_per_ligand", "depth", "rounds", "n_survivors",
           "stop_reason", "stability_stop", "recall", "spearman_rho",
           "kendall_tau"]

ALL_TARGETS = "all"

# measured on one CPU core: 14 targets x 11 thresholds x 10 seeds = 1,540 runs
ALL_TARGETS_MINUTES = 11

TARGETS_NOTE = """\
targets
  A target is any directory holding a score matrix: --data-dir defaults to data/ and
  then to partial/out, where
  partial/assemble.py writes the ones you docked yourself. --target all runs every
  target found. The evaluation set is bclxl, keap1, mcl1, mdm2, inha, tp53, bcl6,
  mk14, esr1, hs90a, bace1, kras, brd4 and ywhas, by ascending ensemble size M.
"""

EPILOG = TARGETS_NOTE + """

reading the table
  The stability-stop rate is the fraction of runs that stopped because psi >= c; the
  remainder reached full depth d = M. Printed values are means over --seeds, and with
  --target all the unweighted mean of the per-target means."""


def parse_seeds(text):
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


def parse_floats(text):
    values = [float(v) for v in str(text).replace(" ", "").split(",") if v]
    if not values:
        raise argparse.ArgumentTypeError("no threshold given")
    return values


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


def resolve_targets(target, data_dir):
    for candidate in (os.path.join(data_dir, target), target):
        if os.path.exists(candidate):
            return [(os.path.basename(os.path.normpath(target)), candidate)]
    included = available_targets(data_dir)
    shown = os.path.basename(os.path.normpath(data_dir))
    if str(target).lower() == ALL_TARGETS:
        if not included:
            raise FileNotFoundError(
                f"--target all found no target data under {shown!r}")
        return [(name, os.path.join(data_dir, name)) for name in included]
    listed = ", ".join(included) if included else "none found"
    raise FileNotFoundError(
        f"no data for target {target!r}: looked for {os.path.join(shown, target)!r} "
        f"and for it as a path. Included targets: {listed}; '{ALL_TARGETS}' runs "
        f"every one of them. data/README.md explains how to add another.")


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


class _HelpFormatter(argparse.ArgumentDefaultsHelpFormatter,
                     argparse.RawDescriptionHelpFormatter):
    """Appends each default to the help text; `--seeds` already states its own."""

    def _get_help_string(self, action):
        if "--seeds" in action.option_strings:
            return action.help
        return super()._get_help_string(action)


def build_parser():
    parser = argparse.ArgumentParser(
        description="Sweep the rank-stability threshold c on one target or on all 14.",
        epilog=EPILOG.strip(),
        formatter_class=_HelpFormatter)
    parser.add_argument("--target", default="esr1",
                        help="target name under --data-dir, a path to a score matrix, "
                             "or 'all' for every target found (about %d min for all "
                             "14 over the full grid)" % ALL_TARGETS_MINUTES)
    parser.add_argument("--data-dir", default=None,
                        help="directory holding <target>/score_matrix.csv, "
                             "relative to the repository root unless absolute")
    parser.add_argument("--x", type=float, default=1.0,
                        help="top ratio x in percent")
    parser.add_argument("--k-min", type=int, default=20,
                        help="lower bound on the top-k size")
    parser.add_argument("--c-values", type=parse_floats,
                        default=",".join("%g" % v for v in C_VALUES),
                        help="comma-separated c grid")
    parser.add_argument("--eta", type=float, default=2.0,
                        help="halving factor of the Aggressive Pruning Strategy")
    parser.add_argument("--m", type=float, default=2.0,
                        help="floor multiplier: pruning stops at max(k, ceil(m*k))")
    parser.add_argument("--B", type=int, default=6,
                        help="bootstrap resamples per stability test")
    parser.add_argument("--seeds", type=parse_seeds, default="0-9",
                        help="inclusive range, comma-separated list, or a mix "
                             "(default: 0-9, the ten seeds of the protocol)")
    parser.add_argument("--no-one-more-view", dest="one_more_view",
                        action="store_false",
                        help="disable the One-more View Strategy "
                             "(one_more_view=%(default)s without it)")
    parser.add_argument("--output", default=None,
                        help="write one CSV row per target, threshold and seed to "
                             "this path")
    return parser


def run_grid(task, name, c_values, seeds, args):
    rows = []
    for c in c_values:
        for seed in seeds:
            result = stage_dock(task, seed=seed, c=c, eta=args.eta, m=args.m,
                                B=args.B, one_more_view=args.one_more_view,
                                adaptive_cap=True)
            metrics = evaluate(task, result.est, result.selected)
            rows.append(dict(
                target=name, N=task.N, M=task.M, k=task.k, x=args.x,
                c=c, eta=args.eta, m=args.m, B=args.B,
                one_more_view=args.one_more_view, adaptive_cap=True,
                seed=int(seed), dockings=result.dockings,
                dockings_per_ligand=result.dockings_per_ligand,
                depth=result.depth, rounds=result.rounds,
                n_survivors=result.n_survivors, stop_reason=result.stop_reason,
                stability_stop=result.stop_reason == STOP_STABILITY, **metrics))
    return rows


def print_settings(args, seeds):
    print("x = %.3g %%   eta = %.3g   m = %.3g   B = %d   OVS = %s   seeds = %d"
          % (args.x, args.eta, args.m, args.B,
             "on" if args.one_more_view else "off", len(seeds)))


def print_sweep(frame, c_values, macro):
    """`macro` averages the per-target means instead of all rows at once."""
    columns = ["dockings_per_ligand", "recall", "spearman_rho", "kendall_tau",
               "depth", "rounds", "n_survivors", "stability_stop"]
    headers = ["c", "D/N", "recall", "rho", "tau", "depth", "rounds",
               "survivors", "stability-stop rate"]
    align = "lrrrrrrrr"
    table = []
    for c in c_values:
        part = frame[frame["c"] == c]
        means = part.groupby("target", sort=False)[columns].mean().mean() if macro \
            else part[columns].mean()
        label = "%.2f (default)" % c if abs(c - C_DEFAULT) < 1e-12 else "%.2f" % c
        table.append([label,
                      "%.2f" % means["dockings_per_ligand"],
                      "%.4f" % means["recall"],
                      "%.4f" % means["spearman_rho"],
                      "%.4f" % means["kendall_tau"],
                      "%.1f" % means["depth"],
                      "%.1f" % means["rounds"],
                      "%.1f" % means["n_survivors"],
                      "%3d %% (%d/%d)"
                      % (int(round(100 * float(means["stability_stop"]))),
                         int(part["stability_stop"].sum()), len(part))])
    print_table(headers, table, align)


def run_one_target(name, path, c_values, seeds, args):
    task = load_task(path, x=args.x, k_min=args.k_min)
    print("Stability threshold sweep on %s   N = %s   M = %d   k = %d"
          % (name, format(task.N, ","), task.M, task.k))
    print_settings(args, seeds)
    print("one target; --target all runs every included target and averages the grid "
          "over them")
    print("(about %d min for all 14 targets with the full grid and the ten "
          "default seeds)." % ALL_TARGETS_MINUTES)
    print()
    frame = pd.DataFrame(run_grid(task, name, c_values, seeds, args), columns=COLUMNS)
    print_sweep(frame, c_values, macro=False)
    print()
    print("The stability-stop rate is the fraction of runs that stopped because "
          "psi >= c; the")
    print("remainder reached full depth d = M. Means are over %d %s."
          % (len(seeds), "seed" if len(seeds) == 1 else "seeds"))
    return frame


def run_all_targets(targets, c_values, seeds, args):
    reference = C_DEFAULT if any(abs(c - C_DEFAULT) < 1e-12 for c in c_values) \
        else c_values[0]
    print("Stability threshold sweep on all %d included targets" % len(targets))
    print_settings(args, seeds)
    print("%d targets x %d %s x %d %s = %d runs; a row is printed as each target "
          "finishes."
          % (len(targets), len(c_values),
             "threshold" if len(c_values) == 1 else "thresholds", len(seeds),
             "seed" if len(seeds) == 1 else "seeds",
             len(targets) * len(c_values) * len(seeds)))
    print("All 14 targets over the full grid and the ten default seeds")
    print("take about %d min on one CPU core." % ALL_TARGETS_MINUTES)
    print()
    fmt = "%-7s  %7s  %4s  %4s  %6s  %7s  %6s  %7s"
    header = (fmt % ("target", "N", "M", "k", "D/N", "recall", "depth",
                     "psi>=c")).rstrip()
    print("per target, the c = %.2f row; --output records every threshold, target "
          "and seed" % reference)
    print(header)
    print("-" * len(header))

    rows = []
    for name, path in targets:
        task = load_task(path, x=args.x, k_min=args.k_min)
        part = pd.DataFrame(run_grid(task, name, c_values, seeds, args),
                            columns=COLUMNS)
        rows.append(part)
        shown = part[part["c"] == reference]
        print((fmt % (name, format(task.N, ","), task.M, task.k,
                      "%.2f" % shown["dockings_per_ligand"].mean(),
                      "%.4f" % shown["recall"].mean(),
                      "%.1f" % shown["depth"].mean(),
                      "%d/%d" % (int(shown["stability_stop"].sum()),
                                 len(shown)))).rstrip(), flush=True)

    frame = pd.concat(rows, ignore_index=True)
    print()
    print_sweep(frame, c_values, macro=True)
    print()
    print("Every value is the unweighted mean of the %d per-target means, %d %s each, "
          "which is" % (len(targets), len(seeds),
                        "seed" if len(seeds) == 1 else "seeds"))
    print("the shape of the reported table. The stability-stop rate is the fraction "
          "of runs")
    print("that stopped because psi >= c; the remainder reached full depth d = M.")
    return frame


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    data_dir = default_data_dir(ROOT) if args.data_dir is None \
        else (args.data_dir if os.path.isabs(args.data_dir)
              else os.path.join(ROOT, args.data_dir))
    # a mistyped target is a usage error: one line and exit status 2, not a traceback
    try:
        targets = resolve_targets(args.target, data_dir)
    except FileNotFoundError as exc:
        parser.error(exc.args[0] if exc.args else str(exc))
    seeds = args.seeds if isinstance(args.seeds, list) else parse_seeds(args.seeds)
    c_values = args.c_values if isinstance(args.c_values, list) \
        else parse_floats(args.c_values)

    if len(targets) == 1:
        frame = run_one_target(targets[0][0], targets[0][1], c_values, seeds, args)
    else:
        frame = run_all_targets(targets, c_values, seeds, args)

    if args.output:
        directory = os.path.dirname(os.path.abspath(args.output))
        if directory:
            os.makedirs(directory, exist_ok=True)
        frame.to_csv(args.output, index=False)
        print("wrote %d rows to %s" % (len(frame), args.output))
    return 0


if __name__ == "__main__":
    sys.exit(main())
