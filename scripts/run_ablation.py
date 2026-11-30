#!/usr/bin/env python3
"""2x2 ablation of the One-more View Strategy against the Adaptive Cap Strategy."""
from __future__ import annotations

import argparse
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

import pandas as pd

from stagedock import STOP_STABILITY, evaluate, load_task, stage_dock
from stagedock.data import MATRIX_FILENAMES, STRUCTURES_FILENAME

COLUMNS = ["target", "N", "M", "k", "x", "c", "eta", "m", "B",
           "one_more_view", "adaptive_cap", "cell", "seed", "dockings",
           "dockings_per_ligand", "depth", "rounds", "n_survivors",
           "stop_reason", "recall", "spearman_rho", "kendall_tau"]

# third entry is the 2x2 table label, fourth the per-target column heading
CELLS = [(True, True, "Stage-Dock", "Stage-Dock"),
         (True, False, "Early Stage only", "Early only"),
         (False, True, "Late Stage only", "Late only"),
         (False, False, "SH only", "SH only")]

ALL_TARGETS = "all"

# measured on one CPU core: 14 targets x 4 cells x 10 seeds = 560 runs
ALL_TARGETS_MINUTES = 2.5

TARGETS_NOTE = """\
targets
  A target is any directory holding a score matrix: --data-dir defaults to data/ and
  then to partial/out, where
  partial/assemble.py writes the ones you docked yourself. --target all runs every
  target found. The evaluation set is bclxl, keap1, mcl1, mdm2, inha, tp53, bcl6,
  mk14, esr1, hs90a, bace1, kras, brd4 and ywhas, by ascending ensemble size M.
"""

EPILOG = TARGETS_NOTE + """

protocol
  Adaptive Cap combines retaining 2k candidates with stability-based termination.
  The "w/o Adaptive Cap" cells remove both by default: m = 1 and stopping at k
  survivors or depth M. Pass --m 2 --m-no-cap 2 to isolate the stopping component
  at a shared survivor floor."""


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
        description="Run the One-more View x Adaptive Cap 2x2 ablation on one target "
                    "or on all 14.",
        epilog=EPILOG.strip(),
        formatter_class=_HelpFormatter)
    parser.add_argument("--target", default="esr1",
                        help="target name under --data-dir, a path to a score matrix, "
                             "or 'all' for every target found (about %.1f min for all "
                             "14)" % ALL_TARGETS_MINUTES)
    parser.add_argument("--data-dir", default=None,
                        help="directory holding <target>/score_matrix.csv, "
                             "relative to the repository root unless absolute")
    parser.add_argument("--x", type=float, default=1.0,
                        help="top ratio x in percent")
    parser.add_argument("--k-min", type=int, default=20,
                        help="lower bound on the top-k size")
    parser.add_argument("--c", type=float, default=0.94,
                        help="rank-stability threshold of the Adaptive Cap Strategy")
    parser.add_argument("--eta", type=float, default=2.0,
                        help="halving factor of the Aggressive Pruning Strategy")
    parser.add_argument("--m", type=float, default=2.0,
                        help="floor multiplier for the cells with the Adaptive Cap")
    parser.add_argument("--m-no-cap", type=float, default=1.0,
                        help="floor multiplier for the cells without the Adaptive Cap")
    parser.add_argument("--B", type=int, default=6,
                        help="bootstrap resamples per stability test")
    parser.add_argument("--seeds", type=parse_seeds, default="0-9",
                        help="inclusive range, comma-separated list, or a mix "
                             "(default: 0-9, the ten seeds of the protocol)")
    parser.add_argument("--one-more-view", choices=("on", "off", "both"),
                        default="both",
                        help="restrict the One-more View Strategy axis")
    parser.add_argument("--adaptive-cap", choices=("on", "off", "both"),
                        default="both",
                        help="restrict the Adaptive Cap Strategy axis")
    parser.add_argument("--output", default=None,
                        help="write one CSV row per target, cell and seed to this path")
    return parser


def wanted(choice, value):
    """True when the CLI `choice` keeps the axis setting `value`."""
    return choice == "both" or (choice == "on") == bool(value)


def run_cells(task, name, cells, seeds, args):
    rows = []
    for ovs, acs, label, _ in cells:
        m = args.m if acs else args.m_no_cap
        for seed in seeds:
            result = stage_dock(task, seed=seed, c=args.c, eta=args.eta, m=m,
                                B=args.B, one_more_view=ovs, adaptive_cap=acs)
            metrics = evaluate(task, result.est, result.selected)
            rows.append(dict(
                target=name, N=task.N, M=task.M, k=task.k, x=args.x,
                c=args.c, eta=args.eta, m=m, B=args.B,
                one_more_view=ovs, adaptive_cap=acs, cell=label, seed=int(seed),
                dockings=result.dockings,
                dockings_per_ligand=result.dockings_per_ligand,
                depth=result.depth, rounds=result.rounds,
                n_survivors=result.n_survivors, stop_reason=result.stop_reason,
                **metrics))
    return rows


def print_settings(args, seeds):
    print("x = %.3g %%   c = %.3g   eta = %.3g   B = %d   m = %.3g (with cap) / "
          "%.3g (without cap)   seeds = %d"
          % (args.x, args.c, args.eta, args.B, args.m, args.m_no_cap, len(seeds)))


def print_grid(frame, cells, macro):
    """`macro` averages the per-target means instead of all rows at once."""
    columns = ["dockings_per_ligand", "recall", "spearman_rho", "kendall_tau",
               "depth", "rounds"]
    headers = ["One-more View", "Adaptive Cap", "configuration", "D/N", "recall",
               "rho", "tau", "depth", "rounds", "psi>=c"]
    align = "llllrrrrrr"
    table = []
    for ovs, acs, label, _ in cells:
        part = frame[(frame["one_more_view"] == ovs) & (frame["adaptive_cap"] == acs)]
        means = part.groupby("target", sort=False)[columns].mean().mean() if macro \
            else part[columns].mean()
        table.append(["w/" if ovs else "w/o", "w/" if acs else "w/o", label,
                      "%.2f" % means["dockings_per_ligand"],
                      "%.4f" % means["recall"],
                      "%.4f" % means["spearman_rho"],
                      "%.4f" % means["kendall_tau"],
                      "%.1f" % means["depth"],
                      "%.1f" % means["rounds"],
                      "%d/%d" % (int((part["stop_reason"] == STOP_STABILITY).sum()),
                                 len(part))])
    print_table(headers, table, align)


def run_one_target(name, path, cells, seeds, args):
    task = load_task(path, x=args.x, k_min=args.k_min)
    print("One-more View x Adaptive Cap ablation on %s   N = %s   M = %d   k = %d"
          % (name, format(task.N, ","), task.M, task.k))
    print_settings(args, seeds)
    print("one target; --target all runs every included target and averages the 2x2 "
          "table over them")
    print("(about %.1f min for all 14 targets with the ten default seeds)."
          % ALL_TARGETS_MINUTES)
    print()
    frame = pd.DataFrame(run_cells(task, name, cells, seeds, args), columns=COLUMNS)
    print_grid(frame, cells, macro=False)
    print()
    print("D/N, recall, rho and tau are means over %d %s; the psi>=c column counts "
          "the runs" % (len(seeds), "seed" if len(seeds) == 1 else "seeds"))
    print("stopped by the Adaptive Cap Strategy rather than by reaching depth M.")
    return frame


def run_all_targets(targets, cells, seeds, args):
    print("One-more View x Adaptive Cap ablation on all %d included targets"
          % len(targets))
    print_settings(args, seeds)
    print("%d targets x %d %s x %d %s = %d runs; a row is printed as each "
          "target finishes."
          % (len(targets), len(cells), "cell" if len(cells) == 1 else "cells",
             len(seeds), "seed" if len(seeds) == 1 else "seeds",
             len(targets) * len(cells) * len(seeds)))
    print("All 14 targets with the four cells and the ten default seeds")
    print("take about %.1f min on one CPU core." % ALL_TARGETS_MINUTES)
    print()
    fmt = "%-7s  %7s  %4s  %4s" + "  %15s" * len(cells)
    header = (fmt % (("target", "N", "M", "k")
                     + tuple(column for _, _, _, column in cells))).rstrip()
    print("per target, each cell as D/N / recall; --output records every cell, "
          "target and seed")
    print(header)
    print("-" * len(header))

    rows = []
    for name, path in targets:
        task = load_task(path, x=args.x, k_min=args.k_min)
        part = pd.DataFrame(run_cells(task, name, cells, seeds, args), columns=COLUMNS)
        rows.append(part)
        summaries = []
        for _, _, label, _ in cells:
            block = part[part["cell"] == label]
            summaries.append("%.2f / %.4f" % (block["dockings_per_ligand"].mean(),
                                              block["recall"].mean()))
        print((fmt % ((name, format(task.N, ","), task.M, task.k)
                      + tuple(summaries))).rstrip(), flush=True)

    frame = pd.concat(rows, ignore_index=True)
    print()
    print_grid(frame, cells, macro=True)
    print()
    print("Every value is the unweighted mean of the %d per-target means, %d %s each, "
          "which is" % (len(targets), len(seeds),
                        "seed" if len(seeds) == 1 else "seeds"))
    print("the shape of the reported table; the psi>=c column counts the runs "
          "stopped by the")
    print("Adaptive Cap Strategy rather than by reaching depth M.")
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

    cells = [cell for cell in CELLS
             if wanted(args.one_more_view, cell[0])
             and wanted(args.adaptive_cap, cell[1])]
    if not cells:
        raise SystemExit("the --one-more-view and --adaptive-cap filters select no cell")

    if len(targets) == 1:
        frame = run_one_target(targets[0][0], targets[0][1], cells, seeds, args)
    else:
        frame = run_all_targets(targets, cells, seeds, args)

    if args.output:
        directory = os.path.dirname(os.path.abspath(args.output))
        if directory:
            os.makedirs(directory, exist_ok=True)
        frame.to_csv(args.output, index=False)
        print("wrote %d rows to %s" % (len(frame), args.output))
    return 0


if __name__ == "__main__":
    sys.exit(main())
