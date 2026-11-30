#!/usr/bin/env python3
"""Run Stage-Dock on one target, or on every included target with `--target all`."""
from __future__ import annotations

import argparse
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

import pandas as pd

from stagedock import (STOP_STABILITY, evaluate, load_task, stage_dock,
                       survivor_multiplier)
from stagedock.data import MATRIX_FILENAMES, STRUCTURES_FILENAME

COLUMNS = ["target", "N", "M", "k", "x", "c", "eta", "m", "B",
           "one_more_view", "adaptive_cap", "seed", "dockings",
           "dockings_per_ligand", "depth", "rounds", "n_survivors",
           "stop_reason", "recall", "spearman_rho", "kendall_tau"]

ALL_TARGETS = "all"

# measured on one CPU core: 14 targets x 10 seeds = 140 runs
ALL_TARGETS_SECONDS = 51

TARGETS_NOTE = """\
targets
  A target is any directory holding a score matrix: --data-dir defaults to data/ and
  then to partial/out, where
  partial/assemble.py writes the ones you docked yourself. --target all runs every
  target found. The evaluation set is bclxl, keap1, mcl1, mdm2, inha, tp53, bcl6,
  mk14, esr1, hs90a, bace1, kras, brd4 and ywhas, by ascending ensemble size M.
"""

EPILOG = TARGETS_NOTE

ALL_HEADERS = ("target", "N", "M", "k", "D/N", "recall", "rho", "tau", "depth",
               "psi>=c")
ALL_FORMAT = "%-7s  %7s  %4s  %4s  %6s  %7s  %7s  %7s  %6s  %7s"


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
    """A `None` row reprints the header's rule."""
    body = [r for r in rows if r is not None]
    widths = [max(len(str(headers[i])), *(len(str(r[i])) for r in body)) if body
              else len(str(headers[i])) for i in range(len(headers))]
    rule = "  ".join("-" * w for w in widths).rstrip()
    def line(cells):
        out = []
        for cell, width, how in zip(cells, widths, align):
            out.append(str(cell).ljust(width) if how == "l" else str(cell).rjust(width))
        return "  ".join(out).rstrip()
    print(line(headers))
    print(rule)
    for row in rows:
        print(rule if row is None else line(row))


class _HelpFormatter(argparse.ArgumentDefaultsHelpFormatter,
                     argparse.RawDescriptionHelpFormatter):
    """Appends each default to the help text; `--seeds` already states its own."""

    def _get_help_string(self, action):
        if "--seeds" in action.option_strings:
            return action.help
        return super()._get_help_string(action)


def build_parser():
    parser = argparse.ArgumentParser(
        description="Run Stage-Dock on one target, or on all 14 with --target all.",
        epilog=EPILOG.strip(),
        formatter_class=_HelpFormatter)
    parser.add_argument("--target", default="esr1",
                        help="target name under --data-dir, a path to a score matrix, "
                             "or 'all' for every target found (about %d s for all 14)"
                             % ALL_TARGETS_SECONDS)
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
    parser.add_argument("--m", type=float, default=None,
                        help="floor multiplier: pruning stops at max(k, ceil(m*k)). "
                             "Defaults to 2 with the Adaptive Cap Strategy and to 1 "
                             "without it, since the 2k floor is what makes the "
                             "stability test informative. Pass --m 2 together with "
                             "--no-adaptive-cap to hold the floor and remove only "
                             "the stopping rule")
    parser.add_argument("--B", type=int, default=6,
                        help="bootstrap resamples per stability test")
    parser.add_argument("--seeds", type=parse_seeds, default="0-9",
                        help="inclusive range, comma-separated list, or a mix "
                             "(default: 0-9, the ten seeds of the protocol)")
    parser.add_argument("--no-one-more-view", dest="one_more_view",
                        action="store_false",
                        help="disable the One-more View Strategy "
                             "(one_more_view=%(default)s without it)")
    parser.add_argument("--no-adaptive-cap", dest="adaptive_cap",
                        action="store_false",
                        help="disable the Adaptive Cap Strategy, so the depth grows "
                             "to M (adaptive_cap=%(default)s without it)")
    parser.add_argument("--output", default=None,
                        help="write one CSV row per target and seed to this path")
    return parser


def run_target(task, name, seeds, args):
    rows = []
    m = survivor_multiplier(args.m, args.adaptive_cap)
    for seed in seeds:
        result = stage_dock(task, seed=seed, c=args.c, eta=args.eta, m=m,
                            B=args.B, one_more_view=args.one_more_view,
                            adaptive_cap=args.adaptive_cap)
        metrics = evaluate(task, result.est, result.selected)
        rows.append(dict(
            target=name, N=task.N, M=task.M, k=task.k, x=args.x,
            c=args.c, eta=args.eta, m=m, B=args.B,
            one_more_view=args.one_more_view, adaptive_cap=args.adaptive_cap,
            seed=int(seed), dockings=result.dockings,
            dockings_per_ligand=result.dockings_per_ligand, depth=result.depth,
            rounds=result.rounds, n_survivors=result.n_survivors,
            stop_reason=result.stop_reason, **metrics))
    return rows


def print_settings(args, seeds):
    print("x = %.3g %%   c = %.3g   eta = %.3g   m = %.3g   B = %d   OVS = %s   "
          "ACS = %s   seeds = %d"
          % (args.x, args.c, args.eta,
             survivor_multiplier(args.m, args.adaptive_cap), args.B,
             "on" if args.one_more_view else "off",
             "on" if args.adaptive_cap else "off", len(seeds)))


def run_one_target(name, path, seeds, args):
    task = load_task(path, x=args.x, k_min=args.k_min)
    print("Stage-Dock on %s   N = %s   M = %d   k = %d"
          % (name, format(task.N, ","), task.M, task.k))
    print_settings(args, seeds)
    print("one target; --target all runs every included target and prints their "
          "macro average")
    print("(all 14 targets take about %d s with the ten default seeds)."
          % ALL_TARGETS_SECONDS)
    print()

    frame = pd.DataFrame(run_target(task, name, seeds, args), columns=COLUMNS)
    headers = ["seed", "dockings", "D/N", "depth", "rounds", "survivors",
               "stop reason", "recall", "rho", "tau"]
    align = "rrrrrrlrrr"
    table = [[int(r.seed), int(r.dockings), "%.3f" % r.dockings_per_ligand,
              int(r.depth), int(r.rounds), int(r.n_survivors), r.stop_reason,
              "%.4f" % r.recall, "%.4f" % r.spearman_rho, "%.4f" % r.kendall_tau]
             for r in frame.itertuples()]
    fired = int((frame["stop_reason"] == STOP_STABILITY).sum())
    table.append(None)
    table.append(["mean", "%.1f" % frame["dockings"].mean(),
                  "%.3f" % frame["dockings_per_ligand"].mean(),
                  "%.1f" % frame["depth"].mean(),
                  "%.1f" % frame["rounds"].mean(),
                  "%.1f" % frame["n_survivors"].mean(),
                  "psi>=c in %d/%d" % (fired, len(frame)),
                  "%.4f" % frame["recall"].mean(),
                  "%.4f" % frame["spearman_rho"].mean(),
                  "%.4f" % frame["kendall_tau"].mean()])
    print_table(headers, table, align)
    print()
    print("dockings/ligand = %.3f   recall = %.4f   rho = %.4f   tau = %.4f   "
          "(mean over %d %s)"
          % (frame["dockings_per_ligand"].mean(), frame["recall"].mean(),
             frame["spearman_rho"].mean(), frame["kendall_tau"].mean(), len(frame),
             "seed" if len(frame) == 1 else "seeds"))
    print("full ensemble docking of this target costs %d dockings/ligand" % task.M)
    return frame


def run_all_targets(targets, seeds, args):
    print("Stage-Dock on all %d included targets" % len(targets))
    print_settings(args, seeds)
    print("%d targets x %d %s = %d runs; a row is printed as each target finishes."
          % (len(targets), len(seeds), "seed" if len(seeds) == 1 else "seeds",
             len(targets) * len(seeds)))
    print("All 14 targets with the ten default seeds take about %d s on one "
          "CPU core." % ALL_TARGETS_SECONDS)
    print()
    header = (ALL_FORMAT % ALL_HEADERS).rstrip()
    rule = "-" * len(header)
    print(header)
    print(rule)

    rows, per_target = [], []
    for name, path in targets:
        task = load_task(path, x=args.x, k_min=args.k_min)
        part = pd.DataFrame(run_target(task, name, seeds, args), columns=COLUMNS)
        rows.append(part)
        means = part[["dockings_per_ligand", "recall", "spearman_rho",
                      "kendall_tau", "depth"]].mean()
        fired = int((part["stop_reason"] == STOP_STABILITY).sum())
        per_target.append(dict(target=name, N=task.N, M=task.M, k=task.k,
                               fired=fired, runs=len(part), **means))
        print((ALL_FORMAT % (
            name, format(task.N, ","), task.M, task.k,
            "%.2f" % means["dockings_per_ligand"], "%.4f" % means["recall"],
            "%.4f" % means["spearman_rho"], "%.4f" % means["kendall_tau"],
            "%.1f" % means["depth"], "%d/%d" % (fired, len(part)))).rstrip(),
            flush=True)

    frame = pd.concat(rows, ignore_index=True)
    macro = pd.DataFrame(per_target)
    # unweighted mean of the per-target means, as in the reported tables
    dn = float(macro["dockings_per_ligand"].mean())
    recall = float(macro["recall"].mean())
    rho = float(macro["spearman_rho"].mean())
    tau = float(macro["kendall_tau"].mean())
    print(rule)
    print((ALL_FORMAT % (
        "macro", "", "", "", "%.2f" % dn, "%.4f" % recall, "%.4f" % rho,
        "%.4f" % tau, "",
        "%d/%d" % (int(macro["fired"].sum()), int(macro["runs"].sum())))).rstrip())
    print()
    print("macro average over the %d included targets: %.2f dockings/ligand, "
          "recall %.4f," % (len(macro), dn, recall))
    print("rho %.4f, tau %.4f -- the unweighted mean of the %d per-target means, "
          "%d %s each." % (rho, tau, len(macro), len(seeds),
                           "seed" if len(seeds) == 1 else "seeds"))
    print("%s ligands and %s structures in total; a full ensemble docking campaign"
          % (format(int(macro["N"].sum()), ","), format(int(macro["M"].sum()), ",")))
    print("costs %.2f dockings/ligand as a macro average over the %d targets."
          % (macro["M"].mean(), len(macro)))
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

    if len(targets) == 1:
        frame = run_one_target(targets[0][0], targets[0][1], seeds, args)
    else:
        frame = run_all_targets(targets, seeds, args)

    if args.output:
        directory = os.path.dirname(os.path.abspath(args.output))
        if directory:
            os.makedirs(directory, exist_ok=True)
        frame.to_csv(args.output, index=False)
        print("wrote %d rows to %s" % (len(frame), args.output))
    return 0


if __name__ == "__main__":
    sys.exit(main())
