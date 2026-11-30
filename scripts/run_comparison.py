#!/usr/bin/env python3
"""Stage-Dock against every baseline of Table 1, on one target or on all of them."""

from __future__ import annotations

import argparse
import os
import sys
import textwrap

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))

from baselines import BASELINES, resolve                      # noqa: E402
from stagedock.core import stage_dock                         # noqa: E402
from stagedock.data import (MATRIX_FILENAMES, STRUCTURES_FILENAME,  # noqa: E402
                            load_task)
from stagedock.metrics import evaluate                        # noqa: E402

# not in baselines.BASELINES; this script adds them to the comparison
STAGE_DOCK = {
    "Stage-Dock (c = 0.94)": (stage_dock, {"c": 0.94}),
    "Stage-Dock (c = 0.95)": (stage_dock, {"c": 0.95}),
}

METHODS = {**BASELINES, **STAGE_DOCK}

# ascending reported dockings/ligand; the printed table sorts by what was measured
TABLE4 = (
    "Full ensemble (baseline)",
    "Hyperband (1 bracket)",
    "UGapE (z = 4, b = 8)",
    "SH (b = 8)",
    "Stage-Dock (c = 0.94)",
    "BatchRacing (z = 4, g = 2, b = 8)",
    "LUCB (b = 8)",
    "SR (b = 8)",
    "Stage-Dock (c = 0.95)",
    "RWS (b = 8)",
    "rUCB (b = 8)",
    "Xie et al. (M' = 8)",
    "Amaro et al. (M' = 8)",
    "Hyperband (2 brackets)",
)

REFERENCE_METHOD = "Stage-Dock (c = 0.94)"

STAGE_DOCK_ALIASES = {
    "sd094": "Stage-Dock (c = 0.94)",
    "stage-dock-094": "Stage-Dock (c = 0.94)",
    "sd095": "Stage-Dock (c = 0.95)",
    "stage-dock-095": "Stage-Dock (c = 0.95)",
}

ALL_TARGETS = "all"

# measured on one CPU core for the whole selection; the cost is uneven, so it is
# never rescaled to a subset
FULL_RUNS, FULL_MINUTES = 14 * 14 * 10, 35

TARGETS_NOTE = """\
targets
  A target is any directory holding a score matrix: --data-dir defaults to data/ and
  then to partial/out, where
  partial/assemble.py writes the ones you docked yourself. --target all runs every
  target found. The evaluation set is bclxl, keap1, mcl1, mdm2, inha, tp53, bcl6,
  mk14, esr1, hs90a, bace1, kras, brd4 and ywhas, by ascending ensemble size M.
"""

EPILOG = "\n" + TARGETS_NOTE + """

columns
  Table 1's column order: dockings/ligand, recall, rho, tau. Values are means over
  --seeds, and with --target all the unweighted mean of the per-target means. The CSV
  is long-form, one row per target, method and seed.

timing
  Methods are evaluated on precomputed score matrices, so the runtime is CPU
  matrix-processing time, not GPU docking time; docs/RESULTS.md has the docking
  timings. Reduced-ensemble methods use a score-based distance surrogate unless
  supplied with structure distances.
"""


def parse_seeds(spec):
    seeds = []
    for part in str(spec).split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part.lstrip("-"):
            lo, hi = part.split("-", 1)
            lo, hi = int(lo), int(hi)
            if hi < lo:
                raise ValueError(f"empty seed range {part!r}")
            seeds.extend(range(lo, hi + 1))
        else:
            seeds.append(int(part))
    if not seeds:
        raise ValueError(f"no seeds in {spec!r}")
    return list(dict.fromkeys(seeds))


def parse_methods(spec):
    if spec is None or str(spec).strip().lower() in ("", "all", "table1"):
        return list(TABLE4)
    names = [p.strip() for p in str(spec).split(",") if p.strip()]
    extra = {label: label for label in STAGE_DOCK}
    extra.update(STAGE_DOCK_ALIASES)
    return list(dict.fromkeys(resolve(name, extra=extra) for name in names))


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


def run_method(label, task, target, seed):
    fn, params = METHODS[label]
    result = fn(task, seed=seed, **params)
    row = {"target": target, "method": label, "seed": int(seed),
           "N": task.N, "M": task.M, "k": task.k,
           "dockings": result.dockings,
           "dockings_per_ligand": result.dockings_per_ligand,
           "depth": result.depth, "rounds": result.rounds,
           "stop_reason": result.stop_reason, "n_survivors": result.n_survivors}
    row.update(evaluate(task, result.est, result.selected))
    return row


def format_table(frame, macro=False):
    """`macro` averages the per-target means instead of all rows at once."""
    cols = ["dockings_per_ligand", "recall", "spearman_rho", "kendall_tau"]
    if macro:
        per_target = frame.groupby(["method", "target"], sort=False)[cols].mean()
        means = per_target.groupby("method", sort=False).mean()
    else:
        means = frame.groupby("method", sort=False)[cols].mean()
    means = means.sort_values("dockings_per_ligand")
    width = max([len("method")] + [len(m) for m in means.index])
    head = (f"{'method':<{width}}  {'dockings/ligand':>15}  {'recall':>8}"
            f"  {'rho':>8}  {'tau':>8}")
    lines = [head, "-" * len(head)]
    for label, r in means.iterrows():
        lines.append(f"{label:<{width}}  {r.dockings_per_ligand:>15.2f}"
                     f"  {r.recall:>8.4f}  {r.spearman_rho:>8.4f}"
                     f"  {r.kendall_tau:>8.4f}")
    return "\n".join(lines)


def cost_sentence(runs):
    if runs == FULL_RUNS:
        return f"that is the full selection: about {FULL_MINUTES} min on one CPU core."
    return (f"for scale, the full selection -- every method, every target, ten "
            f"seeds, {FULL_RUNS:,} runs -- takes about {FULL_MINUTES} min on one CPU "
            f"core.")


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__.strip().splitlines()[0],
        epilog=textwrap.dedent(EPILOG).strip(),
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--target", default="esr1",
                        help="target name under --data-dir, a path to a score matrix, "
                             "or 'all' for every target found (about %d min for all "
                             % FULL_MINUTES +
                             "14 with every method) (default: esr1)")
    parser.add_argument("--data-dir", default=None,
                        help="directory holding <target>/score_matrix.csv, relative "
                             "to the repository root unless absolute (default: "
                             "data/ under the repository root)")
    parser.add_argument("--methods", default="all",
                        help="comma-separated method labels or short names: sr, sh, "
                             "hb1, hb2, lucb, ugape, batchracing, rws, rucb, xie, "
                             "amaro, ucb-e, full, sd094, sd095 (default: all, every "
                             "row of Table 1)")
    parser.add_argument("--seeds", default="0-9",
                        help="inclusive range, comma-separated list, or a mix "
                             "(default: 0-9, the ten seeds of the protocol)")
    parser.add_argument("--x", type=float, default=1.0,
                        help="top ratio x in percent (default: 1.0, the Table 1 "
                             "setting)")
    parser.add_argument("--k-min", type=int, default=20,
                        help="lower bound on k (default: 20)")
    parser.add_argument("--output", default=None,
                        help="CSV path for the long-form per-seed rows; an empty path "
                             "skips it (default: outputs/comparison_<target>.csv "
                             "under the repository root)")
    parser.add_argument("--no-output", dest="output", action="store_const",
                        const="",
                        help="do not write a CSV at all; --output '' is the same")
    args = parser.parse_args(argv)

    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    # a relative --data-dir is anchored on the repository root, as in the other scripts
    if args.data_dir is None:
        data_dir = default_data_dir(repo)
    elif os.path.isabs(args.data_dir):
        data_dir = args.data_dir
    else:
        data_dir = os.path.join(repo, args.data_dir)
    # a mistyped method or target is a usage error: one line and exit status 2
    try:
        methods = parse_methods(args.methods)
        seeds = parse_seeds(args.seeds)
        targets = resolve_targets(args.target, data_dir)
    except (KeyError, ValueError, FileNotFoundError) as exc:
        parser.error(exc.args[0] if exc.args else str(exc))
    label = targets[0][0] if len(targets) == 1 else ALL_TARGETS
    # anchored on the repository root, so nothing is written outside it
    if args.output is None:
        output = os.path.join(repo, "outputs", f"comparison_{label}.csv")
    elif str(args.output).strip() == "":
        output = None
    else:
        output = args.output

    runs = len(targets) * len(methods) * len(seeds)
    word = "seed" if len(seeds) == 1 else "seeds"
    methods_word = "method" if len(methods) == 1 else "methods"
    preloaded = None
    if len(targets) == 1:
        preloaded = load_task(targets[0][1], x=args.x, k_min=args.k_min)
        print(f"target {label}: N = {preloaded.N:,}  M = {preloaded.M}  "
              f"k = {preloaded.k} (x = {args.x} %)")
        print(f"{len(methods)} {methods_word} x {len(seeds)} {word} "
              f"as given = {runs} runs on one target")
    else:
        print(f"about to run {len(methods)} {methods_word} x {len(targets)} targets "
              f"x {len(seeds)} {word} = {runs:,} runs")
        print(textwrap.fill(cost_sentence(runs), width=88))
        print(textwrap.fill(
            "targets, in the dataset table's order: "
            + ", ".join(name for name, _ in targets),
            width=88, subsequent_indent="  "))
        print(textwrap.fill(
            "a per-target row is printed as each target finishes, then the macro "
            "average over all of them", width=88))
    print()

    reference = REFERENCE_METHOD if REFERENCE_METHOD in methods else methods[0]
    if len(targets) > 1:
        head = ("%-7s  %7s  %4s  %4s  %6s  %7s"
                % ("target", "N", "M", "k", "D/N", "recall"))
        print("per target, the %s row; the CSV records every method, target and seed"
              % reference)
        print(head)
        print("-" * len(head))

    rows = []
    for name, path in targets:
        task = preloaded if preloaded is not None \
            else load_task(path, x=args.x, k_min=args.k_min)
        target_rows = []
        for method in methods:
            for seed in seeds:
                target_rows.append(run_method(method, task, name, seed))
            if len(targets) == 1:
                last = target_rows[-len(seeds):]
                print(f"  {method:<34} "
                      f"{np.mean([r['dockings_per_ligand'] for r in last]):7.2f} "
                      f"dockings/ligand   recall "
                      f"{np.mean([r['recall'] for r in last]):.4f}", flush=True)
        rows.extend(target_rows)
        if len(targets) > 1:
            shown = [r for r in target_rows if r["method"] == reference]
            print("%-7s  %7s  %4d  %4d  %6.2f  %7.4f"
                  % (name, format(task.N, ","), task.M, task.k,
                     np.mean([r["dockings_per_ligand"] for r in shown]),
                     np.mean([r["recall"] for r in shown])), flush=True)

    frame = pd.DataFrame(rows)
    frame.insert(1, "x", args.x)

    print("\n" + format_table(frame, macro=len(targets) > 1))
    if len(targets) > 1:
        print(f"\nmacro averages over {len(targets)} targets x {len(seeds)} {word} "
              f"each, which is Table 1's shape:\nthe unweighted mean of the "
              f"per-target means. Table 1 itself averages the same 14\ntargets over "
              f"20 runs each, 10 random seeds x 2 docking replicates, of which "
              f"this\nrepository ships the first. See --help.")
    else:
        print(f"\nmeans over {len(seeds)} {word} on one target; Table 1 is a macro "
              f"average over the 14\ntargets, which --target all is the mode for. "
              f"See --help.")
    print("No computation time is reported (--help explains).")

    if output is None:
        print("\nno CSV written")
        return 0
    parent = os.path.dirname(output)
    if parent:
        os.makedirs(parent, exist_ok=True)
    frame.to_csv(output, index=False)
    shown = os.path.relpath(output, repo)
    if shown.startswith(os.pardir):
        shown = output
    print(f"\nwrote {len(frame)} rows to {shown}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
