#!/usr/bin/env python3
"""Leave-one-target-out calibration of the rank-stability threshold c."""
from __future__ import annotations

import argparse
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, os.path.join(ROOT, "scripts"))

import pandas as pd

# grid and default operating point imported, not copied, so the two cannot drift apart
from run_threshold_sweep import C_DEFAULT, C_VALUES
from stagedock import STOP_STABILITY, evaluate, load_task, stage_dock
from stagedock.data import MATRIX_FILENAMES, STRUCTURES_FILENAME

#: Recall margin of the selection rule, fixed before any run of this analysis: a
#: threshold qualifies when its training macro recall is within this much of the best.
MARGIN = 0.005

ALL_TARGETS = "all"

RAW_COLUMNS = ["target", "N", "M", "k", "x", "c", "eta", "m", "B",
               "one_more_view", "adaptive_cap", "seed", "dockings",
               "dockings_per_ligand", "depth", "rounds", "n_survivors",
               "stop_reason", "stability_stop", "recall"]

AGG_COLUMNS = ["target", "N", "M", "k", "n_seeds", "selected_c",
               "recall_selected", "dn_selected", "recall_c094", "dn_c094",
               "recall_delta", "dn_delta"]

#: Columns averaged over the seeds of one (target, threshold) pair.
MEAN_COLUMNS = ["dockings_per_ligand", "recall", "depth", "stability_stop"]

TARGETS_NOTE = """\
targets
  A target is any directory holding a score matrix: --data-dir defaults to data/ and
  then to partial/out, where
  partial/assemble.py writes the matrices you docked yourself. --targets takes a
  comma-separated list of names or paths, or 'all' for every target found.
"""

EPILOG = TARGETS_NOTE + """
reading the table
  selected_c is the threshold chosen on the other targets by the rule
  c_hat = min { c in grid : R(c) >= R* - margin }, R(c) being the macro mean recall
  over the training targets and R* its best on the grid; observation cost grows with c,
  so the cheapest threshold within the margin wins. The *_selected columns are the
  held-out target at c_hat, the *_c094 columns the same target and seeds at the default
  c = 0.94, and the last row is the unweighted mean over the folds.

limits
  k = min(N, max(k_min, round(x * N / 100))), so the k_min floor binds only where
  round(x * N / 100) falls below it; the closing lines report which case the run at
  hand is. --out and --raw-out have no default."""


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


def parse_floats(text):
    values = [float(v) for v in str(text).replace(" ", "").split(",") if v]
    if not values:
        raise argparse.ArgumentTypeError("no threshold given")
    return sorted(set(values))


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


def resolve_targets(text, data_dir):
    included = available_targets(data_dir)
    shown = os.path.basename(os.path.normpath(data_dir))
    if str(text).strip().lower() == ALL_TARGETS:
        if not included:
            raise FileNotFoundError(
                "--targets all found no target data under %r" % shown)
        return [(name, os.path.join(data_dir, name)) for name in included]
    pairs = []
    for name in [part.strip() for part in str(text).split(",") if part.strip()]:
        inside = os.path.join(data_dir, name)
        if os.path.exists(inside):
            pairs.append((name, inside))
            continue
        if os.path.exists(name):
            pairs.append((os.path.basename(os.path.normpath(name)), name))
            continue
        listed = ", ".join(included) if included else "none found"
        raise FileNotFoundError(
            "no data for target %r: looked for %r and for it as a path. Included "
            "targets: %s; '%s' runs every one of them."
            % (name, os.path.join(shown, name), listed, ALL_TARGETS))
    if not pairs:
        raise FileNotFoundError("--targets selected no target")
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


class _HelpFormatter(argparse.ArgumentDefaultsHelpFormatter,
                     argparse.RawDescriptionHelpFormatter):
    """Shows each option's default, keeps the epilog's line breaks, skips --seeds."""

    def _get_help_string(self, action):
        if "--seeds" in action.option_strings:
            return action.help
        return super()._get_help_string(action)


def build_parser():
    parser = argparse.ArgumentParser(
        description="Leave-one-target-out calibration of the stability threshold c on "
                    "the matrices supplied under --data-dir.",
        epilog=EPILOG.strip(),
        formatter_class=_HelpFormatter)
    parser.add_argument("--targets", default=ALL_TARGETS,
                        help="comma-separated target names or paths, or 'all'")
    parser.add_argument("--data-dir", default=None,
                        help="directory holding <target>/score_matrix.csv, relative "
                             "to the repository root unless absolute")
    parser.add_argument("--x", type=float, default=1.0,
                        help="top ratio x in percent")
    parser.add_argument("--k-min", type=int, default=20,
                        help="lower bound on the top-k size")
    parser.add_argument("--c-values", type=parse_floats,
                        default=",".join("%g" % v for v in C_VALUES),
                        help="comma-separated candidate grid; the default is the grid "
                             "of the repository's threshold sweep")
    parser.add_argument("--margin", type=float, default=MARGIN,
                        help="recall margin of the selection rule; another value is a "
                             "sensitivity probe, not the stated protocol")
    parser.add_argument("--eta", type=float, default=2.0,
                        help="pruning halving factor")
    parser.add_argument("--m", type=float, default=2.0,
                        help="floor multiplier: pruning stops at max(k, ceil(m*k))")
    parser.add_argument("--B", type=int, default=6,
                        help="bootstrap resamples per stability test")
    parser.add_argument("--seeds", type=parse_seeds, default="0-9",
                        help="seeds to average over, as a range or a list")
    parser.add_argument("--raw-out", default=None,
                        help="write one row per target, threshold and seed here; "
                             "omitted, nothing is written")
    parser.add_argument("--out", default=None,
                        help="write one row per held-out target plus the macro average "
                             "here; omitted, nothing is written")
    return parser


def run_grid(task, name, c_values, seeds, args):
    rows = []
    for c in c_values:
        for seed in seeds:
            result = stage_dock(task, seed=seed, c=c, eta=args.eta, m=args.m,
                                B=args.B, one_more_view=True, adaptive_cap=True)
            metrics = evaluate(task, result.est, result.selected)
            rows.append(dict(
                target=name, N=task.N, M=task.M, k=task.k, x=args.x,
                c=c, eta=args.eta, m=args.m, B=args.B,
                one_more_view=True, adaptive_cap=True, seed=int(seed),
                dockings=result.dockings,
                dockings_per_ligand=result.dockings_per_ligand,
                depth=result.depth, rounds=result.rounds,
                n_survivors=result.n_survivors, stop_reason=result.stop_reason,
                stability_stop=result.stop_reason == STOP_STABILITY, **metrics))
    return rows


def per_target_means(frame):
    return frame.groupby(["target", "c"], sort=False)[MEAN_COLUMNS].mean()


def training_recall(means, training, c_values):
    table = {}
    for c in c_values:
        values = [float(means.loc[(target, c), "recall"]) for target in training]
        table[c] = sum(values) / len(values)
    return table


def select_threshold(means, training, c_values, margin):
    """Returns (c_hat, best training recall, macro recall of every candidate): c_hat is
    the smallest threshold within `margin` of the best on the grid."""
    table = training_recall(means, training, c_values)
    best = max(table.values())
    for c in c_values:
        if table[c] >= best - margin:
            return c, best, table
    # unreachable: the maximising threshold always satisfies the bound
    raise RuntimeError("no threshold met the selection rule")


def build_aggregate(means, names, shapes, c_values, seeds, margin):
    """Returns (one row per held-out target plus a macro average, the chosen c)."""
    rows, picks = [], []
    for name in names:
        training = [t for t in names if t != name]
        c_hat, _, _ = select_threshold(means, training, c_values, margin)
        held = means.loc[(name, c_hat)]
        fixed = means.loc[(name, C_DEFAULT)]
        picks.append(c_hat)
        shape = shapes[name]
        rows.append(dict(
            target=name, N=shape[0], M=shape[1], k=shape[2], n_seeds=len(seeds),
            selected_c="%.2f" % c_hat,
            recall_selected="%.4f" % held["recall"],
            dn_selected="%.2f" % held["dockings_per_ligand"],
            recall_c094="%.4f" % fixed["recall"],
            dn_c094="%.2f" % fixed["dockings_per_ligand"],
            recall_delta="%+.4f" % (held["recall"] - fixed["recall"]),
            dn_delta="%+.2f" % (held["dockings_per_ligand"]
                                - fixed["dockings_per_ligand"])))
    frame = pd.DataFrame(rows, columns=AGG_COLUMNS)
    macro = dict(target="%d-target macro average" % len(names), N="", M="", k="",
                 n_seeds=len(seeds),
                 selected_c="%.4f (mean)" % (sum(picks) / len(picks)))
    for column, digits in (("recall", 4), ("dn", 2)):
        for suffix in ("selected", "c094"):
            key = "%s_%s" % (column, suffix)
            macro[key] = ("%." + str(digits) + "f") % frame[key].astype(float).mean()
    macro["recall_delta"] = "%+.4f" % frame["recall_delta"].astype(float).mean()
    macro["dn_delta"] = "%+.2f" % frame["dn_delta"].astype(float).mean()
    frame = pd.concat([frame, pd.DataFrame([macro], columns=AGG_COLUMNS)],
                      ignore_index=True)
    return frame, picks


def print_grid_context(means, names, c_values, seeds):
    headers = ["c", "D/N", "recall", "depth", "stability-stop rate"]
    rows = []
    for c in c_values:
        part = means.loc[[(target, c) for target in names]].mean()
        label = "%.2f (default)" % c if abs(c - C_DEFAULT) < 1e-12 else "%.2f" % c
        rows.append([label,
                     "%.2f" % part["dockings_per_ligand"],
                     "%.4f" % part["recall"],
                     "%.1f" % part["depth"],
                     "%3d %%" % int(round(100 * float(part["stability_stop"])))])
    print("candidate grid over all %d included targets, %d seeds each; context for the"
          % (len(names), len(seeds)))
    print("selection rule, which never uses the held-out target of a row below")
    print_table(headers, rows, "lrrrr")


def print_aggregate(frame):
    headers = ["held-out target", "N", "M", "k", "c_hat", "recall", "D/N",
               "recall @0.94", "D/N @0.94", "d recall", "d D/N"]
    rows = []
    for _, row in frame.iterrows():
        rows.append([row["target"], row["N"], row["M"], row["k"], row["selected_c"],
                     row["recall_selected"], row["dn_selected"],
                     row["recall_c094"], row["dn_c094"], row["recall_delta"],
                     row["dn_delta"]])
    print_table(headers, rows, "lrrrlrrrrrr")


def binds_k_min(N, k, x, k_min):
    """True when the k_min floor, rather than x, decides a target's top-k size: it
    binds exactly where round(x * N / 100) falls below k_min."""
    return k == k_min and k_min > int(round(x * N / 100.0))


def print_selection_counts(picks, c_values):
    counts = [(c, sum(1 for p in picks if abs(p - c) < 1e-12)) for c in c_values]
    shown = ", ".join("%.2f: %d" % (c, n) for c, n in counts if n)
    print("selected thresholds over the %d folds -- %s" % (len(picks), shown))


def resolve_path(root, path):
    """A relative output path is taken against the repository root, not the cwd."""
    return path if os.path.isabs(path) else os.path.join(root, path)


def write_frame(frame, path, label):
    directory = os.path.dirname(os.path.abspath(path))
    if directory:
        os.makedirs(directory, exist_ok=True)
    frame.to_csv(path, index=False)
    print("wrote %d %s rows to %s" % (len(frame), label, path))


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    data_dir = default_data_dir(ROOT) if args.data_dir is None \
        else (args.data_dir if os.path.isabs(args.data_dir)
              else os.path.join(ROOT, args.data_dir))
    # a mistyped target is a usage error: one line and exit status 2, not a traceback
    try:
        targets = resolve_targets(args.targets, data_dir)
    except FileNotFoundError as exc:
        parser.error(exc.args[0] if exc.args else str(exc))
    seeds = args.seeds if isinstance(args.seeds, list) else parse_seeds(args.seeds)
    c_values = args.c_values if isinstance(args.c_values, list) \
        else parse_floats(args.c_values)
    if not any(abs(c - C_DEFAULT) < 1e-12 for c in c_values):
        parser.error("the candidate grid must contain the default c = %g, which every "
                     "held-out row is compared against" % C_DEFAULT)
    if len(targets) < 3:
        parser.error("leave-one-target-out needs at least three targets; %d given"
                     % len(targets))

    print("Leave-one-target-out threshold calibration on %d targets" % len(targets))
    print("x = %.3g %%   k_min = %d   eta = %.3g   m = %.3g   B = %d   seeds = %d"
          % (args.x, args.k_min, args.eta, args.m, args.B, len(seeds)))
    print("candidate grid: %s" % ", ".join("%.2f" % c for c in c_values))
    print("rule: smallest c whose macro recall over the %d training targets is within "
          "%.3f of" % (len(targets) - 1, args.margin))
    print("the best on the grid; the held-out target is then evaluated at that c.")
    print("%d targets x %d thresholds x %d seeds = %d runs; a row is printed as each "
          "target finishes."
          % (len(targets), len(c_values), len(seeds),
             len(targets) * len(c_values) * len(seeds)))
    print()
    fmt = "%-7s  %5s  %4s  %4s  %6s  %7s"
    header = (fmt % ("target", "N", "M", "k", "D/N", "recall")).rstrip()
    print("per target, the c = %.2f row; --raw-out records every threshold and seed"
          % C_DEFAULT)
    print(header)
    print("-" * len(header))

    parts, shapes = [], {}
    for name, path in targets:
        task = load_task(path, x=args.x, k_min=args.k_min)
        shapes[name] = (task.N, task.M, task.k)
        part = pd.DataFrame(run_grid(task, name, c_values, seeds, args),
                            columns=RAW_COLUMNS)
        parts.append(part)
        shown = part[part["c"] == C_DEFAULT]
        print((fmt % (name, format(task.N, ","), task.M, task.k,
                      "%.2f" % shown["dockings_per_ligand"].mean(),
                      "%.4f" % shown["recall"].mean())).rstrip(), flush=True)

    raw = pd.concat(parts, ignore_index=True)
    means = per_target_means(raw)
    names = [name for name, _ in targets]
    print()
    print_grid_context(means, names, c_values, seeds)
    print()
    frame, picks = build_aggregate(means, names, shapes, c_values, seeds, args.margin)
    print_aggregate(frame)
    print()
    print_selection_counts(picks, c_values)
    deltas = frame["recall_delta"].astype(float)[:len(names)]
    print("held-out recall against the fixed default: %d of %d folds above, %d below, "
          "%d equal" % (int((deltas > 0).sum()), len(names), int((deltas < 0).sum()),
                        int((deltas == 0).sum())))
    print()
    ks = [s[2] for s in shapes.values()]
    bound = [name for name, s in shapes.items()
             if binds_k_min(s[0], s[2], args.x, args.k_min)]
    if not bound:
        ratio = "the nominal x = %.3g %% up to rounding" % args.x
    elif len(bound) == len(shapes):
        ratio = "k_min / N, not the nominal x = %.3g %%" % args.x
    else:
        ratio = ("k_min / N where the floor binds and the nominal x = %.3g %% up to "
                 "rounding on the rest" % args.x)
    print("%d targets, %s ligands and %s structures in all; k is %s and k_min = %d"
          % (len(shapes), format(sum(s[0] for s in shapes.values()), ","),
             format(sum(s[1] for s in shapes.values()), ","),
             "%d" % min(ks) if min(ks) == max(ks)
             else "%d to %d" % (min(ks), max(ks)), args.k_min))
    print("binds on %d of them, so the realised selection ratio k / N is %s."
          % (len(bound), ratio))
    print("These rows add to the tables in docs/RESULTS.md and do not re-derive them.")

    if args.raw_out is not None:
        write_frame(raw, resolve_path(ROOT, args.raw_out), "raw")
    if args.out is not None:
        write_frame(frame, resolve_path(ROOT, args.out), "aggregate")
    return 0


if __name__ == "__main__":
    sys.exit(main())
