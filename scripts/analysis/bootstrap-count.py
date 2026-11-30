#!/usr/bin/env python3
"""Sensitivity of Stage-Dock to the number of stability resamples B."""
from __future__ import annotations

import argparse
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "src"))

import numpy as np
import pandas as pd

import stagedock.core as core
from stagedock import STOP_STABILITY, evaluate, load_task, rank_stability, stage_dock
from stagedock.data import MATRIX_FILENAMES, STRUCTURES_FILENAME

#: B = 6 is the shipped default and is the reference row of the sweep.
B_VALUES = [4, 6, 10, 20, 50]

B_DEFAULT = 6

#: Seeds a generator of its own, independent of the stream a run draws from, so the psi
#: Monte-Carlo block perturbs no measured run.
PSI_DIAG_SEED = 987654321

COLUMNS = ["target", "N", "M", "k", "x", "c", "eta", "m", "B", "default_B",
           "one_more_view", "adaptive_cap", "seed", "dockings",
           "dockings_per_ligand", "depth", "rounds", "n_survivors",
           "stop_reason", "stability_stop", "recall", "stability_calls",
           "run_cpu_seconds", "stability_cpu_seconds", "run_wall_seconds",
           "psi_state_depth",
           "psi_state_alive", "psi_state_stop_reason", "psi_replicates",
           "psi_mc_mean", "psi_mc_sd", "psi_mc_stop_rate"]

AGGREGATE_COLUMNS = ["B", "default_B", "n_targets", "n_seeds", "n_runs",
                     "dockings_per_ligand", "recall", "depth", "rounds",
                     "n_survivors", "stability_stop_rate", "stability_calls",
                     "run_cpu_ms",
                     "stability_cpu_ms", "stability_cpu_share_pct",
                     "run_cpu_seconds_total", "stability_cpu_seconds_total",
                     "psi_states", "psi_replicates", "psi_mc_mean", "psi_mc_sd",
                     "psi_mc_stop_rate"]

ALL_TARGETS = "all"

#: 14 targets x 5 values x 10 seeds = 700 runs plus 70,000 diagnostic recomputations of
#: psi took 2 h 46 min 46 s on one core of a 32-core host with eight such jobs in
#: flight. The two parts scale differently, so the figure is not rescaled.
ALL_TARGETS_MINUTES = 167
MEASURED_TARGETS = 14
MEASURED_SEEDS = 10

TARGETS_NOTE = """\
targets
  A target is any directory holding a score matrix: --data-dir defaults to data/ and
  then to partial/out, where
  partial/assemble.py writes the matrices you docked yourself. --target all runs every
  target found and prints the per-target rows and their macro average.
"""

EPILOG = TARGETS_NOTE + """
caveats
  A run draws its permutation and then every resample from one default_rng(seed)
  stream, so a row at B other than 6 differs from the B = 6 row through the resample
  count and through the shifted stream at once; B = 6 is reported as the shipped
  default, not re-derived. Absolute CPU times depend on the machine, so the ratios
  across B are the stable quantity. docs/SUPPLEMENTARY.md has the psi Monte-Carlo
  protocol; --out and --aggregate-out have no default."""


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


def parse_ints(text):
    values = [int(v) for v in str(text).replace(" ", "").split(",") if v]
    if not values:
        raise argparse.ArgumentTypeError("no B given")
    if any(v < 1 for v in values):
        raise argparse.ArgumentTypeError("B must be at least 1")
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


class StabilityTimer:
    """Replaces stagedock.core.rank_stability for the duration of the block, to time it
    and, with `record`, to keep the observation states it was called on. Every argument
    is forwarded unchanged, so the generator is consumed as it would have been.
    """

    def __init__(self, record=False):
        self.record = record
        self.seconds = 0.0
        self.calls = 0
        self.states = []
        self._original = None

    def __enter__(self):
        self._original = core.rank_stability
        core.rank_stability = self
        return self

    def __exit__(self, *exc_info):
        core.rank_stability = self._original
        self._original = None
        return False

    def __call__(self, S, perm, alive, depth, k, B, rng, *args, **kwargs):
        # recorded before the timer starts, so bookkeeping is not charged to the test
        if self.record:
            self.states.append(dict(perm=perm, alive=np.array(alive, copy=True),
                                    depth=int(depth), k=int(k)))
        start = time.process_time()
        try:
            return self._original(S, perm, alive, depth, k, B, rng, *args, **kwargs)
        finally:
            self.seconds += time.process_time() - start
            self.calls += 1


def default_run(task, seed, args, record=False):
    with StabilityTimer(record=record) as timer:
        result = stage_dock(task, seed=seed, c=args.c, eta=args.eta, m=args.m,
                            B=B_DEFAULT, one_more_view=args.one_more_view,
                            adaptive_cap=True)
    return result, timer


def timing_is_neutral(task, seed, args):
    """True when a patched and an unpatched run agree on the selected set, the
    estimates and every counter, i.e. the measured times describe the real run."""
    plain = stage_dock(task, seed=seed, c=args.c, eta=args.eta, m=args.m,
                       B=B_DEFAULT, one_more_view=args.one_more_view,
                       adaptive_cap=True)
    patched, timer = default_run(task, seed, args, record=True)
    return bool(plain.dockings == patched.dockings
                and plain.depth == patched.depth
                and plain.rounds == patched.rounds
                and plain.n_survivors == patched.n_survivors
                and plain.stop_reason == patched.stop_reason
                and np.array_equal(np.sort(plain.selected), np.sort(patched.selected))
                and np.array_equal(plain.est, patched.est)
                and timer.calls == len(timer.states))


def final_state(task, seed, args):
    """The state a default run took its stopping decision at, or None when it ran no
    stability test at all."""
    result, timer = default_run(task, seed, args, record=True)
    if not timer.states:
        return None
    state = dict(timer.states[-1])
    state["seed"] = int(seed)
    state["stop_reason"] = result.stop_reason
    return state


def psi_monte_carlo(task, state, b_values, replicates, c):
    """Returns {B: (mean, sd, stop_rate)} over `replicates` recomputations of psi at
    the fixed state. stop_rate is the share reaching psi >= c, i.e. the noise of the
    decision at that one state, not carried through the rest of the run.
    """
    out = {}
    for B in b_values:
        values = np.empty(replicates)
        for r in range(replicates):
            rng = np.random.default_rng([PSI_DIAG_SEED, state["seed"], B, r])
            values[r] = rank_stability(task.S, state["perm"], state["alive"],
                                       state["depth"], state["k"], B, rng)
        sd = float(np.std(values, ddof=1)) if replicates > 1 else float("nan")
        out[B] = (float(values.mean()), sd, float((values >= c).mean()))
    return out


def run_grid(task, name, b_values, seeds, args):
    rows = []
    for B in b_values:
        for seed in seeds:
            with StabilityTimer() as timer:
                start_cpu = time.process_time()
                start_wall = time.perf_counter()
                result = stage_dock(task, seed=seed, c=args.c, eta=args.eta,
                                    m=args.m, B=B,
                                    one_more_view=args.one_more_view,
                                    adaptive_cap=True)
                run_cpu = time.process_time() - start_cpu
                run_wall = time.perf_counter() - start_wall
            metrics = evaluate(task, result.est, result.selected)
            rows.append(dict(
                target=name, N=task.N, M=task.M, k=task.k, x=args.x,
                c=args.c, eta=args.eta, m=args.m, B=int(B),
                default_B=int(B) == B_DEFAULT,
                one_more_view=args.one_more_view, adaptive_cap=True,
                seed=int(seed), dockings=result.dockings,
                dockings_per_ligand=result.dockings_per_ligand,
                depth=result.depth, rounds=result.rounds,
                n_survivors=result.n_survivors, stop_reason=result.stop_reason,
                stability_stop=result.stop_reason == STOP_STABILITY,
                stability_calls=timer.calls, run_cpu_seconds=run_cpu,
                stability_cpu_seconds=timer.seconds, run_wall_seconds=run_wall,
                psi_state_depth=np.nan, psi_state_alive=np.nan,
                psi_state_stop_reason="", psi_replicates=np.nan,
                psi_mc_mean=np.nan, psi_mc_sd=np.nan,
                psi_mc_stop_rate=np.nan, **metrics))
    return rows


def attach_psi(rows, task, psi_seeds, b_values, args):
    """Fills the psi columns of `rows` in place; returns the number of states used."""
    index = {(row["B"], row["seed"]): row for row in rows}
    used = 0
    for seed in psi_seeds:
        state = final_state(task, seed, args)
        if state is None:
            continue
        used += 1
        table = psi_monte_carlo(task, state, b_values, args.psi_replicates,
                                args.c)
        for B in b_values:
            row = index.get((int(B), int(seed)))
            if row is None:
                continue
            mean, sd, stop_rate = table[int(B)]
            row["psi_state_depth"] = state["depth"]
            row["psi_state_alive"] = int(len(state["alive"]))
            row["psi_state_stop_reason"] = state["stop_reason"]
            row["psi_replicates"] = int(args.psi_replicates)
            row["psi_mc_mean"] = mean
            row["psi_mc_sd"] = sd
            row["psi_mc_stop_rate"] = stop_rate
    return used


def aggregate(frame, b_values, macro):
    """One row per B; `macro` averages the per-target means instead of the runs, which
    is the shape of the reported tables."""
    columns = ["dockings_per_ligand", "recall", "depth", "rounds", "n_survivors",
               "stability_stop", "stability_calls", "run_cpu_seconds",
               "stability_cpu_seconds"]
    out = []
    for B in b_values:
        part = frame[frame["B"] == int(B)]
        means = part.groupby("target", sort=False)[columns].mean().mean() if macro \
            else part[columns].mean()
        psi = part.dropna(subset=["psi_mc_mean"])
        share = (100.0 * means["stability_cpu_seconds"] / means["run_cpu_seconds"]
                 if means["run_cpu_seconds"] > 0 else np.nan)
        out.append(dict(
            B=int(B), default_B=int(B) == B_DEFAULT,
            n_targets=int(part["target"].nunique()),
            n_seeds=int(part["seed"].nunique()), n_runs=int(len(part)),
            dockings_per_ligand=means["dockings_per_ligand"],
            recall=means["recall"], depth=means["depth"],
            rounds=means["rounds"], n_survivors=means["n_survivors"],
            stability_stop_rate=means["stability_stop"],
            stability_calls=means["stability_calls"],
            run_cpu_ms=1000.0 * means["run_cpu_seconds"],
            stability_cpu_ms=1000.0 * means["stability_cpu_seconds"],
            stability_cpu_share_pct=share,
            run_cpu_seconds_total=part["run_cpu_seconds"].sum(),
            stability_cpu_seconds_total=part["stability_cpu_seconds"].sum(),
            psi_states=int(len(psi)),
            psi_replicates=(int(psi["psi_replicates"].iloc[0]) if len(psi) else 0),
            psi_mc_mean=(psi["psi_mc_mean"].mean() if len(psi) else np.nan),
            psi_mc_sd=(psi["psi_mc_sd"].mean() if len(psi) else np.nan),
            psi_mc_stop_rate=(psi["psi_mc_stop_rate"].mean() if len(psi)
                              else np.nan)))
    return pd.DataFrame(out, columns=AGGREGATE_COLUMNS)


def print_sweep(frame, table):
    headers = ["B", "D/N", "recall", "depth", "stability-stop rate", "tests",
               "run CPU ms", "psi CPU ms", "psi CPU %", "psi mean", "psi sd",
               "psi>=c at state"]
    align = "lrrrlrrrrrrr"
    rows = []
    for _, row in table.iterrows():
        part = frame[frame["B"] == row["B"]]
        label = "%d (default)" % row["B"] if row["default_B"] else "%d" % row["B"]
        rows.append([label,
                     "%.2f" % row["dockings_per_ligand"],
                     "%.4f" % row["recall"],
                     "%.1f" % row["depth"],
                     "%3d %% (%d/%d)"
                     % (int(round(100 * float(row["stability_stop_rate"]))),
                        int(part["stability_stop"].sum()), len(part)),
                     "%.1f" % row["stability_calls"],
                     "%.1f" % row["run_cpu_ms"],
                     "%.1f" % row["stability_cpu_ms"],
                     "%.0f" % row["stability_cpu_share_pct"],
                     "%.4f" % row["psi_mc_mean"],
                     "%.4f" % row["psi_mc_sd"],
                     "%.3f" % row["psi_mc_stop_rate"]])
    print_table(headers, rows, align)


class _HelpFormatter(argparse.ArgumentDefaultsHelpFormatter,
                     argparse.RawDescriptionHelpFormatter):
    """Shows each option's default, keeps the epilog's line breaks, skips --seeds."""

    def _get_help_string(self, action):
        if "--seeds" in action.option_strings:
            return action.help
        return super()._get_help_string(action)


def build_parser():
    parser = argparse.ArgumentParser(
        description="Sweep the number of stability resamples B and measure the "
                    "Monte-Carlo variability of psi.",
        epilog=EPILOG.strip(),
        formatter_class=_HelpFormatter)
    parser.add_argument("--target", "--targets", dest="target", default="esr1",
                        help="target name under --data-dir, a path, or 'all'; %d "
                             "targets at %d seeds took about %d min on one core"
                             % (MEASURED_TARGETS, MEASURED_SEEDS,
                                ALL_TARGETS_MINUTES))
    parser.add_argument("--data-dir", default=None,
                        help="directory holding <target>/score_matrix.csv, relative "
                             "to the repository root unless absolute")
    parser.add_argument("--x", type=float, default=1.0,
                        help="top ratio x in percent")
    parser.add_argument("--k-min", type=int, default=20,
                        help="lower bound on the top-k size")
    parser.add_argument("--c", type=float, default=0.94,
                        help="rank-stability threshold")
    parser.add_argument("--eta", type=float, default=2.0,
                        help="pruning halving factor")
    parser.add_argument("--m", type=float, default=2.0,
                        help="floor multiplier: pruning stops at max(k, ceil(m*k))")
    parser.add_argument("--b-values", type=parse_ints,
                        default=",".join("%d" % v for v in B_VALUES),
                        help="comma-separated B grid")
    parser.add_argument("--seeds", type=parse_seeds, default="0-9",
                        help="seeds to average over, as a range or a list")
    parser.add_argument("--psi-seeds", type=parse_seeds, default="0-4",
                        help="seeds whose final state the psi block reuses; seeds "
                             "outside --seeds are skipped")
    parser.add_argument("--psi-replicates", type=int, default=200,
                        help="recomputations of psi per state and per B")
    parser.add_argument("--no-one-more-view", dest="one_more_view",
                        action="store_false",
                        help="disable the One-more View Strategy "
                             "(one_more_view=%(default)s)")
    parser.add_argument("--no-timing-check", dest="timing_check",
                        action="store_false",
                        help="skip the check that the timing wrapper leaves a run "
                             "unchanged")
    parser.add_argument("--out", "--output", dest="out", default=None,
                        help="write one CSV row per target, B and seed to this path")
    parser.add_argument("--aggregate-out", "--agg-out", dest="aggregate_out",
                        default=None,
                        help="write the per-B aggregate table to this path")
    return parser


def print_settings(args, seeds, psi_seeds):
    print("x = %.3g %%   c = %.3g   eta = %.3g   m = %.3g   OVS = %s   seeds = %d"
          % (args.x, args.c, args.eta, args.m,
             "on" if args.one_more_view else "off", len(seeds)))
    print("psi block: %d state%s per target x %d replicates per B, from a diagnostic "
          "generator" % (len(psi_seeds), "" if len(psi_seeds) == 1 else "s",
                         args.psi_replicates))


def print_stream_note():
    print("One default_rng(seed) stream draws the permutation and then every "
          "resample, so a")
    print("different B consumes it differently and every later draw moves with it: a "
          "row at")
    print("B != %d differs from the reference row through the resample count and "
          "through the" % B_DEFAULT)
    print("shifted random stream at once. B = %d is the shipped default and is "
          "reported as the" % B_DEFAULT)
    print("reference row, not re-derived.")


def run_target(name, path, b_values, seeds, psi_seeds, args):
    task = load_task(path, x=args.x, k_min=args.k_min)
    if args.timing_check and not timing_is_neutral(task, seeds[0], args):
        raise SystemExit("the timing wrapper changed the run on target %r; the "
                         "measured times cannot be trusted" % name)
    rows = run_grid(task, name, b_values, seeds, args)
    attach_psi(rows, task, psi_seeds, b_values, args)
    return task, rows


def run_one_target(name, path, b_values, seeds, psi_seeds, args):
    print("Resample-count sweep on %s" % name)
    task = load_task(path, x=args.x, k_min=args.k_min)
    print("N = %s   M = %d   k = %d   selection ratio k/N = %.2f %%"
          % (format(task.N, ","), task.M, task.k, 100.0 * task.k / task.N))
    print_settings(args, seeds, psi_seeds)
    print("one target; --target all runs every included target and averages the grid "
          "over them")
    print("(the %d benchmark targets over the full grid at %d seeds plus the psi block "
          "took" % (MEASURED_TARGETS, MEASURED_SEEDS))
    print("about %d min on one CPU core)." % ALL_TARGETS_MINUTES)
    print()
    print_stream_note()
    print()
    task, rows = run_target(name, path, b_values, seeds, psi_seeds, args)
    frame = pd.DataFrame(rows, columns=COLUMNS)
    table = aggregate(frame, b_values, macro=False)
    print_sweep(frame, table)
    print()
    print("Means are over %d %s. The stability-stop rate is the fraction of runs "
          "that stopped" % (len(seeds), "seed" if len(seeds) == 1 else "seeds"))
    print("because psi >= c; the remainder reached full depth d = M. 'tests' is the "
          "mean number")
    print("of stability tests per run, 'psi mean' and 'psi sd' the Monte-Carlo mean "
          "and standard")
    print("deviation of psi at the fixed state, not of the run's own psi.")
    return frame, table


def run_all_targets(targets, b_values, seeds, psi_seeds, args):
    reference = B_DEFAULT if B_DEFAULT in b_values else b_values[0]
    print("Resample-count sweep on all %d included targets" % len(targets))
    print_settings(args, seeds, psi_seeds)
    print("%d targets x %d %s x %d %s = %d runs; a row is printed as each target "
          "finishes."
          % (len(targets), len(b_values),
             "value" if len(b_values) == 1 else "values", len(seeds),
             "seed" if len(seeds) == 1 else "seeds",
             len(targets) * len(b_values) * len(seeds)))
    print("Reference cost: the %d benchmark targets over the full grid at %d seeds "
          "plus the psi block" % (MEASURED_TARGETS, MEASURED_SEEDS))
    print("took about %d min on one CPU core; the psi block does not scale with the "
          "seed count." % ALL_TARGETS_MINUTES)
    print()
    print_stream_note()
    print()
    fmt = "%-7s  %7s  %4s  %4s  %6s  %7s  %6s  %7s  %9s"
    header = (fmt % ("target", "N", "M", "k", "D/N", "recall", "depth", "psi>=c",
                     "psi CPU ms")).rstrip()
    print("per target, the B = %d row; --out records every B, target and seed"
          % reference)
    print(header)
    print("-" * len(header))

    rows = []
    for name, path in targets:
        task, part_rows = run_target(name, path, b_values, seeds, psi_seeds, args)
        part = pd.DataFrame(part_rows, columns=COLUMNS)
        rows.append(part)
        shown = part[part["B"] == reference]
        print((fmt % (name, format(task.N, ","), task.M, task.k,
                      "%.2f" % shown["dockings_per_ligand"].mean(),
                      "%.4f" % shown["recall"].mean(),
                      "%.1f" % shown["depth"].mean(),
                      "%d/%d" % (int(shown["stability_stop"].sum()), len(shown)),
                      "%.2f" % (1000.0
                                * shown["stability_cpu_seconds"].mean()))).rstrip(),
              flush=True)

    frame = pd.concat(rows, ignore_index=True)
    table = aggregate(frame, b_values, macro=True)
    print()
    print_sweep(frame, table)
    print()
    print("Every value is the unweighted mean of the %d per-target means, %d %s each, "
          "which is" % (len(targets), len(seeds),
                        "seed" if len(seeds) == 1 else "seeds"))
    print("the shape of the reported tables. The stability-stop rate is the fraction "
          "of runs")
    print("that stopped because psi >= c; the remainder reached full depth d = M. "
          "'tests' is the")
    print("mean number of stability tests per run. 'psi mean' and 'psi sd' are the "
          "Monte-Carlo")
    print("mean and standard deviation of psi at the fixed states of the psi block, "
          "averaged")
    print("over those states; they are not the spread of the runs' own psi.")
    return frame, table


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
    b_values = args.b_values if isinstance(args.b_values, list) \
        else parse_ints(args.b_values)
    requested = args.psi_seeds if isinstance(args.psi_seeds, list) \
        else parse_seeds(args.psi_seeds)
    # a state can only be attached to a row that exists, so the psi block is confined
    # to the seeds the sweep itself ran
    psi_seeds = [s for s in requested if s in set(seeds)]
    if args.psi_replicates < 1:
        raise SystemExit("--psi-replicates must be at least 1")
    if len(psi_seeds) < len(requested):
        print("note: %d of the %d --psi-seeds are outside --seeds and are skipped"
              % (len(requested) - len(psi_seeds), len(requested)))

    if len(targets) == 1:
        frame, table = run_one_target(targets[0][0], targets[0][1], b_values, seeds,
                                      psi_seeds, args)
    else:
        frame, table = run_all_targets(targets, b_values, seeds, psi_seeds, args)

    for path, payload, what in ((args.out, frame, "row"),
                                (args.aggregate_out, table, "aggregate row")):
        if not path:
            continue
        directory = os.path.dirname(os.path.abspath(path))
        if directory:
            os.makedirs(directory, exist_ok=True)
        payload.to_csv(path, index=False)
        print("wrote %d %s%s to %s"
              % (len(payload), what, "" if len(payload) == 1 else "s", path))
    return 0


if __name__ == "__main__":
    sys.exit(main())
