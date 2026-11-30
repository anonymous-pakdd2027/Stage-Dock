"""Evaluate Stage-Dock and baselines on the included docking subset."""

import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, 'src'))

from dock import parse_targets, target_order

from baselines import run as run_baseline
from stagedock import evaluate, load_task, stage_dock

BUDGETS = (2, 3, 4, 5, 6)

# Budget-based allocation rules.
BUDGET_RULES = (('SR', 'sr'), ('SH', 'sh'), ('UGapE', 'ugape'),
                ('BatchRacing', 'batchracing'), ('LUCB', 'lucb-k'),
                ('RWS', 'rws'), ('rUCB', 'rucb'))

# Xie et al. and Amaro et al. take a fixed sub-ensemble size, not a per-ligand budget;
# with no distance matrix supplied they fall back to 1 - corr, which the label records
REDUCED_RULES = (('Xie et al.', 'stratified'), ('Amaro et al.', 'rcs-qr'))

METHODS = (
    (('Stage-Dock (c = 0.94)', None, {'c': 0.94}),) +
    tuple(('%s (b = %d)' % (label, b), alias, {'budget_per_ligand': float(b)})
          for label, alias in BUDGET_RULES for b in BUDGETS) +
    tuple(("%s (M' = %d, corr)" % (label, m), alias, {'n_structures': m})
          for label, alias in REDUCED_RULES for m in BUDGETS) +
    (('Hyperband 1-bracket', 'hb1', {}),
     ('Hyperband 2-bracket', 'hb2', {}),
     ('full ensemble', 'full', {}))
)

# Scale absolute batch sizes to the subset library size.
BATCH_FRACTIONS = {'lucb-k': ('batch', 0.25), 'rucb': ('batch_size', 5.0 / 6.0),
                   'rws': ('batch', 5.0 / 6.0)}

REFERENCE = 'Stage-Dock (c = 0.94)'
FULL = 'full ensemble'
C_GRID = (0.50, 0.65, 0.70, 0.75, 0.80, 0.85, 0.88, 0.90, 0.92, 0.93, 0.94,
          0.95, 0.96, 0.97, 0.98, 0.99)
DEFAULT_SEEDS = 30
SEED_SPACE = 1_000_000
METRICS = ('dn', 'recall', 'rho', 'tau')


def run_one(task, alias, params, seeds):
    if alias in BATCH_FRACTIONS and not set(params) & {'batch', 'batch_size'}:
        key, fraction = BATCH_FRACTIONS[alias]
        params = dict(params, **{key: max(1, int(round(fraction * task.N)))})
    rows = []
    for seed in seeds:
        if alias is None:
            result = stage_dock(task, seed=seed, **params)
        else:
            result = run_baseline(alias, task, seed=seed, **params)
        scores = evaluate(task, result.est, result.selected)
        rows.append((result.dockings_per_ligand, scores['recall'],
                     scores['spearman_rho'], scores['kendall_tau']))
    return dict(zip(METRICS,
                    (float(v) for v in np.asarray(rows, dtype=float).mean(axis=0))))


def macro(per_target):
    return {m: float(np.mean([row[m] for row in per_target.values()]))
            for m in METRICS}


def check_full_ensemble(per_target):
    """Check full-ensemble recall separately for every evaluated target."""
    return [target for target, row in per_target[FULL].items()
            if not np.isclose(row['recall'], 1.0, rtol=0.0, atol=1e-9)]


def print_ranking(table):
    """Rank the operating point against every baseline setting, metric by metric."""
    ref = table[REFERENCE]
    rivals = [name for name in table if name not in (REFERENCE, FULL)]
    print('\nOperating point against all %d baseline settings, no cost restriction'
          % len(rivals))
    print('%-8s %-28s %9s %9s %9s'
          % ('metric', 'best baseline', 'baseline', 'c = 0.94', 'margin'))
    for metric in ('recall', 'rho', 'tau'):
        best = max(rivals, key=lambda n: table[n][metric])
        print('%-8s %-28s %9.4f %9.4f %+9.4f'
              % (metric, best, table[best][metric], ref[metric],
                 ref[metric] - table[best][metric]))


def print_comparisons(table, frontier):
    """Report accuracy differences without filtering by performance."""
    ref = table[REFERENCE]
    rivals = [name for name in table if name not in (REFERENCE, FULL)]
    print('\nDifferences relative to Stage-Dock (c = 0.94): baseline minus Stage-Dock')
    print('%-28s %8s %9s %9s %9s' % ('method', 'delta D/N', 'recall', 'rho', 'tau'))
    for name in rivals:
        delta = [table[name][m] - ref[m] for m in METRICS]
        print('%-28s %+8.2f %+9.4f %+9.4f %+9.4f' % ((name,) + tuple(delta)))

    print('\nNearest Stage-Dock threshold by docking count (all baseline settings)')
    print('%-28s %8s %7s %8s %9s %9s %9s' %
          ('method', 'D/N', 'c', 'SD D/N', 'recall Δ', 'rho Δ', 'tau Δ'))
    print('Accuracy differences are Stage-Dock minus baseline; docking counts need not match exactly.')
    for name in rivals:
        row = table[name]
        point = min(frontier, key=lambda v: abs(v['dn'] - row['dn']))
        delta = [point[m] - row[m] for m in ('recall', 'rho', 'tau')]
        print('%-28s %8.2f %7.2f %8.2f %+9.4f %+9.4f %+9.4f' %
              ((name, row['dn'], point['c'], point['dn']) + tuple(delta)))


def parse_seeds(spec):
    if not spec.strip():
        drawn = np.random.default_rng().choice(SEED_SPACE, size=DEFAULT_SEEDS,
                                               replace=False)
        seeds = sorted(int(s) for s in drawn)
        return seeds, ('%d randomly generated seeds: %s'
                       % (DEFAULT_SEEDS, ', '.join(str(s) for s in seeds)))
    seeds = []
    for part in spec.split(','):
        part = part.strip()
        if '-' in part[1:]:
            lo, hi = part.split('-', 1)
            seeds.extend(range(int(lo), int(hi) + 1))
        elif part:
            seeds.append(int(part))
    if not seeds:
        raise argparse.ArgumentTypeError('no seed specified')
    return seeds, 'seeds %s (pinned)' % spec


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog='Reports the subset benchmark, not the full-benchmark table values.')
    parser.add_argument('--out', default=os.path.join(HERE, 'out'),
                        help='directory assemble.py wrote into (default: partial/out)')
    parser.add_argument('--targets', default='',
                        help='comma-separated target names, or a count; default is all')
    parser.add_argument('--seeds', default='',
                        help='seeds to run, as a range or list; the default draws %d at '
                             'random and prints them' % DEFAULT_SEEDS)
    parser.add_argument('--x', type=float, default=1.0,
                        help='top ratio in per cent (default: 1)')
    args = parser.parse_args(argv)

    seeds, seed_note = parse_seeds(args.seeds)
    wanted = parse_targets(args.targets, target_order())
    tasks = {}
    for target in wanted:
        path = os.path.join(args.out, target, 'score_matrix.csv.gz')
        if os.path.exists(path):
            tasks[target] = load_task(path, x=args.x)
    if not tasks:
        raise SystemExit('no assembled matrix under %s -- run partial/dock.py then '
                         'partial/assemble.py' % args.out)

    print('matrices docked on this machine: %d target(s), %s cells'
          % (len(tasks), format(sum(t.N * t.M for t in tasks.values()), ',')))
    missing = [t for t in wanted if t not in tasks]
    if missing:
        print('not yet docked, excluded: %s' % ', '.join(missing))
    print('x = %g %%' % args.x)
    print(seed_note)
    print()
    print('%-8s %7s %5s %5s' % ('target', 'ligands', 'M', 'k'))
    for target, task in tasks.items():
        print('%-8s %7d %5d %5d' % (target, task.N, task.M, task.k))

    per_target = {}
    for name, alias, params in METHODS:
        per_target[name] = {t: run_one(task, alias, params, seeds)
                            for t, task in tasks.items()}
    table = {name: macro(per_target[name]) for name, _, _ in METHODS}

    print('\n' + '=' * 78)
    print('Macro average over %d target(s)'
          % len(tasks))
    print('=' * 78)
    print('%-28s %8s %9s %9s %9s' % ('method', 'D/N', 'recall', 'rho', 'tau'))
    print('-' * 78)
    for name, _, _ in METHODS:
        row = table[name]
        print('%-28s %8.2f %9.4f %9.4f %9.4f%s'
              % (name, row['dn'], row['recall'], row['rho'], row['tau'],
                 ' *' if name == REFERENCE else ''))

    print_ranking(table)

    print('\nper-target, %s' % REFERENCE)
    print('-' * 78)
    for target in tasks:
        row = per_target[REFERENCE][target]
        print('  %-8s D/N %6.2f   recall %.4f   rho %.4f   tau %.4f'
              % (target, row['dn'], row['recall'], row['rho'], row['tau']))

    frontier = []
    for c in C_GRID:
        row = macro({t: run_one(task, None, {'c': c}, seeds)
                     for t, task in tasks.items()})
        row['c'] = c
        frontier.append(row)

    print('\nStability-threshold sweep (macro-averaged)')
    print('-' * 78)
    print('%-8s %8s %9s %9s %9s' % ('c', 'D/N', 'recall', 'rho', 'tau'))
    for row in frontier:
        print('%-8.2f %8.2f %9.4f %9.4f %9.4f'
              % (row['c'], row['dn'], row['recall'], row['rho'], row['tau']))

    print_comparisons(table, frontier)
    failures = check_full_ensemble(per_target)
    print('\nImplementation check: full-ensemble top-k recovery')
    if failures:
        print('[FAIL] Targets: %s' % ', '.join(failures))
    else:
        print('[PASS] All evaluated targets')
    print('Performance measurements are not pass/fail criteria.')
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
