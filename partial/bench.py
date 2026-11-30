"""Measure the two cost constants behind the computation-time claim, on your GPU."""

import argparse
import os
import shutil
import statistics
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from dock import (UNIDOCK_HELP, resolve_unidock, stage, subset, target_order,
                  unidock_command)

# The intercept is only identifiable if small batches are included.
SIZES = (1, 2, 4, 8, 16, 32, 64, 128)


def time_call(unidock, target, receptor, ligand_files, work, timeout):
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work, exist_ok=True)
    started = time.time()
    try:
        subprocess.run(unidock_command(unidock, target, receptor, ligand_files, work),
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                       timeout=timeout)
    except subprocess.TimeoutExpired:
        return None
    except OSError as exc:
        raise SystemExit('Uni-Dock failed to start (%s).\n%s' % (exc, UNIDOCK_HELP))
    elapsed = time.time() - started
    produced = len([f for f in os.listdir(work) if f.endswith('_out.pdbqt')])
    shutil.rmtree(work, ignore_errors=True)
    return elapsed if produced == len(ligand_files) else None


def fit_line(points):
    n = len(points)
    mx = sum(x for x, _ in points) / n
    my = sum(y for _, y in points) / n
    sxx = sum((x - mx) ** 2 for x, _ in points)
    sxy = sum((x - mx) * (y - my) for x, y in points)
    slope = sxy / sxx if sxx else 0.0
    return my - slope * mx, slope


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog='One structure is docked against batches of growing size and a line is '
               'fitted through (batch size, seconds): the intercept is the fixed cost '
               'of a structure visit, the slope the cost of one docking in a batch, so '
               't = t_load * V + t_dock * D. Absolute seconds are hardware-specific; '
               'the ratio between them is what the argument needs.')
    parser.add_argument('--unidock', default='',
                        help='Uni-Dock executable; the default looks at $UNIDOCK, then '
                             'the PATH, then the active conda environment')
    parser.add_argument('--out', default=os.path.join(HERE, 'out'),
                        help='working directory (default: partial/out)')
    parser.add_argument('--target', default='',
                        help='target to time (default: the smallest ensemble)')
    parser.add_argument('--repeats', type=int, default=2,
                        help='calls per batch size, median taken (default: 2)')
    parser.add_argument('--timeout', type=int, default=1800,
                        help='seconds before one call is abandoned (default: 1800)')
    parser.add_argument('--dry-run', action='store_true',
                        help='print the plan and exit')
    args = parser.parse_args(argv)

    available = target_order()
    target = args.target or available[0]
    if target not in available:
        raise SystemExit('unknown target %s\navailable: %s'
                         % (target, ', '.join(available)))

    structures, ligands = subset(target)
    sizes = [n for n in SIZES if n <= len(ligands)]
    work = os.path.join(args.out, '_bench')
    staging = os.path.join(args.out, '_staged')

    print('cost-constant benchmark on %s, structure %s' % (target, structures[0]))
    print('batch sizes %s, %d repeat(s) each = %d calls, %s dockings in total'
          % (', '.join(str(n) for n in sizes), args.repeats,
             len(sizes) * args.repeats, format(sum(sizes) * args.repeats, ',')))

    if args.dry_run:
        command = unidock_command(
            args.unidock or 'unidock', target,
            os.path.join(staging, target, 'receptors', structures[0] + '.pdbqt'),
            [os.path.join(staging, target, 'ligands', l + '.pdbqt')
             for l in ligands[:2]], work)
        print('\na call looks like this (2 ligands shown):')
        print('  ' + ' '.join(command[:6]) + ' ... \\\n    ' + ' '.join(command[-22:]))
        return 0

    args.unidock = resolve_unidock(args.unidock)
    print('Uni-Dock: %s\n' % args.unidock)

    recdir, ligdir = stage(target, staging)
    receptor = os.path.join(recdir, structures[0] + '.pdbqt')

    points, rows = [], []
    for n in sizes:
        files = [os.path.join(ligdir, l + '.pdbqt') for l in ligands[:n]]
        timings = [t for t in (time_call(args.unidock, target, receptor, files, work,
                                         args.timeout)
                               for _ in range(args.repeats)) if t is not None]
        if not timings:
            print('  batch %4d: every call failed, skipped' % n, flush=True)
            continue
        seconds = statistics.median(timings)
        points.append((float(n), seconds))
        rows.append((n, seconds, seconds / n))
        print('  batch %4d: %7.2f s   %.4f s per docking' % (n, seconds, seconds / n),
              flush=True)

    shutil.rmtree(work, ignore_errors=True)
    shutil.rmtree(os.path.join(staging, target), ignore_errors=True)
    if len(points) < 2:
        raise SystemExit('not enough successful batch sizes to fit the model')

    t_load, t_dock = fit_line(points)
    print('\nfitted on %d batch size(s):' % len(points))
    print('  t_load = %.3f s per structure visit (fixed cost of one engine call)'
          % t_load)
    print('  t_dock = %.4f s per docking inside a batch' % t_dock)
    if t_dock > 0:
        print('  one structure load costs as much as %.0f docking(s)'
              % (t_load / t_dock))
    print('\n  t = t_load * V + t_dock * D')
    print('\nMeasured on this machine, on one GPU alongside whatever else it is running;'
          '\nthe reported times were measured on four cards, so absolute seconds are not'
          '\ncomparable. What carries over is that the fixed per-visit cost is large next'
          '\nto a single docking, which is why a schedule is judged on how many structure'
          '\nvisits it makes and not on its docking count alone.')

    os.makedirs(args.out, exist_ok=True)
    path = os.path.join(args.out, 'cost_constants.csv')
    with open(path, 'w', encoding='utf-8') as handle:
        handle.write('# target=%s structure=%s repeats=%d\n'
                     % (target, structures[0], args.repeats))
        handle.write('batch_size,seconds,seconds_per_docking\n')
        for n, seconds, per in rows:
            handle.write('%d,%.4f,%.6f\n' % (n, seconds, per))
        handle.write('# t_load=%.6f,t_dock=%.6f\n' % (t_load, t_dock))
    print('\nwrote %s' % path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
