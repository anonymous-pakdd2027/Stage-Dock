"""Dock the included part of the dataset with Uni-Dock: one score file per structure."""

import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
import tarfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
INPUTS = os.path.join(HERE, 'inputs')

# Changing any of these changes what a score means, so they are constants, not flags.
NUM_MODES = 9
SEARCH_MODE = 'balance'
SCORING = 'vina'
DOCK_SEED = 42
BOX_PRECISION = 1

UNIDOCK_HELP = """\
Point at it in one of these ways:

  python partial/dock.py --unidock /path/to/unidock
  export UNIDOCK=/path/to/unidock && python partial/dock.py
  conda activate <the environment Uni-Dock is installed in>

To locate it:  conda run -n <env> which unidock
           or  ls ~/*conda*/envs/*/bin/unidock

Note on the version: `unidock --version` prints "v1.1.1" even for the 1.1.2 release,
whose version string was not bumped upstream. `conda list unidock` reports 1.1.2."""


def resolve_unidock(given=''):
    explicit = given or os.environ.get('UNIDOCK', '')
    if explicit:
        path = os.path.expanduser(explicit)
        found = path if os.path.isfile(path) else shutil.which(path)
        if found and os.access(found, os.X_OK):
            return found
        raise SystemExit('Uni-Dock not usable at %r.\n%s' % (explicit, UNIDOCK_HELP))
    found = shutil.which('unidock')
    if found:
        return found
    prefix = os.environ.get('CONDA_PREFIX', '')
    if prefix:
        candidate = os.path.join(prefix, 'bin', 'unidock')
        if os.access(candidate, os.X_OK):
            return candidate
    raise SystemExit('Uni-Dock not found.\n' + UNIDOCK_HELP)


def manifest():
    with open(os.path.join(INPUTS, 'manifest.json'), encoding='utf-8') as handle:
        return json.load(handle)


def target_order():
    info = manifest()['targets']
    return sorted(info, key=lambda t: info[t]['structures_in_full_ensemble'])


def load_box(target):
    with open(os.path.join(INPUTS, target, 'box.json'), encoding='utf-8') as handle:
        box = json.load(handle)
    cx, cy, cz = box['center']
    sx, sy, sz = (round(v, BOX_PRECISION) for v in box['size'])
    return cx, cy, cz, sx, sy, sz


def stage(target, staging):
    recdir = os.path.join(staging, target, 'receptors')
    ligdir = os.path.join(staging, target, 'ligands')
    for name, where in (('receptors', recdir), ('ligands', ligdir)):
        if os.path.isdir(where) and os.listdir(where):
            continue
        os.makedirs(where, exist_ok=True)
        with tarfile.open(os.path.join(INPUTS, target, name + '.tar.gz'), 'r:gz') as tf:
            tf.extractall(where)
    return recdir, ligdir


def subset(target):
    with open(os.path.join(INPUTS, target, 'structures.txt'), encoding='utf-8') as fh:
        structures = [line.strip() for line in fh if line.strip()]
    with open(os.path.join(INPUTS, target, 'ligands.csv'), encoding='utf-8') as fh:
        ligands = [row['ligand_id'] for row in csv.DictReader(fh)]
    return structures, ligands


def unidock_command(unidock, target, receptor, ligand_files, work):
    cx, cy, cz, sx, sy, sz = load_box(target)
    return (
        [unidock, '--receptor', receptor, '--gpu_batch'] + list(ligand_files) +
        ['--center_x', str(cx), '--center_y', str(cy), '--center_z', str(cz),
         '--size_x', str(sx), '--size_y', str(sy), '--size_z', str(sz),
         '--num_modes', str(NUM_MODES), '--search_mode', SEARCH_MODE,
         '--scoring', SCORING, '--dir', work, '--seed', str(DOCK_SEED)]
    )


def first_affinity(path):
    with open(path, errors='ignore') as handle:
        for line in handle:
            if line.startswith('REMARK VINA RESULT'):
                try:
                    return float(line.split()[3])
                except (IndexError, ValueError):
                    return None
    return None


def run_batch(unidock, target, receptor, ligand_files, work, timeout):
    if not ligand_files:
        return
    try:
        subprocess.run(unidock_command(unidock, target, receptor, ligand_files, work),
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                       timeout=timeout)
    except subprocess.TimeoutExpired:
        print('      batch of %d timed out' % len(ligand_files), flush=True)
    except OSError as exc:
        raise SystemExit('Uni-Dock failed to start (%s).\n%s' % (exc, UNIDOCK_HELP))

    # Uni-Dock can drop ligands out of a large GPU batch without failing, so a batch is
    # judged by which pose files appeared rather than by the exit status.
    def produced(path):
        stem = os.path.basename(path)[: -len('.pdbqt')]
        return os.path.exists(os.path.join(work, stem + '_out.pdbqt'))

    missed = [p for p in ligand_files if not produced(p)]
    if not missed:
        return
    if len(missed) < len(ligand_files):
        run_batch(unidock, target, receptor, missed, work, timeout)
    elif len(ligand_files) > 1:
        half = len(ligand_files) // 2
        run_batch(unidock, target, receptor, ligand_files[:half], work, timeout)
        run_batch(unidock, target, receptor, ligand_files[half:], work, timeout)


def dock_structure(unidock, target, code, ligands, recdir, ligdir, outdir, chunk,
                   timeout):
    receptor = os.path.join(recdir, code + '.pdbqt')
    work = os.path.join(outdir, '_poses', target, code)
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work, exist_ok=True)

    calls = 0
    started = time.time()
    for start in range(0, len(ligands), chunk):
        batch = [os.path.join(ligdir, l + '.pdbqt')
                 for l in ligands[start:start + chunk]]
        run_batch(unidock, target, receptor, batch, work, timeout)
        calls += 1
    elapsed = time.time() - started

    rows = []
    for ligand in ligands:
        pose = os.path.join(work, ligand + '_out.pdbqt')
        if not os.path.exists(pose):
            continue
        affinity = first_affinity(pose)
        if affinity is not None:
            rows.append((ligand, affinity))
    shutil.rmtree(work, ignore_errors=True)
    return rows, elapsed, calls


def parse_targets(spec, available):
    spec = (spec or '').strip()
    if not spec:
        return available
    if spec.isdigit():
        return available[: int(spec)]
    chosen = [t.strip() for t in spec.split(',') if t.strip()]
    unknown = [t for t in chosen if t not in available]
    if unknown:
        raise SystemExit('unknown target(s): %s\navailable: %s'
                         % (', '.join(unknown), ', '.join(available)))
    return chosen


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog='Uni-Dock and one CUDA GPU are needed here and in bench.py; everything '
               'else in this repository runs on CPU. A structure whose score file '
               'already exists is skipped, so an interrupted run continues.')
    parser.add_argument('--unidock', default='',
                        help='Uni-Dock executable; the default looks at $UNIDOCK, then '
                             'the PATH, then the active conda environment')
    parser.add_argument('--out', default=os.path.join(HERE, 'out'),
                        help='output directory (default: partial/out)')
    parser.add_argument('--targets', default='',
                        help='comma-separated target names, or a count; default is all')
    parser.add_argument('--ligands', type=int, default=0,
                        help='dock only the first N ligands of each target; 0 means all')
    parser.add_argument('--chunk', type=int, default=600,
                        help='ligands per Uni-Dock call (default: 600)')
    parser.add_argument('--timeout', type=int, default=7200,
                        help='seconds before one batch is abandoned (default: 7200)')
    parser.add_argument('--keep-staged', action='store_true',
                        help='keep the unpacked pdbqt files under out/_staged')
    parser.add_argument('--dry-run', action='store_true',
                        help='print the plan and one command line, then exit; works '
                             'without Uni-Dock installed')
    args = parser.parse_args(argv)

    available = target_order()
    targets = parse_targets(args.targets, available)
    info = manifest()['targets']
    staging = os.path.join(args.out, '_staged')
    timings = os.path.join(args.out, 'timings.csv')

    plan = []
    for target in targets:
        structures, ligands = subset(target)
        if args.ligands:
            ligands = ligands[: args.ligands]
        plan.append((target, structures, ligands))

    print('partial-dataset docking: %d target(s), %s dockings in total'
          % (len(targets), format(sum(len(s) * len(l) for _, s, l in plan), ',')))
    print('engine: Uni-Dock, scoring %s, search mode %s, %d poses, seed %d'
          % (SCORING, SEARCH_MODE, NUM_MODES, DOCK_SEED))
    print()
    print('%-8s %6s %8s %10s   %s'
          % ('target', 'M', 'ligands', 'dockings', 'ligand source'))
    for target, structures, ligands in plan:
        print('%-8s %6d %8d %10s   %s'
              % (target, len(structures), len(ligands),
                 format(len(structures) * len(ligands), ','),
                 info[target]['ligand_source']))

    if args.dry_run:
        target, structures, ligands = plan[0]
        command = unidock_command(
            args.unidock or 'unidock', target,
            os.path.join(staging, target, 'receptors', structures[0] + '.pdbqt'),
            [os.path.join(staging, target, 'ligands', l + '.pdbqt')
             for l in ligands[:3]],
            os.path.join(args.out, '_poses', target, 'DRYRUN'))
        print('\none call per chunk of %d ligands looks like this (3 ligands shown):\n'
              % args.chunk)
        print('  ' + ' '.join(command[:6]) + ' ... \\\n    ' + ' '.join(command[-22:]))
        todo = sum(1 for t, s, _ in plan for c in s
                   if not os.path.exists(os.path.join(args.out, t, 'scores',
                                                      c + '.csv')))
        print('\n%d structure(s) still to dock' % todo)
        return 0

    args.unidock = resolve_unidock(args.unidock)
    print('\nUni-Dock: %s\n' % args.unidock)

    if not os.path.exists(timings):
        os.makedirs(args.out, exist_ok=True)
        with open(timings, 'w', newline='', encoding='utf-8') as handle:
            csv.writer(handle).writerow(
                ['target', 'structure', 'n_ligands', 'seconds', 'n_calls'])

    for target, structures, ligands in plan:
        scoredir = os.path.join(args.out, target, 'scores')
        os.makedirs(scoredir, exist_ok=True)
        if all(os.path.exists(os.path.join(scoredir, c + '.csv')) for c in structures):
            print('%-8s all %d structures already done' % (target, len(structures)))
            continue
        recdir, ligdir = stage(target, staging)
        for index, code in enumerate(structures, 1):
            path = os.path.join(scoredir, code + '.csv')
            if os.path.exists(path):
                continue
            rows, elapsed, calls = dock_structure(
                args.unidock, target, code, ligands, recdir, ligdir, args.out,
                args.chunk, args.timeout)
            with open(path, 'w', newline='', encoding='utf-8') as handle:
                writer = csv.writer(handle)
                writer.writerow(['ligand_id', 'score'])
                writer.writerows(rows)
            with open(timings, 'a', newline='', encoding='utf-8') as handle:
                csv.writer(handle).writerow(
                    [target, code, len(rows), round(elapsed, 3), calls])
            print('%-8s [%2d/%d] %s  %d/%d ligands in %.1f s'
                  % (target, index, len(structures), code, len(rows), len(ligands),
                     elapsed), flush=True)
        if not args.keep_staged:
            shutil.rmtree(os.path.join(staging, target), ignore_errors=True)

    shutil.rmtree(os.path.join(args.out, '_poses'), ignore_errors=True)
    if not args.keep_staged:
        shutil.rmtree(staging, ignore_errors=True)
    print('\nnext: python partial/assemble.py')
    return 0


if __name__ == '__main__':
    sys.exit(main())
