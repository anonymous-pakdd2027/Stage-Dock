"""Assemble the score files dock.py wrote into one score matrix per target."""

import argparse
import glob
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from dock import parse_targets, subset, target_order

# the loader's QC window: a cell outside it is a failed docking, not a weak binder,
# and its ligand loses the whole row
SCORE_MIN, SCORE_MAX = -20.0, 0.0


def assemble_target(target, outdir):
    files = sorted(glob.glob(os.path.join(outdir, target, 'scores', '*.csv')))
    if not files:
        return None

    order, _ = subset(target)
    columns = {}
    for path in files:
        code = os.path.basename(path)[: -len('.csv')]
        columns[code] = pd.read_csv(path).set_index('ligand_id')['score']

    unexpected = sorted(set(columns) - set(order))
    if unexpected:
        raise SystemExit('%s: score files for structures outside the subset: %s'
                         % (target, ', '.join(unexpected)))

    present = [c for c in order if c in columns]
    matrix = pd.DataFrame({c: columns[c] for c in present})
    matrix.index.name = 'ligand_id'

    before = len(matrix)
    matrix = matrix.mask((matrix < SCORE_MIN) | (matrix > SCORE_MAX)).dropna()
    if matrix.empty:
        raise SystemExit('%s: no ligand has a complete row inside [%g, %g]'
                         % (target, SCORE_MIN, SCORE_MAX))
    matrix = matrix.round(3)

    where = os.path.join(outdir, target)
    matrix.to_csv(os.path.join(where, 'score_matrix.csv.gz'), compression='gzip')
    with open(os.path.join(where, 'structures.txt'), 'w', encoding='utf-8') as handle:
        handle.write('\n'.join(present) + '\n')

    return {'target': target, 'N': matrix.shape[0], 'M': matrix.shape[1],
            'dropped': before - len(matrix), 'docked': len(present),
            'planned': len(order),
            'lo': float(matrix.to_numpy().min()), 'hi': float(matrix.to_numpy().max())}


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog='A ligand is kept only if it has a score against every structure that '
               'was docked, which is what keeps a matrix rectangular.')
    parser.add_argument('--out', default=os.path.join(HERE, 'out'),
                        help='directory dock.py wrote into (default: partial/out)')
    parser.add_argument('--targets', default='',
                        help='comma-separated target names, or a count; default is all')
    args = parser.parse_args(argv)

    targets = parse_targets(args.targets, target_order())
    summaries = [s for s in (assemble_target(t, args.out) for t in targets) if s]
    if not summaries:
        raise SystemExit('no score files under %s -- run partial/dock.py first'
                         % args.out)

    print('%-8s %7s %5s %9s   %s'
          % ('target', 'ligands', 'M', 'cells', 'score range'))
    cells = 0
    for row in summaries:
        cells += row['N'] * row['M']
        note = ''
        if row['docked'] < row['planned']:
            note = '  (%d of %d structures docked)' % (row['docked'], row['planned'])
        if row['dropped']:
            note += '  -%d ligand(s) incomplete' % row['dropped']
        print('%-8s %7d %5d %9s   %.3f .. %.3f%s'
              % (row['target'], row['N'], row['M'],
                 format(row['N'] * row['M'], ','), row['lo'], row['hi'], note))

    print('\n%d target(s), %s cells, all docked on this machine'
          % (len(summaries), format(cells, ',')))
    missing = [t for t in targets if t not in {s['target'] for s in summaries}]
    if missing:
        print('not yet docked: %s' % ', '.join(missing))
    print('next: python partial/verify.py')
    return 0


if __name__ == '__main__':
    sys.exit(main())
