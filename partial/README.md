# Subset Benchmark

To keep the distributed docking inputs manageable in size, the repository provides a subset of each of the 14 evaluation targets, with 32 structures and 300 ligands per target (134,400 ligand–structure pairs before quality control). The subset uses evenly spaced indices from the target input lists. `inputs/manifest.json` records the included counts and source-library sizes.

Dock the included receptor–ligand inputs, assemble the resulting scores, and run the comparison and sensitivity analyses to independently assess the accuracy–cost trends. The subset differs in ensemble and library size from the full benchmark in [RESULTS.md](../docs/RESULTS.md), so numerical agreement with the full-benchmark tables is not the evaluation objective.

## Included files

Per target under `inputs/<target>/`:

| File | Contents |
|---|---|
| `receptors.tar.gz` | 32 pocket-aligned receptor PDBQT files |
| `ligands.tar.gz` | 300 ligand PDBQT files |
| `ligands.csv` | Ligand identifiers, source identifiers and SMILES |
| `structures.txt` | Structure identifiers in matrix-column order |
| `box.json` | Common docking box for the target |

## Requirements

- Uni-Dock 1.1.2 and a CUDA GPU for `dock.py` and `bench.py`.
- Python dependencies in `../requirements.txt` for assembly and CPU evaluation.

The GPU scripts resolve Uni-Dock via `$UNIDOCK`, PATH or `$CONDA_PREFIX/bin`. Set `UNIDOCK` or use `--unidock` if needed.

```bash
export UNIDOCK=/path/to/unidock
```

## Generate matrices and evaluate

From the repository root:

```bash
python partial/dock.py --dry-run
python partial/dock.py
python partial/assemble.py
python partial/verify.py --seeds 0-29
```

`dock.py` is resumable and skips existing structure score files. To run one target:

```bash
python partial/dock.py --targets keap1
python partial/assemble.py --targets keap1
python partial/verify.py --targets keap1 --seeds 0-29
```

For each ligand–structure pair, `dock.py` extracts the docking score from the first `REMARK VINA RESULT` entry in the output PDBQT file, rather than averaging the nine reported poses.

Matrices are written to `partial/out/<target>/score_matrix.csv.gz`. See [data/README.md](../data/README.md) for the matrix schema and post-docking quality-control rule.

## Evaluation settings

`verify.py` reports macro-averaged docking counts and accuracy metrics for Stage-Dock (`c = 0.94`), the full ensemble and the included comparison methods. It also prints per-target results for Stage-Dock and a threshold sweep (`c = 0.50` to `0.99`). The budget-taking methods and reduced-ensemble sizes are swept over 2–6. The report includes all evaluated settings, including settings where a baseline performs better. Full-ensemble recovery is checked as an implementation invariant; performance comparisons are reported as measurements, not pass/fail requirements.

By default, 30 random seeds are generated and printed; pass `--seeds 0-29` or a comma-separated list for repeatable runs. At `x = 1%`, `k_min = 20` binds on this subset, so the nominal top ratio is not the actual selected fraction. LUCB, rUCB and RWS batch sizes are scaled to the subset size, using fractions 0.25, 5/6 and 5/6 of `N`, respectively.

The reduced-ensemble methods use `1 - corr` between full score columns rather than pocket RMSD because the pocket-RMSD matrices are not included. This is a retrospective comparison using a score-based surrogate; its selection cost is not included in `D/N`. The Xie et al. implementation also uses pilot scores without charging them as docking evaluations. These settings should be distinguished from prospective structure-only selection. Hyperband configurations are specified in [ALGORITHM.md](../docs/ALGORITHM.md#baseline-implementations).

## Batch-cost measurement

```bash
python partial/bench.py --dry-run
python partial/bench.py
```

`bench.py` measures docking time at multiple ligand batch sizes and fits a fixed per-structure-visit cost plus a per-docking cost. Results are written to `partial/out/cost_constants.csv`. This measurement includes fixed invocation costs and is hardware-dependent; it is not a reproduction of the reported four-GPU campaign times. The fixed-docking-count batch-splitting experiment is reported in [Table 12](../docs/RESULTS.md#batch-overhead).
