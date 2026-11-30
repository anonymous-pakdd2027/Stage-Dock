# Stage-Dock

This repository provides the implementation of **Stage-Dock: Stage-Adaptive Observation Allocation for Efficient Ensemble Docking**.

Stage-Dock identifies the top-`k` ligands of full ensemble docking using adaptive observation allocation. It combines four strategies:

- **LSS (Ligand-wise Selection Strategy):** keeps all protein structures eligible for per-ligand sampling without replacement and corrects structure-specific score offsets.
- **OVS (One-more View Strategy):** adds one observation per ligand before the first elimination.
- **APS (Aggressive Pruning Strategy):** halves the candidate set to reduce elimination rounds and repeated structure loading.
- **ACS (Adaptive Cap Strategy):** retains a pool of at least `2k` candidates when available, allowing further ranking refinement, and determines when to stop using resampled top-`k` stability or full observation depth, without a fixed docking budget.

<img width="1000" src="docs/assets/figure1-overview.png" alt="Stage-Dock overview: ensemble-preserving design and stage-adaptive observation allocation." />

## Documentation

- [Design rationale](docs/CHALLENGES.md): background, related work, the four challenges and their corresponding strategies.
- [Algorithm and implementation](docs/ALGORITHM.md): problem formulation, equations, pseudocode and baseline configurations.
- [Supplementary experimental results](docs/RESULTS.md): evaluation protocol, full tables, figures and analyses of accuracy, runtime, ensemble size, ablation and parameter sensitivity.
- [Supplementary analyses](docs/SUPPLEMENTARY.md): structure-offset drift, the resampling scheme and the number of resamples behind rank stability, and cross-target calibration of the threshold `c`.
- [Dataset](data/DATASET.md): sources, per-target provenance, selection, preprocessing and quality control.
- [Subset benchmark](partial/README.md): included docking inputs and independent evaluation instructions.

## License

Project code is released under the [MIT License](LICENSE). Ligands and receptor structures are sourced from [ZINC20](https://zinc20.docking.org/), [ChEMBL](https://www.ebi.ac.uk/chembl/), [DUD-E](https://dude.docking.org/), [LIT-PCBA](https://drugdesign.unistra.fr/LIT-PCBA/) and the [RCSB Protein Data Bank](https://www.rcsb.org/), subject to their respective terms. [Uni-Dock](https://github.com/dptech-corp/Uni-Dock) and [AutoDock Vina](https://vina.scripps.edu/) are external software.

## Installation

Python 3.9 or newer is required. Matrix-based evaluation runs on CPU. Generating docking matrices from the included inputs requires Uni-Dock 1.1.2 and a CUDA GPU.

```bash
pip install -r requirements.txt
```

For the optional pytest runner, install `requirements-dev.txt`.

## Datasets

The full evaluation comprises 14 targets, 121,754 ligands and 3,312 structures (21,850,965 ligand–structure pairs). The target-level dataset statistics are in [Table 4](docs/RESULTS.md#table-4-evaluation-dataset). Data sources, per-target receptor and ligand provenance, selection criteria, preprocessing and quality-control conditions are documented in [data/DATASET.md](data/DATASET.md).

Due to the size of the full docking dataset, we provide a subset of each of the 14 targets under `partial/inputs/`. Each subset contains 32 receptor structures and 300 ligands, along with docking boxes and identifiers (134,400 docking pairs in total before quality control). These datasets support independent docking experiments and evaluation of accuracy–cost trade-offs. See [partial/README.md](partial/README.md) for the end-to-end instructions. For custom ensembles, see [data/README.md](data/README.md).

## Experimental Results

### Table 1. Stage-Dock versus existing methods (`x` = 1 %)

| Method and setting | Dockings per ligand (D/N) | Recall | ρ | τ | Computation time (h) |
|---|---:|---:|---:|---:|---:|
| Full ensemble docking (reference) | 236.57 | 1.0000 | 1.0000 | 1.0000 | 117.4 |
| Hyperband (1 bracket) | **5.21** | 0.9262 | 0.9663 | 0.9421 | 8.5 |
| UGapE (z = 4, b = 8) | 5.31 | 0.8683 | 0.8291 | 0.7244 | 25.9 |
| SH (b = 8) | 7.09 | 0.9465 | 0.9318 | 0.8715 | 10.0 |
| **Stage-Dock (c = 0.94)** | 7.10 | 0.9810 | 0.9889 | 0.9644 | 11.3 |
| BatchRacing (z = 4, g = 2, b = 8) | 7.50 | 0.9176 | 0.9096 | 0.7853 | 25.5 |
| LUCB (b = 8) | 7.51 | 0.9262 | 0.9345 | 0.8157 | 42.8 |
| SR (b = 8) | 7.53 | 0.9648 | 0.9788 | 0.9167 | 11.1 |
| **Stage-Dock (c = 0.95)** | 7.67 | **0.9868** | **0.9934** | **0.9731** | 12.1 |
| RWS (b = 8) | 8.00 | 0.9595 | 0.9651 | 0.9463 | 12.7 |
| rUCB (b = 8) | 8.00 | 0.7908 | 0.7522 | 0.5733 | 13.9 |
| Xie et al. (M' = 8) | 8.00 | 0.7433 | 0.7134 | 0.5331 | **4.9** |
| Amaro et al. (M' = 8) | 8.00 | 0.6896 | 0.6258 | 0.4527 | **4.9** |
| Hyperband (2 brackets) | 14.67 | 0.9714 | 0.9872 | 0.9607 | 23.4 |

At `c = 0.94`, Stage-Dock identifies 98.10% of the reference top-1% ligands with 7.10 dockings per ligand and a total computation time of 11.3 h, compared with 117.4 h for full ensemble docking. Accuracy and dockings per ligand are macro-averaged over targets; computation time is summed over targets. GPU timings were measured on four RTX 4090 GPUs.

[Complete experimental results](docs/RESULTS.md) include dataset statistics, top-ratio and ensemble-size analyses, ablation, per-target recall, threshold sensitivity and budget sweeps. [Table 11](docs/RESULTS.md#table-11-target-level-recall-uncertainty-x--1-) reports target-level standard deviations and 95% bootstrap confidence intervals, including paired recall differences for the main comparisons. [Table 12](docs/RESULTS.md#batch-overhead) reports the effect of sequential batch splitting on measured docking runtime. Runs on the included subset are distinct from the reported full-benchmark experiments.

## Quick Start

Run the following commands from the repository root.

### 1. Check the implementation

```bash
python tests/test_stagedock.py
```

Synthetic tests do not require docking data. Tests on real matrices run when matrices are available.

### 2. Generate score matrices

```bash
python partial/dock.py --dry-run
python partial/dock.py
python partial/assemble.py
```

Matrices are written to `partial/out/<target>/score_matrix.csv.gz`. Use `--targets esr1` with the docking and assembly scripts to process one target. The matrix-generation scripts require a GPU, whereas the following evaluation commands run on CPU.

### 3. Run Stage-Dock

```bash
python scripts/run_stagedock.py --target esr1 --seeds 0-9
python scripts/run_stagedock.py --target all --seeds 0-9
```

### 4. Compare methods and run sensitivity analyses

```bash
python scripts/run_comparison.py --target all --seeds 0-9
python scripts/run_ablation.py --target all --seeds 0-9
python scripts/run_threshold_sweep.py --target all --seeds 0-9
```

In the reported ablation, disabling ACS sets the survivor floor to `k` and disables the stability test. To compare stopping rules with the same `2k` floor, use `--m 2 --m-no-cap 2`. For the subset-specific benchmark, use:

```bash
python partial/verify.py --seeds 0-29
```

To regenerate the target-level uncertainty analysis from the reported per-target recall values (no docking required):

```bash
python scripts/summarize_recall_uncertainty.py
```

The scripts accept `--data-dir` for custom matrix directories, `--target` for a single target or `all`, and `--output` for CSV results. Use `--help` for all options. The subset benchmark uses `--targets` and `--out` instead of `--target` and `--data-dir`.

## Configuration

| Parameter | Default | Description |
|---|---:|---|
| `--x` | 1.0 | Top ratio (%) |
| `--k-min` | 20 | Minimum size of the top set, capped at `N` |
| `--c` | 0.94 | Stability threshold |
| `--eta` | 2 | Pruning and depth growth factor |
| `--m` | 2 with ACS, 1 without | ACS candidate-retention floor as a multiple of `k` |
| `--B` | 6 | Resamples per stability test |
| `--seeds` | `0-9` | Seeds for the matrix-based experiment scripts |

The default stability threshold `c = 0.94` is an empirical operating point. A lower threshold favors earlier termination, while a higher threshold favors identification accuracy at increased observation cost; see [Table 7](docs/RESULTS.md#threshold-sensitivity).

See [ALGORITHM.md](docs/ALGORITHM.md) for the algorithm, notation and implementation details.

## File Descriptions

- `src/stagedock/`: Stage-Dock, score estimator, depth schedule, stability, metrics and matrix loader.
- `src/baselines/`: comparison methods for matrix-based evaluation.
- `scripts/`: Stage-Dock evaluation, comparison, ablation and threshold sweep.
- `partial/`: included docking inputs, docking and assembly scripts, subset benchmark and batch-cost measurement.
- `tests/`: implementation tests.
- `docs/`: algorithm, design rationale, full result tables and figures.
- `data/`: score-matrix format and custom dataset instructions.
