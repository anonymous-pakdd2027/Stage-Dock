# Supplementary Analyses

Four analyses of the Stage-Dock components, measured on the 14-target benchmark matrices.

## Protocol

| | |
|---|---|
| Targets | 14, `N` = 121,754 ligands, `M` = 3,312 structures, 21,850,965 cells |
| Parameters | `x` = 1 %, `k_min` = 20, `c` = 0.94, `eta` = 2, `m` = 2, `B` = 6 |
| Seeds | 0-9, ten per configuration |
| Aggregation | mean over seeds within a target, then an unweighted mean over the 14 targets |
| Selection size | `k` = min(`N`, max(`k_min`, round(`xN`/100))). `k_min` does not bind on any of the 14 targets, so `k`/`N` is 1.00 % on 13 targets and 0.99 % on hs90a (49/4935) |

Recall is measured against the true top-`k` set of the full ensemble. The analyses replay
each observation plan over the stored score matrices; no docking is performed.

| Analysis | Section | Script | Table | Figure |
|---|---|---|---|---|
| Structure-offset drift | [1](#1-structure-offset-drift-analysis) | `offset-drift.py` | `supplementary-offset-drift.csv` | S1 |
| Resampling schemes | [2](#2-comparison-of-resampling-schemes) | `acs-resampling.py` | `supplementary-acs-resampling.csv` | S2 |
| Number of resamples | [3](#3-sensitivity-to-the-number-of-resamples) | `bootstrap-count.py` | `supplementary-bootstrap-count.csv` | S3 |
| Cross-target threshold calibration | [4](#4-cross-target-threshold-calibration) | `heldout-threshold.py` | `supplementary-heldout-threshold.csv` | — |

---

## 1. Structure-offset Drift Analysis

### Purpose

Eq. (2) estimates the offset `b_j` of a structure from the ligands that have observed it.
Under adaptive allocation that set changes with depth, as elimination removes candidates.
This analysis measures how far the offsets estimated during a run depart from the offsets
at full observation depth, where every ligand has observed every structure and `b_j` is the
centred column mean of Eq. (2).

### Setup

14 targets, seeds 0-9, 140 runs, 1,165 probed rounds. After each ladder step the
full-depth offsets are read through a probe hook that is off by default and takes part in
no decision. Deviations are reported in kcal/mol over two populations: every ligand that has
observed the structure, and the surviving candidates alone. The table lists the depths that
all 140 runs reached; the run count at every depth is recorded in the CSV.

### Results

<img width="900" src="assets/figureS1-offset-drift.png" alt="Mean absolute deviation and root mean square deviation of the adaptively estimated structure offsets against observation depth, over all observing ligands and over survivors only, with the spread of the reference offsets marked." />

**Fig. S1.** Deviation of the adaptively estimated offsets from the full-depth offsets, by
observation depth: (a) mean absolute deviation, (b) root mean square deviation.

| Depth | Survivors | MAE, all observers | RMSE, all observers | MAE, survivors | RMSE, survivors | Reference spread |
|--:|--:|--:|--:|--:|--:|--:|
| 2 | 8696.7 | 0.0847 | 0.1066 | 0.0847 | 0.1066 | 0.5000 |
| 3 | 4348.6 | 0.0756 | 0.0952 | 0.0960 | 0.1207 | 0.5000 |
| 5 | 2174.5 | 0.0722 | 0.0908 | 0.1059 | 0.1326 | 0.5000 |
| 9 | 1087.3 | 0.0724 | 0.0908 | 0.1208 | 0.1505 | 0.5000 |
| 17 | 543.9 | 0.0751 | 0.0938 | 0.1353 | 0.1678 | 0.5000 |
| 33 | 272.3 | 0.0793 | 0.0988 | 0.1522 | 0.1882 | 0.5000 |

The reference spread is the standard deviation of the full-depth offsets over the same
structures, and is the scale against which the deviations are read.

Per target, the largest deviations occur on the large heterogeneous ensembles: esr1 0.1757
MAE over all observers and 0.2055 over survivors, kras 0.1218 and 0.2177, mk14 0.1063 and
0.2022. The smallest occur on bclxl, 0.0286 and 0.0853, and mdm2, 0.0412 and 0.0634.

### Observations

Measured over every ligand that has observed a structure, the deviation is flat in depth,
0.0847 to 0.0793 MAE and 0.1066 to 0.0988 RMSE, and stays between 14 % and 21 % of the
reference spread.

Measured over the survivors alone, the deviation grows monotonically with depth, from 0.0847
to 0.1522 MAE and from 0.1066 to 0.1882 RMSE between `d` = 2 and `d` = 33. The two
populations coincide at `d` = 2, where no elimination has yet occurred, and separate at every
subsequent step. The offsets that the surviving candidates are scored against are therefore
estimated from a sample that departs from the full observation set as elimination proceeds,
and over the range measured the departure is a monotone function of depth.

---

## 2. Comparison of Resampling Schemes

### Purpose

The rank-stability test of Eq. (4) draws a surviving ligand's observed prefix with
replacement. Repeated draws can be collapsed to a set or retained with their multiplicities.
This analysis compares the two.

### Setup

14 targets, seeds 0-9, 280 runs. The deduplicated scheme writes the drawn cells into a
boolean mask, so a cell drawn twice counts once; the multiplicity-weighted scheme weights
each cell by its draw count in both the offset re-estimation and the per-ligand mean. The
draw itself is identical under the two schemes, so one generator state produces the same
drawn index array for both. Neither scheme issues a docking request. Both are run at
`c` = 0.94; the deduplicated scheme is additionally swept over the threshold grid 0.85 to
0.99.

### Results

<img width="620" src="assets/figureS2-resampling-scheme.png" alt="Recall against dockings per ligand: the threshold sweep of the deduplicated scheme as a curve, with the multiplicity-weighted operating point marked on it." />

**Fig. S2.** Recall against observation cost. The curve is the deduplicated scheme swept over
`c`; the single marker is the multiplicity-weighted scheme at `c` = 0.94.

At `c` = 0.94, 140 runs each:

| Scheme | D/N | Recall |
|---|--:|--:|
| Deduplicated | 7.1032 | 0.9810 |
| Multiplicity-weighted | 7.8129 | 0.9877 |

At a matched observation cost of D/N 7.8129:

| Scheme | Recall | Source |
|---|--:|---|
| Multiplicity-weighted | 0.9877 | measured at `c` = 0.94 |
| Deduplicated | 0.9878 | interpolated on the `c` sweep |

The deduplicated value is a linear interpolation between two measured sweep points,
`c` = 0.95 at D/N 7.6696 and `c` = 0.96 at D/N 8.1751. No deduplicated run was performed at
D/N 7.8129.

### Observations

At the same threshold the weighted scheme attains both higher recall, by 0.0067, and higher
cost, by 0.7097 dockings per ligand. Weighting lowers ψ by 0.02 to 0.05 at every rung, so the
stability test is satisfied on 31 of 140 runs rather than 61, and the run continues to a mean
depth of 198.59 rather than 163.08.

At a matched observation cost the two schemes agree to 1e-4 in recall. The weighted scheme
corresponds to the deduplicated scheme at `c` ≈ 0.953, that is, to a displacement along the
cost-accuracy curve that the threshold already parametrises.

The number of distinct cells surviving a draw with replacement follows the closed form
`d·(1 − (1 − 1/d)^d)` at every rung, agreeing with the measured count to four or five
significant digits (1.4997 against 1.5000 at `d` = 2; 162.7007 against 162.6392 at `d` = 257),
with the retention ratio converging to 1 − 1/e = 0.6321.

---

## 3. Sensitivity to the Number of Resamples

### Purpose

`B` sets how many resamples each stability test draws. This analysis measures the effect of
`B` on identification accuracy, on observation cost and on computation.

### Setup

14 targets, seeds 0-9, 700 runs over `B` ∈ {4, 6, 10, 20, 50}, with `B` = 6 the default. A
separate block evaluates ψ at 5 fixed observation states per target with 200 replicates per
`B`, which isolates the Monte-Carlo behaviour of the statistic from the trajectory of a run.
CPU time is measured on one core.

One seeded generator draws the permutation and then every resample, in that order. The
permutation is therefore identical across `B`, while a change in `B` consumes the stream
differently and shifts every subsequent resample. A row at `B` ≠ 6 differs from the default
row in the resample count and in the realised random stream together.

### Results

<img width="900" src="assets/figureS3-resample-count.png" alt="Recall and dockings per ligand against the number of resamples, and the CPU time of a run together with the share of it spent in the stability test." />

**Fig. S3.** (a) Recall and observation cost against `B`. (b) CPU time per run and the part
of it spent in the stability test.

| `B` | D/N | Recall | Run CPU (ms) | Stability-test CPU (ms) | Share (%) | ψ mean | ψ SD |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 4 | 7.25 | 0.9829 | 386.4 | 265.1 | 69 | 0.9187 | 0.0105 |
| **6** | **7.10** | **0.9810** | **514.6** | **394.8** | **77** | **0.9187** | **0.0081** |
| 10 | 7.30 | 0.9832 | 764.4 | 647.1 | 85 | 0.9188 | 0.0060 |
| 20 | 7.18 | 0.9821 | 1378.1 | 1263.4 | 92 | 0.9187 | 0.0041 |
| 50 | 7.26 | 0.9834 | 2999.6 | 2895.8 | 97 | 0.9188 | 0.0025 |

ψ mean and ψ SD are the Monte-Carlo mean and standard deviation at the fixed states, not the
spread of the runs' own ψ. The mean number of stability tests per run is 7.8 at every `B`.

### Observations

Over a twelvefold range of `B`, recall spans 0.9810 to 0.9834 and D/N spans 7.10 to 7.30.
Neither quantity is ordered in `B`, and because each row carries both a different resample
count and a different realised random stream, the ordering among the rows is not attributable
to `B` alone.

At the fixed states, where the stream is held constant, the effect of `B` is the expected
Monte-Carlo one: the mean of ψ is constant at 0.9187-0.9188, while its standard deviation
falls monotonically from 0.0105 to 0.0025, close to the 1/√`B` rate (0.0105·√(4/50) = 0.0030
against 0.0025 measured).

Computation scales with `B` and is dominated by the stability test, which accounts for 69 % of
run time at `B` = 4 and 97 % at `B` = 50. Raising `B` from 6 to 50 multiplies the cost of the
test 7.3-fold and reduces the Monte-Carlo standard deviation of ψ from 0.0081 to 0.0025,
against a spacing of 0.01 on the threshold grid of §4.

---

## 4. Cross-target Threshold Calibration

### Purpose

`c` is held at a single value across all targets. This analysis calibrates it by
leave-one-target-out cross-validation and evaluates the selected value on the held-out target.

### Setup

14 targets, seeds 0-9, 1,540 runs over the candidate grid {0.85, 0.88, 0.90, 0.92, 0.93, 0.94,
0.95, 0.96, 0.97, 0.98, 0.99}.

**Selection rule.** For each fold, compute the macro recall over the 13 training targets at
every grid value and select the smallest `c` whose training macro recall is within 0.005 of
the best value on the grid. The held-out target enters neither the macro recall nor the
selection.

### Results

| Held-out | `M` | `ĉ` | Recall (`ĉ`) | D/N (`ĉ`) | Recall (`c` = 0.94) | D/N (`c` = 0.94) |
|---|--:|--:|--:|--:|--:|--:|
| bclxl | 53 | 0.96 | 0.9988 | 4.9012 | 0.9988 | 4.9012 |
| keap1 | 63 | 0.96 | 1.0000 | 5.1013 | 1.0000 | 5.1013 |
| mcl1 | 73 | 0.96 | 0.9976 | 5.3021 | 0.9976 | 5.3021 |
| mdm2 | 79 | 0.96 | 0.9983 | 5.4213 | 0.9967 | 5.3933 |
| inha | 91 | 0.96 | 0.9938 | 5.6613 | 0.9938 | 5.6613 |
| tp53 | 180 | 0.96 | 0.9983 | 7.4422 | 0.9967 | 7.3402 |
| bcl6 | 208 | 0.96 | 0.9883 | 7.2413 | 0.9683 | 5.9093 |
| mk14 | 241 | 0.96 | 0.9863 | 8.6624 | 0.9863 | 8.6624 |
| esr1 | 293 | 0.96 | 0.9946 | 9.4866 | 0.9784 | 8.5428 |
| hs90a | 320 | 0.96 | 0.9653 | 10.0779 | 0.9490 | 8.4396 |
| bace1 | 374 | 0.96 | 0.9867 | 11.3517 | 0.9783 | 9.9416 |
| kras | 384 | 0.96 | 0.9850 | 11.5229 | 0.9750 | 9.9987 |
| brd4 | 458 | 0.96 | 0.9900 | 11.3933 | 0.9583 | 7.0613 |
| ywhas | 495 | 0.95 | 0.9650 | 7.9573 | 0.9567 | 7.1893 |
| **Macro** | | **0.9593** | **0.9891** | **7.9659** | **0.9810** | **7.1032** |

The candidate grid over all 14 targets, which the selection rule navigates on 13 of them at a
time:

| `c` | 0.85 | 0.88 | 0.90 | 0.92 | 0.93 | **0.94** | 0.95 | 0.96 | 0.97 | 0.98 | 0.99 |
|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| D/N | 4.73 | 5.25 | 5.87 | 6.55 | 6.80 | **7.10** | 7.67 | 8.18 | 8.54 | 8.57 | 8.57 |
| Recall | 0.9102 | 0.9354 | 0.9547 | 0.9713 | 0.9766 | **0.9810** | 0.9868 | 0.9903 | 0.9930 | 0.9934 | 0.9934 |

### Observations

Thirteen of the fourteen folds select `c` = 0.96 and one selects `c` = 0.95, so the choice is
largely but not entirely insensitive to which target is withheld.

Relative to the fixed `c` = 0.94, held-out recall is higher on 9 folds and equal on 5, and
held-out D/N is higher on the same 9 folds and equal on the same 5. The macro differences are
+0.0082 recall for +0.8627 dockings per ligand, a rate of +0.0095 recall per additional docking
per ligand. The per-fold differences range from zero on five targets to +0.0317 recall for
+4.3320 D/N on brd4.

Recall on the grid rises monotonically in `c` and saturates at 0.9934 from `c` = 0.98, where the
stability test is never satisfied and every run reaches full depth `M`. Between `c` = 0.93 and
`c` = 0.95 recall changes by 0.0102 and D/N by 0.87.

---

## Reproducing these analyses

```bash
# Score matrices are read from data/<target>/ in the schema of data/README.md.
# Results go to outputs/supplementary/, leaving the published CSVs in docs/tables/
# and the published figures in docs/assets/ untouched.
D=data
O=outputs/supplementary
mkdir -p $O/assets

python scripts/analysis/offset-drift.py      --data-dir $D --targets all \
    --out $O/supplementary-offset-drift.csv \
    --raw-out $O/supplementary-offset-drift-raw.csv

python scripts/analysis/acs-resampling.py    --data-dir $D --targets all \
    --out $O/supplementary-acs-resampling.csv \
    --raw-out $O/supplementary-acs-resampling-raw.csv

python scripts/analysis/bootstrap-count.py   --data-dir $D --target all \
    --aggregate-out $O/supplementary-bootstrap-count.csv \
    --out $O/supplementary-bootstrap-count-raw.csv

python scripts/analysis/heldout-threshold.py --data-dir $D --targets all \
    --out $O/supplementary-heldout-threshold.csv \
    --raw-out $O/supplementary-heldout-threshold-raw.csv

# Figures S1-S3; the two positional arguments are the figure directory and the
# directory the CSVs are read from.
python scripts/analysis/make-supplementary-figures.py $O/assets $O
```

The output paths have no defaults: each script writes only the files it is given a path
for. The figure script does default to `docs/assets` and `docs/tables`, which is how the
published figures were produced; passing the two directories above writes a reproduction
run beside them instead.

The scripts default to seeds 0-9 and to the parameters in the protocol table. See
[data/DATASET.md](../data/DATASET.md) for the data sources and preparation conditions and
[partial/](../partial/) for the docking inputs shipped with this repository.
