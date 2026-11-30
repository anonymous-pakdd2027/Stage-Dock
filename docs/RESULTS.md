# Supplementary Experimental Results

The tables below report the full 14-target benchmark and supplementary measurements of batch-splitting overhead and docking-score variability. Machine-readable tables are available in [`tables/`](tables/); figures are in [`assets/`](assets/). The included docking inputs in [`../partial/`](../partial) are a separate, smaller benchmark.

Component-level analyses of the estimator and of the stability test, measured on the same benchmark matrices, are in [SUPPLEMENTARY.md](SUPPLEMENTARY.md).

## Protocol

Protein ensembles were collected from the RCSB Protein Data Bank using ligand-bound X-ray crystal structures with resolution of 2.8 Å or better. Structures were aligned at the binding pocket and a common docking region was specified for each target. Structures that could not be aligned adequately or yielded abnormal docking scores were excluded. Ligands were drawn from ZINC20, ChEMBL, DUD-E and LIT-PCBA; three-dimensional ligand structures were prepared before docking. The matrix schema and the released loader's retrospective quality-control rule are described in [data/README.md](../data/README.md).

- **Dataset:** 14 targets, 121,754 ligands and 3,312 structures (Table 4). Full ensemble docking was performed twice independently; the two campaigns had a mean top-1% set agreement of 0.989. Each method was evaluated on each score matrix with 10 random seeds.
- **Reference and metrics:** `s_i` is the mean score across all structures; the reference set consists of the `k = min(N, max(k_min, round(xN/100)))` lowest-scoring ligands. Recall compares the returned set with this reference. Spearman ρ and Kendall τ compare the true and predicted ranks of the true top-`k` ligands. `D/N` is docking evaluations per ligand.
- **Comparison methods:** the reduced-ensemble methods are representative-structure selection (Amaro et al.) and stratified sampling (Xie et al.). The observation-allocation and best-arm identification baselines are rUCB, RWS, SH, SR, UGapE, LUCB, BatchRacing and Hyperband. For budget-based methods, `b` denotes the nominal average docking budget per ligand (total budget `bN`); for reduced ensembles, `M'` is the selected structure count. Hyperband is evaluated at different bracket configurations. Stage-Dock reports the realized number of dockings rather than a preset budget.
- **Aggregation:** accuracy metrics and `D/N` are macro-averages over targets after averaging repeated runs; computation time is summed over targets.
- **Defaults:** `x = 1%`, `k_min = 20`, `c = 0.94`, `eta = 2`, `m = 2`, `B = 6`.
- **Timing:** four NVIDIA RTX 4090 GPUs, Uni-Dock 1.1.2, Vina scoring function, `balance` mode and nine output poses. Search time includes structure loading and excludes ligand preparation. CPU matrix replay does not measure GPU docking time.
- **Released implementations:** see [ALGORITHM.md](ALGORITHM.md) and [`../src/baselines/`](../src/baselines/). The full-benchmark tables are reported experimental results, not outputs of the included subset benchmark. Reduced-ensemble comparisons on the subset use score-column correlation as a surrogate for pocket RMSD (see [partial/README.md](../partial/README.md)).


## Table 4. Evaluation dataset

| Target | M (structures) | N (ligands) | Ligand source | Full ensemble dockings (N × M) |
|---|---:|---:|---|---:|
| bclxl | 53 | 24,581 | ZINC20 | 1,302,793 |
| keap1 | 63 | 6,000 | ZINC20 | 378,000 |
| mcl1 | 73 | 24,561 | ZINC20 | 1,792,953 |
| mdm2 | 79 | 6,000 | ZINC20 | 474,000 |
| inha | 91 | 8,007 | ChEMBL | 728,637 |
| tp53 | 180 | 5,999 | ZINC20 | 1,079,820 |
| bcl6 | 208 | 6,000 | ZINC20 | 1,248,000 |
| mk14 | 241 | 7,997 | DUD-E | 1,927,277 |
| esr1 | 293 | 3,701 | LIT-PCBA | 1,084,393 |
| hs90a | 320 | 4,935 | DUD-E | 1,579,200 |
| bace1 | 374 | 5,974 | ZINC20 | 2,234,276 |
| kras | 384 | 5,999 | ZINC20 | 2,303,616 |
| brd4 | 458 | 6,000 | ZINC20 | 2,748,000 |
| ywhas | 495 | 6,000 | ZINC20 | 2,970,000 |
| **Total** | **3,312** | **121,754** | — | **21,850,965** |

The counts in this table describe the full evaluation matrices after preprocessing. The input-library counts in the subset manifest may differ from these matrix dimensions.

[Download (CSV)](tables/table4-datasets.csv)

<a id="method-comparison"></a>

## Table 1. Stage-Dock versus existing methods (`x` = 1 %)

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

**Bold** indicates the best value in each column excluding the full-ensemble reference. The default Stage-Dock setting is `c = 0.94`; `c = 0.95` is also shown for comparison.

[Download (CSV)](tables/table1-comparison.csv)

### Identification accuracy and computation time

At `c = 0.94`, Stage-Dock achieves recall of 0.9810 with 7.10 dockings per ligand. The comparison evaluates each complete method: standalone SH eliminates candidates using the observed mean, while Stage-Dock uses structure-offset-corrected estimates as part of its proposed design. Compared with SR and SH, whose docking counts are similar, the recall gains are 1.62 and 3.45 percentage points, respectively. Relative to two-bracket Hyperband, Stage-Dock has higher recall while using approximately half as many dockings. The reduced-ensemble methods are faster but obtain recall of 0.6896–0.7433 in this comparison.

The 7.10 dockings per ligand represent approximately 3.0% of the full-ensemble macro-average (236.57). Total computation time falls from 117.4 h to 11.3 h, a 10.4-fold speedup, and from 23.4 h to 11.3 h relative to two-bracket Hyperband, a 2.1-fold speedup. Stage-Dock is not the fastest method overall: SH and SR take 10.0 h and 11.1 h, respectively, at lower recall.

Docking count alone does not explain the timing differences. For example, BatchRacing, LUCB and SR each perform approximately 7.5 dockings per ligand, but require 25.5, 42.8 and 11.1 h, respectively. Hyperband (two brackets) performs almost twice as many dockings as LUCB yet finishes sooner. Reduced ensembles can amortize receptor loading across all ligands for each selected structure. Methods that revisit structures with smaller or changing ligand batches may incur more invocation and loading overhead. These observations motivate measuring actual computation time alongside `D/N`. [Table 12](#batch-overhead) measures the runtime effect of batch splitting at a fixed docking count. See [Design Rationale](CHALLENGES.md) for the execution model.

<a id="top-ratio"></a>

## Table 5. Recall by top ratio `x` (dockings per ligand in parentheses)

| Method and setting | x = 0.5 % | x = 1 % | x = 2 % | x = 3 % |
|---|---|---|---|---|
| Stage-Dock (c = 0.94) | 0.9896 (5.94) | 0.9810 (7.10) | 0.9668 (8.71) | 0.9512 (10.42) |
| Stage-Dock (c = 0.95) | **0.9925** (6.07) | **0.9868** (7.67) | **0.9729** (10.11) | **0.9599** (12.71) |
| SR (b = 8) | 0.9714 (7.53) | 0.9648 (7.53) | 0.9457 (7.53) | 0.9237 (7.53) |
| Hyperband (1 bracket) | 0.9569 (4.42) | 0.9262 (5.21) | 0.8911 (7.19) | 0.8577 (9.28) |
| Hyperband (2 brackets) | 0.9876 (13.48) | 0.9714 (14.67) | 0.9485 (18.03) | 0.9188 (21.81) |
| SH (b = 8) | 0.9500 (6.68) | 0.9465 (7.09) | 0.9305 (7.15) | 0.9093 (7.34) |
| LUCB (b = 8) | 0.9265 (7.45) | 0.9262 (7.51) | 0.9223 (7.62) | 0.9208 (7.72) |

Each entry gives recall and, in parentheses, dockings per ligand. The top-set size uses `k_min = 20`.

[Download (CSV)](tables/table5-top-ratio.csv)

Across the four evaluated selection ratios, Stage-Dock at `c = 0.94` has the highest recall among the listed baseline methods. At `x = 0.5%`, it achieves recall of 0.9896 with 5.94 dockings per ligand, compared with 0.9876 and 13.48 for two-bracket Hyperband. At `x = 3%`, its recall is 0.9512, compared with 0.9237 for SR. Increasing `k` also increases the late-stage survivor floor of `2k`, which helps explain the increase in Stage-Dock's realized docking count from 5.94 to 10.42. The higher threshold `c = 0.95` yields higher recall at increased observation cost in these settings.

<a id="ensemble-size"></a>

## Table 2. Top 1 % recall by ensemble size

| Method and setting | `M` < 100 (5 targets) | 100 ≤ `M` < 250 (3 targets) | `M` ≥ 250 (6 targets) | Drop |
|---|---:|---:|---:|---:|
| Stage-Dock (c = 0.94) | 0.9974 | 0.9838 | 0.9659 | 3.15 %p |
| Stage-Dock (c = 0.95) | **0.9977** | **0.9876** | **0.9772** | **2.05 %p** |
| SR (b = 8) | 0.9931 | 0.9614 | 0.9431 | 5.00 %p |
| Hyperband (1 bracket) | 0.9518 | 0.9269 | 0.9046 | 4.72 %p |
| Hyperband (2 brackets) | 0.9911 | 0.9800 | 0.9507 | 4.04 %p |
| SH (b = 8) | 0.9656 | 0.9464 | 0.9307 | 3.49 %p |
| LUCB (b = 8) | 0.9715 | 0.9136 | 0.8948 | 7.67 %p |

Drop is the difference between the mean recall for `M < 100` and `M ≥ 250`, in percentage points.

[Download (CSV)](tables/table2-ensemble-size.csv)

<img width="700" src="assets/figure5-recall-by-ensemble-size.png" alt="Top 1 % recall of Stage-Dock and the baselines in three ensemble-size buckets." />

At the default threshold, Stage-Dock has higher mean recall than each listed baseline in all three ensemble-size groups. Its recall remains 0.9659 for targets with at least 250 structures, and the difference between the smallest and largest groups is 3.15 percentage points, compared with 3.49–7.67 percentage points for the baselines. At `c = 0.95` the corresponding difference is 2.05 points. These are comparisons across target groups, not a controlled experiment varying ensemble size within the same target; target composition and score distributions can also affect the result.

<a id="stage-ablation"></a>

## Table 3. Ablation of the One-more View and Adaptive Cap Strategies (`c` = 0.94)

| One-more View | Adaptive Cap | Dockings per ligand (D/N) | Recall | ρ | τ | Final-cut loss | Computation time (h) |
|---|---|---:|---:|---:|---:|---:|---:|
| w/ | w/ (Stage-Dock) | 7.10 | **0.9810** | **0.9889** | **0.9644** | **0.09** | 11.3 |
| w/ | w/o | 5.43 | 0.9448 | 0.9749 | 0.9061 | 3.40 | 11.9 |
| w/o | w/ | 6.23 | 0.9559 | 0.9640 | 0.9206 | 0.10 | 10.6 |
| w/o | w/o (SH only) | **4.44** | 0.9205 | 0.9092 | 0.8892 | 3.29 | **10.2** |

LSS (including the structure-offset correction) and the halving rule are shared. The label `SH only` denotes the shared Stage-Dock backbone without OVS or ACS; it is not the standalone SH baseline in Table 1. With OVS disabled, the depth ladder is 1, 2, 4, 8, … , with the stability test skipped at `d` = 1. ACS is a joint policy that retains `2k` candidates (`m = 2`) when available and uses resampled top-`k` stability to determine termination. Without ACS, the survivor floor is `k` (`m = 1`) and the run stops at `k` survivors or depth `M`. The ablation therefore evaluates each stage strategy as defined. Final-cut loss is the mean number of true top-`k` ligands eliminated at the last cut. The figure sums first-cut and later-cut losses over 14 targets × 10 seeds (140 runs). An optional fixed-floor experiment (`--m 2 --m-no-cap 2`) examines the stopping component separately.

[Download (CSV)](tables/table3-ablation.csv)

<img width="700" src="assets/figure3-ablation.png" alt="Ablation of the One-more View Strategy and the Adaptive Cap Strategy." />

### Early elimination and termination

Without either OVS or ACS, the mean recall is 0.9205. Applying OVS alone increases it to 0.9448, and applying the ACS policy alone increases it to 0.9559. Combining both strategies gives recall of 0.9810 and the highest Spearman and Kendall correlations among these configurations.

The loss analysis shows 39 true top-`k` ligands eliminated at the first cut without OVS versus 2 with OVS (approximately 95% fewer). The corresponding aggregate losses over cuts 2–6 are 95 and 60 (approximately 37% fewer). The additional initial observation thus reduces early irreversible errors in the evaluated runs.

With OVS enabled, the ACS policy increases docking count from 5.43 to 7.10 per ligand but reduces computation time from 11.9 to 11.3 h. Without OVS, adding the ACS policy increases computation time from 10.2 to 10.6 h. The final-cut loss is also smaller in the configurations retaining `2k` survivors. These results support ACS as a combined candidate-retention and termination policy; they do not attribute the entire gain to the stability statistic alone.

<a id="middle-stage-rules"></a>

## Table 6. Middle-Stage candidate selection rule (`c` = 0.94, `x` = 1 %)

| Middle-Stage rule | Dockings per ligand (D/N) | Recall | ρ | τ | Computation time (h) |
|---|---:|---:|---:|---:|---:|
| SH (adopted) | 7.10 | **0.9810** | **0.9889** | **0.9644** | **11.3** |
| RWS | **6.63** | 0.9648 | 0.9753 | 0.9523 | 11.4 |
| BatchRacing | 7.71 | 0.8814 | 0.8708 | 0.7228 | 12.2 |
| SR | 7.83 | 0.9626 | 0.9705 | 0.9041 | **11.3** |
| Hyperband | 13.89 | 0.9725 | 0.9820 | 0.9258 | 19.2 |

The middle-stage candidate selection rule is varied while LSS, OVS and ACS are retained.

[Download (CSV)](tables/table6-middle-stage.csv)

SH has the highest recall and both rank correlations among the five evaluated middle-stage rules, and ties SR for the shortest computation time. RWS performs fewer dockings (6.63 versus 7.10) but has lower recall and no runtime advantage. BatchRacing has the lowest recall in this comparison. Hyperband uses approximately twice as many dockings as SH and takes 19.2 h rather than 11.3 h, while yielding lower accuracy. These measurements support selecting SH as the default APS rule for this benchmark.

<a id="threshold-sensitivity"></a>

## Table 7. Sensitivity to the stability threshold `c` (`m` = 2, `x` = 1 %)

| c | Dockings per ligand (D/N) | Recall | ρ | τ | Computation time (h) |
|---|---:|---:|---:|---:|---:|
| 0.85 | **4.73** | 0.9102 | 0.9127 | 0.6961 | **8.9** |
| 0.88 | 5.25 | 0.9354 | 0.9481 | 0.8009 | 9.4 |
| 0.90 | 5.87 | 0.9547 | 0.9691 | 0.8915 | 10.0 |
| 0.92 | 6.55 | 0.9713 | 0.9829 | 0.9359 | 10.7 |
| 0.93 | 6.80 | 0.9766 | 0.9863 | 0.9410 | 11.0 |
| 0.94 (default) | 7.10 | 0.9810 | 0.9889 | 0.9644 | 11.3 |
| 0.95 | 7.67 | 0.9868 | 0.9934 | 0.9731 | 12.1 |
| 0.96 | 8.18 | 0.9903 | 0.9964 | 0.9876 | 12.4 |
| 0.97 | 8.54 | 0.9933 | 0.9972 | 0.9901 | 12.6 |
| 0.98-0.99 | 8.57 | **0.9934** | **0.9978** | **0.9921** | 12.6 |

The stability threshold `c` controls the empirical trade-off between identification accuracy and computation time. A lower threshold favors earlier termination, whereas a higher threshold favors identification accuracy at increased observation cost. We use `c = 0.94` as the default operating point on this benchmark. Thresholds 0.98 and 0.99 have identical reported values.

[Download (CSV)](tables/table7-threshold.csv)

<img width="700" src="assets/figure7-threshold-sweep.png" alt="Computation time and top 1 % recall as a function of the stability threshold c." />

At `c = 0.92`, Stage-Dock obtains recall of 0.9713 at 6.55 dockings per ligand, close to two-bracket Hyperband's recall of 0.9714 at 14.67 dockings. At `c = 0.93`, recall is higher but Kendall τ (0.9410) remains below Hyperband's 0.9607. At `c = 0.94`, all three accuracy metrics exceed that baseline while total computation time remains below one tenth of the full-ensemble time. At `c = 0.95`, recall increases further to 0.9868 but time rises to 12.1 h, so the tenfold speedup criterion no longer holds. The threshold can be adjusted according to the accuracy and runtime requirements of the screening task.

## Table 8. Stability-stop rate by threshold `c`

| `c` | 0.85 | 0.88 | 0.90 | 0.92 | 0.93 | 0.94 | 0.95 | 0.96 | 0.97 | 0.98-0.99 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Stability-stop rate | 95 % | 84 % | 70 % | 61 % | 55 % | 44 % | 27 % | 13 % | 2 % | 0 % |

The stability-stop rate is the fraction of runs terminating at the stability threshold rather than at depth `M`.

[Download (CSV)](tables/table8-stability-stop-rate.csv)

The stopping rate decreases from 95% at `c = 0.85` to 44% at the default threshold and 2% at `c = 0.97`. At `c = 0.98–0.99`, no run terminates by the stability threshold; all reach depth `M` for the remaining candidates. The limited recall improvement at the upper end of the sweep is consistent with saturation of the observation depth. Full depth for survivors does not restore eliminated candidates, so recall can remain below 1 even in this setting.

<a id="per-target-results"></a>

## Table 9. Top 1 % recall per target

| Target | M | k | Stage-Dock (c = 0.94) | Hyperband (2 brackets) | SR (b = 8) | SH (b = 8) | LUCB (b = 8) |
|---|---:|---:|---:|---:|---:|---:|---:|
| bclxl | 53 | 246 | **0.9988** | 0.9915 | 0.9941 | 0.9959 | 0.9886 |
| keap1 | 63 | 60 | **1.0000** | 0.9917 | 0.9950 | 0.9900 | 0.9700 |
| mcl1 | 73 | 246 | **0.9976** | 0.9915 | 0.9931 | 0.9134 | 0.9854 |
| mdm2 | 79 | 60 | **0.9967** | 0.9917 | 0.9950 | 0.9700 | 0.9583 |
| inha | 91 | 80 | **0.9938** | 0.9894 | 0.9881 | 0.9588 | 0.9550 |
| tp53 | 180 | 60 | **0.9967** | 0.9833 | 0.9667 | 0.9417 | 0.9133 |
| bcl6 | 208 | 60 | 0.9683 | **0.9867** | 0.9850 | 0.9850 | 0.9500 |
| mk14 | 241 | 80 | **0.9862** | 0.9700 | 0.9325 | 0.9125 | 0.8775 |
| esr1 | 293 | 37 | **0.9784** | 0.9486 | 0.9459 | 0.9486 | 0.8838 |
| hs90a | 320 | 49 | **0.9490** | 0.9357 | 0.9265 | 0.8980 | 0.8653 |
| bace1 | 374 | 60 | **0.9783** | 0.9533 | 0.9367 | 0.9300 | 0.8933 |
| kras | 384 | 60 | **0.9750** | 0.9533 | 0.9450 | 0.9117 | 0.8650 |
| brd4 | 458 | 60 | 0.9583 | **0.9600** | 0.9542 | 0.9492 | 0.9300 |
| ywhas | 495 | 60 | **0.9567** | 0.9533 | 0.9500 | 0.9467 | 0.9317 |
| **Mean of 14** | | | **0.9810** | 0.9714 | 0.9648 | 0.9465 | 0.9262 |

Targets are ordered by `M`; bold indicates the best recall per target. Stage-Dock has the highest recall on 12 of the 14 targets among the listed methods.

[Download (CSV)](tables/table9-per-target-recall.csv)

The exceptions are bcl6, for which SR, SH and two-bracket Hyperband exceed Stage-Dock's recall, and brd4, for which two-bracket Hyperband has higher recall. Moreover, hs90a (`M = 320`) has lower Stage-Dock recall than ywhas (`M = 495`). These cases indicate that ensemble size alone is not sufficient to explain target-level differences; the ligand library and distribution of docking scores may also matter.

<a id="budget-sweep"></a>

## Table 10. Budget sweep per method (`x` = 1 %)

| Method and setting | Recall | Dockings per ligand | Computation time (h) | Also in Table 1 |
|---|---:|---:|---:|---|
| SR (b = 5) | 0.8787 | **4.92** | 9.70 | |
| SR (b = 5.5) | 0.9189 | 5.38 | 10.02 | |
| SR (b = 6) | 0.9370 | 5.82 | 10.22 | |
| SR (b = 7) | 0.9465 | 6.64 | 10.66 | |
| SR (b = 8) | 0.9648 | 7.53 | 11.10 | Table 1 |
| SR (b = 9) | 0.9675 | 8.41 | 11.65 | |
| SR (b = 10) | 0.9691 | 9.27 | 12.09 | |
| SH (b = 6) | 0.9066 | 5.32 | 9.02 | |
| SH (b = 7) | 0.9117 | 6.10 | 9.40 | |
| SH (b = 8) | 0.9465 | 7.09 | 9.99 | Table 1 |
| SH (b = 9) | 0.9507 | 7.76 | 10.33 | |
| SH (b = 10) | 0.9522 | 8.16 | 10.53 | |
| SH (b = 11) | 0.9531 | 9.34 | 11.18 | |
| Hyperband (1 bracket, η = 2) | 0.9292 | 5.72 | 11.14 | |
| Hyperband (1 bracket, η = 3) | 0.9262 | 5.21 | 8.45 | Table 1 |
| Hyperband (1 bracket, η = 4) | 0.9163 | 4.97 | **7.51** | |
| Hyperband (2 brackets, η = 2) | **0.9714** | 14.67 | 23.36 | Table 1 |
| Hyperband (2 brackets, η = 3) | 0.9638 | 13.20 | 17.98 | |
| Hyperband (2 brackets, η = 4) | 0.9618 | 12.43 | 15.84 | |
| Hyperband (2 brackets, η = 5) | 0.9539 | 11.78 | 14.73 | |
| Hyperband (2 brackets, η = 6) | 0.9452 | 11.61 | 14.07 | |

`b` denotes the nominal average docking budget per ligand for SR and SH; `η` is the reduction factor for Hyperband. The final column identifies the corresponding settings in Table 1. The Stage-Dock curve uses the thresholds in Table 7.

[Download (CSV)](tables/table10-budget-sweep.csv)

<img width="700" src="assets/figure6-recall-vs-dockings.png" alt="Top 1 % recall against dockings per ligand for Stage-Dock and the baselines under a budget sweep." />

The budget sweep compares changes in `c` for Stage-Dock, `b` for SR and SH, and `eta` for Hyperband. SR and SH do not reach recall of 0.97 even at 9.27 and 9.34 dockings per ligand, respectively. By contrast, Stage-Dock reaches recall of 0.9933 at 8.54 dockings per ligand. In the evaluated settings, the difference therefore persists when additional observations are allocated to the compared methods, rather than being limited to a single budget choice.


## Table 11. Target-level recall uncertainty (`x` = 1 %)

| Method and setting | Mean recall | Target SD | 95% CI for mean recall | Stage-Dock − baseline (pp) | 95% paired CI (pp) |
|---|---:|---:|---:|---:|---:|
| Stage-Dock (c = 0.94) | 0.9810 | 0.0175 | [0.9719, 0.9895] | — | — |
| Hyperband (2 brackets) | 0.9714 | 0.0201 | [0.9611, 0.9813] | 0.96 | [0.33, 1.55] |
| SR (b = 8) | 0.9648 | 0.0260 | [0.9517, 0.9778] | 1.61 | [0.68, 2.61] |
| SH (b = 8) | 0.9465 | 0.0312 | [0.9310, 0.9623] | 3.45 | [1.95, 4.93] |
| LUCB (b = 8) | 0.9262 | 0.0436 | [0.9042, 0.9479] | 5.48 | [3.65, 7.38] |

The analysis uses the 14 target-level mean recalls reported in Table 9 (rounded to four decimal places). SD is the sample standard deviation across targets. The 95% intervals are percentile bootstrap intervals based on 100,000 resamples of 14 targets with replacement (NumPy random seed 0). The same target indices are used for all methods in each resample, preserving pairing when estimating Stage-Dock minus baseline differences. Differences are expressed in percentage points (pp).

Stage-Dock has a positive estimated recall difference against each of the four baselines, with all four paired intervals above zero on this benchmark. The intervals describe between-target uncertainty conditional on the reported configurations; they do not quantify seed-to-seed or docking-campaign variability, account for threshold selection, or adjust for multiple comparisons. Unrounded run-level measurements would be needed to analyze within-target variability and uncertainty in other metrics.

[Download (CSV)](tables/table11-recall-uncertainty.csv) · [Analysis script](../scripts/summarize_recall_uncertainty.py)

<a id="batch-overhead"></a>

## Table 12. Effect of batch splitting on docking runtime

We measure the runtime of the same 256 ligand–structure pairs using one receptor structure (bclxl, PDB ID 2YQ6) and 256 ligands from the main benchmark. The dockings are split into sequential batches of size `b`, requiring `256/b` engine invocations and structure visits. All configurations use Uni-Dock 1.1.2, the Vina scoring function, balance mode, nine output poses, seed 42 and the same docking box. Each configuration is repeated five times on a single NVIDIA GeForce RTX 4090, with the order of batch sizes rotated across repeats. Runtime is the total wall-clock time for the sequence of batches, including engine invocation and structure loading but excluding preprocessing.

| Batch size | Total dockings | Structure visits | Runtime (s) | Runtime SD (s) |
|---:|---:|---:|---:|---:|
| 256 | 256 | 1 | 16.61 | 0.06 |
| 128 | 256 | 2 | 19.22 | 0.07 |
| 64 | 256 | 4 | 24.13 | 0.10 |
| 32 | 256 | 8 | 33.37 | 0.08 |
| 16 | 256 | 16 | 50.94 | 0.17 |

Runtime and SD are computed across five repetitions per configuration. All 256 dockings completed in each of the 25 timed runs. With the docking count fixed, runtime increases from 16.61 s at one structure visit to 50.94 s at 16 visits (3.07-fold). This measurement shows that actual runtime depends on batch size and repeated structure visits, in addition to docking count. It captures the combined effects of engine invocation, structure loading and batch-dependent execution.

[Download (CSV)](tables/table12-batch-overhead.csv)

<a id="batch-score-variation"></a>

## Table 13. Docking-score variability across runs and batch sizes

For the same receptor–ligand set, we compare two docking runs at batch size 256 (A and B) and one run at batch size 16 (C). We report the mean and maximum absolute score differences across ligands, Spearman's rank correlation and the overlap between the two top-10 ligand sets.

| Comparison | Batch sizes | Mean absolute difference | Maximum absolute difference | Spearman ρ | Top-10 overlap |
|---|---|---:|---:|---:|---:|
| A vs. B | 256 vs. 256 | 0.270 | 1.654 | 0.879 | 7/10 |
| A vs. C | 256 vs. 16 | 0.296 | 1.879 | 0.862 | 6/10 |
| B vs. C | 256 vs. 16 | 0.282 | 1.440 | 0.871 | 7/10 |

Score differences are observed even between runs with the same batch size. In this measurement, the cross-batch-size comparisons exhibit score differences and rank correlations of a similar magnitude to the same-batch-size comparison.

[Download (CSV)](tables/table13-batch-score-variation.csv)

## Scope and limitations

The evaluation objective is recovery of the top set defined by the mean full-ensemble docking score, not identification of experimentally active ligands. The reference ranking itself can vary across docking campaigns. The benchmark uses ligand-bound crystal structures from 14 targets and one four-GPU server configuration; other ensemble-generation protocols and execution environments may change both the score distributions and the runtime trade-offs.

The stability statistic is computed on already-observed scores and is not a guarantee of recall against unseen structures. Its threshold controls the empirical accuracy–cost trade-off. The number of resamples is fixed at `B = 6` in the reported configuration; increasing `B` changes the resampling cost and can reduce Monte Carlo variability. The stability test is not restricted to the late stage, since stopping is evaluated at eligible rounds throughout the search. The late-stage designation describes the role of ACS in preserving a candidate pool for ranking refinement and determining when to end evaluation.

The released subset of docking inputs enables independent docking, score assembly and evaluation of the accuracy–cost trends. It differs from the full benchmark in ensemble and ligand-library size. For the subset-specific settings, including the reduced-ensemble distance surrogate, see [partial/README.md](../partial/README.md). For the released implementation and baseline configurations, see [ALGORITHM.md](ALGORITHM.md).
