# Design Rationale

Stage-Dock addresses the cost of identifying the top-`k` ligands of a full conformational ensemble. The objective is to preserve the reference ranking while reducing the docking work and actual computation time, rather than to predict experimental binding activity directly.

## Background and related work

Structure-based virtual screening uses molecular docking to rank ligands for subsequent experimental validation. A single receptor conformation may favour some ligands over others because side-chain orientations, loops and binding-pocket geometry vary across structures. Ensemble docking mitigates this dependence by aggregating scores across multiple conformations. With `N` ligands and `M` structures, however, exhaustive evaluation requires `N × M` dockings.

Two approaches reduce this cost:

- **Reduced ensembles.** A subset of `M'` structures is selected in advance and all ligands are docked against that subset. Amaro et al. (2008) clustered conformations using binding-site coordinates; Xie et al. (2018) used stratified sampling to allocate structures across clusters. The cost becomes `N × M'`, but the excluded structures no longer contribute to the estimate.
- **Observation allocation.** Subsequent observations are allocated according to the scores collected so far. Chong et al. (2021) used reversible UCB to focus on ligands near the selection boundary. Adaptive sampling for computational screening has also been studied by Ke et al. (2026) using best-arm identification. Molecular pool-based active learning (Graff et al., 2021) is a related approach to reducing screening costs through selective evaluation.

<img width="700" src="assets/figure4-docking-scope.png" alt="Reduced ensemble and observation allocation: comparison of the observed portions of a ligand–structure score matrix." />

In a best-arm identification formulation, a ligand is an arm and docking against one structure provides an observation. The negative ensemble score corresponds to the mean reward because lower docking scores are preferred. Successive Rejects and Successive Halving (SH) eliminate candidates using their estimated means; Hyperband varies the initial candidate and resource allocations across brackets. LUCB, UGapE and BatchRacing use confidence-based allocation or stopping rules. These approaches motivate the ligand-level observation allocation used by Stage-Dock, while the finite structure ensemble and GPU batch execution introduce application-specific considerations.

## Challenges and corresponding strategies

| Limitation | Strategy | Design and intended effect | Evaluation |
|---|---|---|---|
| Structure selection bias | Ligand-wise Selection (LSS) | Retain the full structure ensemble as the observation domain; avoid bias from excluding structures in advance | [Method comparison](RESULTS.md#table-1-stage-dock-versus-existing-methods-x--1-), [ensemble size](RESULTS.md#table-2-top-1--recall-by-ensemble-size) |
| Early elimination | One-more View (OVS) | Obtain two observations before the first cut to reduce errors caused by a single score | [Stage ablation](RESULTS.md#table-3-ablation-of-the-one-more-view-and-adaptive-cap-strategies-c--094) |
| Repeated loading overhead | Aggressive Pruning (APS) | Halve candidates subject to the ACS retention floor, reducing the number of rounds over which receptor visits accumulate | [Runtime comparison](RESULTS.md#table-1-stage-dock-versus-existing-methods-x--1-), [middle-stage rules](RESULTS.md#table-6-middle-stage-candidate-selection-rule-c--094-x--1-) |
| Stopping-time mismatch | Adaptive Cap (ACS) | Retain at least `2k` candidates when available and evaluate resampled top-`k` stability to determine when to stop without a fixed docking budget | [Stage ablation](RESULTS.md#table-3-ablation-of-the-one-more-view-and-adaptive-cap-strategies-c--094), [threshold sensitivity](RESULTS.md#table-7-sensitivity-to-the-stability-threshold-c-m--2-x--1-) |

<img width="900" src="assets/figure1-overview.png" alt="Four limitations of ensemble-docking cost reduction and the corresponding Stage-Dock strategies." />

### 1. Structure selection bias

A reduced ensemble assigns the same subset of structures to every ligand. If a ligand interacts favourably with structures outside that subset, the subset mean can differ from its full-ensemble mean, potentially changing the top-`k` set. Selecting representative structures can reduce this discrepancy, but cannot use the score information from excluded structures.

LSS keeps all `M` structures eligible and generates an independent random permutation of them for each ligand. Candidate reduction acts on rows (ligands), not columns (structures). For a fixed ligand and depth `d` chosen independently of elimination, each structure is included with probability `d/M`. The plain sample mean is unbiased for the full-ensemble mean, with finite-population variance `(1/d - 1/M) V_i`, where `V_i` is the sample variance across structures. This variance decreases to zero at `d = M`.

Different ligands may nevertheless observe structures with systematically different score levels. The structure-offset correction in [ALGORITHM.md](ALGORITHM.md#estimator--eq-2) addresses this difference using already-collected observations. The fixed-depth result does not establish unbiasedness conditional on adaptive survival or for the corrected estimator. Keeping structures eligible also does not recover ligands eliminated earlier in the search.

### 2. Early elimination

The first elimination uses the fewest observations per ligand and can be particularly sensitive to structure-dependent scores. When an SH schedule begins at `d = 1`, a true top-`k` ligand that happens to encounter an unfavourable conformation may be eliminated before its other structures are evaluated. Such eliminations are irreversible in Stage-Dock.

OVS allocates one additional observation to each ligand before the first cut. The depth schedule changes from `1, 2, 4, 8, ...` to `2, 3, 5, 9, ...`, with both schedules capped at `M`. The additional initial cost is `N` dockings when `M >= 2`. This gives the first decision more evidence at the point where all candidates are still available. The early-cut loss analysis in [RESULTS.md](RESULTS.md#table-3-ablation-of-the-one-more-view-and-adaptive-cap-strategies-c--094) evaluates the effect directly.

### 3. Repeated structure loading overhead

GPU docking engines differ in their execution granularity. Vina-CUDA and Vina-GPU accelerate pose search within docking jobs; Uni-Dock groups multiple ligands against a receptor and parallelizes their docking. In the batch setting used here, each receptor visit has a fixed invocation and loading component, while docking time depends on the number of ligands and GPU utilization. Larger batches can distribute the fixed cost across more ligands.

In observation allocation, the requested ligands and structures change from round to round. A structure visited in an earlier round may have to be loaded again, and the batch size may decrease as candidates are removed. Consequently, equal docking counts need not imply equal computation times. A simple approximation is `t = t_load × V + t_dock × D`, where `V` is the number of structure visits and `D` is the number of docking evaluations. This approximation is not a measured decomposition of the full-benchmark times. The subset utility [`../partial/bench.py`](../partial/bench.py) measures batch-dependent costs for a given hardware configuration. [Table 12](RESULTS.md#batch-overhead) reports measured runtimes at a fixed docking count as the number of sequential batches increases.

APS applies the SH halving rule to the structure-offset-corrected estimates. Each round docks the ligands that need the same structure together, so a structure is visited once per round, and halving the candidate set reduces the number of rounds over which those visits accumulate. The halving rule is constrained by the candidate-retention floor set by ACS. With `eta = 2`, `N >= 2k`, and ignoring early stopping and the depth cap, the number of eliminations needed to reach `2k` candidates is `R = ceil(log2(N/(2k)))`, compared with a linear number of cuts when eliminating one candidate at a time. The depth increment doubles as the survivor count approximately halves, so the docking count per round after the first is approximately `N/2` before the caps apply. The cumulative count through the last cut to `2k` is approximately `2N + (N/2)(R - 1)` for `R >= 1`. A larger pruning factor reduces the number of cuts but risks removing useful candidates earlier.

### 4. Stopping-time mismatch

A fixed docking budget specifies how much work is allowed, not whether the estimated top-`k` set has stabilized. Likewise, reducing the candidate set to exactly `k` makes subsequent set membership invariant even if the scores remain uncertain. The depth at which a useful top set stabilizes can differ across target ensembles.

ACS therefore combines a retention floor of `2k` candidates, when available, with an adaptive termination criterion. The retained pool allows top-`k` membership to change during further observation instead of becoming fixed by elimination alone. ACS measures the agreement of top-`k` sets across resamples of already-observed cells. Each resample draws observed structures with replacement, collapses duplicate draws into a Boolean observation mask, and re-estimates the structure offsets from that mask. The stability test is evaluated at eligible rounds before pruning, including rounds before the survivor floor is reached. It measures consistency under the observed data, not correctness relative to unobserved scores. At full depth the search terminates regardless of stability.

## Why the strategies are combined

The four limitations do not arise at the same point in the search. Structure selection bias is a consequence of restricting the observation domain and is addressed throughout the search. The remaining limitations are most prominent at the first elimination, during candidate reduction and when determining whether to continue observing, respectively.

There is a trade-off among these decisions. More initial observations can reduce irreversible losses but incur additional docking cost. Aggressive pruning reduces repeated structure visits but can eliminate promising candidates; retaining a larger pool can reduce this risk while requiring more late-stage observations. An earlier termination reduces computation but can leave the ranking insufficiently resolved. Stage-Dock combines ensemble-preserving sampling, an additional initial observation, rapid candidate reduction and stability-based termination to address these trade-offs. The [experimental results](RESULTS.md) examine the combined method, the stage policies and alternative pruning rules.

## Selected references

- R. E. Amaro et al., “Ensemble Docking in Drug Discovery,” *Biophysical Journal*, 114(10), 2271–2278, 2018.
- R. E. Amaro, R. Baron, and J. A. McCammon, “An Improved Relaxed Complex Scheme for Receptor Flexibility in Computer-Aided Drug Design,” *Journal of Computer-Aided Molecular Design*, 22(9), 693–705, 2008.
- B. Xie, J. D. Clark, and D. D. L. Minh, “Efficiency of Stratification for Ensemble Docking Using Reduced Ensembles,” *Journal of Chemical Information and Modeling*, 58(9), 1915–1925, 2018.
- D. E. Graff, E. I. Shakhnovich, and C. W. Coley, “Accelerating High-Throughput Virtual Screening through Molecular Pool-Based Active Learning,” *Chemical Science*, 12(22), 7866–7881, 2021.
- B. Chong et al., “Reinforcement Learning to Boost Molecular Docking upon Protein Conformational Ensemble,” *Physical Chemistry Chemical Physics*, 23(11), 6800–6806, 2021.
- Q. Ke et al., “Adaptive Allocation of Monte Carlo Samples for Efficient, Multifidelity Computational Screening of Metal-Organic Frameworks,” *Journal of Chemical Theory and Computation*, 22(1), 558–574, 2026.
- Z. Karnin, T. Koren, and O. Somekh, “Almost Optimal Exploration in Multi-Armed Bandits,” *ICML*, 2013.
- L. Li et al., “Hyperband: A Novel Bandit-Based Approach to Hyperparameter Optimization,” *JMLR*, 18(185), 2018.
- P. Hall and H. Miller, “Using the Bootstrap to Quantify the Authority of an Empirical Ranking,” *Annals of Statistics*, 37(6B), 3929–3959, 2009.
- Y. Yu et al., “Uni-Dock: GPU-Accelerated Docking Enables Ultralarge Virtual Screening,” *Journal of Chemical Theory and Computation*, 19(11), 3336–3345, 2023.
- S. L. Lohr, *Sampling: Design and Analysis*, 3rd ed., CRC Press, 2022.
