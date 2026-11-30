# Stage-Dock: Algorithm and Implementation

Design rationale: [CHALLENGES.md](CHALLENGES.md). Experimental results: [RESULTS.md](RESULTS.md).

## Notation

| Symbol | Meaning |
|---|---|
| `N` | Number of ligands in the screen; `[N] = {1, ..., N}` indexes them |
| `M` | Number of protein structures in the conformational ensemble; `[M] = {1, ..., M}` indexes them |
| `S` | The `N x M` docking score matrix (kcal/mol, lower is better). Only observed cells are computed |
| `S_ij` | Docking score of ligand `i` against structure `j` |
| `s_i` | Full-ensemble score of ligand `i`: the mean of `S_ij` over all `M` structures (Eq. (1)) |
| `ŝ_i` | Estimate of `s_i` from the cells observed so far, written `s_hat_i` in the pseudocode (Eq. (2)) |
| `V_i` | Spread of ligand `i`'s scores across structures, `sum_j (S_ij - s_i)^2 / (M - 1)`; it sets the variance of a depth-`d` mean |
| `x` | Top ratio, in percent: how much of the library counts as the top set |
| `k` | Size of the top set, `k = min(N, max(k_min, round(xN/100)))` |
| `k_min` | Lower bound on `k`, so that a small library still yields a usable top set |
| `T_k` | The true top-`k` set: the `k` ligands with the smallest `s_i`. The evaluation target; the run returns an estimate `T_k_hat` of it |
| `D` | Total dockings performed by a run, i.e. the number of observed cells summed over the ligands; reported as `D/N`, dockings per ligand |
| `t` | Computation time of a run in hours: from the start of the search to the output of the top-`k` set, including structure loading and excluding ligand preparation |
| `r` | Round index, `r = 1, 2, ...` |
| `R` | Elimination rounds needed to bring the survivors down to the `2k` floor, ignoring early stopping and the depth cap: `R = ceil(log2(N / 2k))` at `η = 2` |
| `J_i` | Structures observed for ligand `i` so far; its size is ligand `i`'s observation depth |
| `d` | Current observation depth: structures observed per surviving candidate. Every ligand in `A` carries the same `d` |
| `d_r` | Target depth of round `r`; the depth ladder is `d_1, d_2, ...` (Eq. (3)) |
| `n_r` | Survivor count of round `r`: the number of candidates round `r` observes (Eq. (3)) |
| `η` | Pruning factor, and the growth factor of the depth ladder (`eta` in code and pseudocode) |
| `m` | ACS candidate-retention multiplier: pruning never goes below `max(k, ceil(mk))` survivors, which is `2k` at `m = 2`. Left unset it resolves to 2 with ACS and 1 without, because a stability test on `k` survivors is uninformative |
| `A` | Current candidate set (the survivors); it holds `n_r` ligands during round `r` |
| `π_i` | Ligand `i`'s own random permutation of the `M` structures: the order it observes them in; `pi_i` in code (LSS) |
| `Q_j` | The ligands of `A` that need structure `j` this round, i.e. one per-structure docking batch |
| `b_j` | Structure offset of structure `j`: its average favourability, centred over the observed structures |
| `ψ_r` | Rank stability measured at round `r`; `psi_r` in code (Eq. (4)) |
| `c` | Stability threshold; the run stops when `ψ_r >= c` |
| `L_u` | Top-`k` set of the `u`-th bootstrap resample |
| `B` | Number of bootstrap resamples per stability test |
| `u` | Resample index, `u = 1, ..., B` |

## Problem statement

Full ensemble docking performs all `N x M` dockings and completes `S`. Observation allocation
instead estimates each ligand's ensemble score from a subset of structures and uses those estimates
to decide where to dock next. One observation is one docking of one ligand against one structure,
giving one cell `S_ij`; `J_i` is the set of structures ligand `i` has observed, and `ŝ_i` is its
ensemble-score estimate from those cells.

The task is to identify the full ensemble's top-`k` set `T_k` — the `k` ligands with the smallest
full-ensemble score `s_i` — from a partially observed `S`, holding recall of `T_k` high while
minimising the computation time `t`.

The target ranking is defined over the full ensemble, not a pre-selected subset. In addition to the docking count `D`, the evaluation considers computation time `t`, which includes repeated structure-loading costs.

## Algorithm 1

```
Algorithm 1  Stage-Dock
Input : ligands [N], structures [M], top ratio x, stability threshold c;
        k_min = 20, eta = 2, B = 6
Output: top-k ligand set T_k_hat

 1: k <- min(N, max(k_min, round(xN/100)));  A <- [N];  J_i <- {} (i in [N]);  d <- 0
 2: foreach i in [N] do pi_i <- a random permutation of [M]                        # LSS
 3: for r = 1, 2, ... do
 4:     d_r <- min(2^(r-1) + 1, M)                                                 # OVS
 5:     foreach j in [M] do Q_j <- { i in A : j in pi_i[d+1 : d_r] }
 6:     foreach j with Q_j non-empty do batch-dock Q_j against j;
            update S_ij and J_i for i in Q_j
 7:     d <- d_r;  s_hat <- ESTIMATE({J_i})                                    # Eq. (2)
 8:     if d >= M then break
 9:     psi_r <- STABILITY(A, {J_i}, d, k, B)                            # ACS, Eq. (4)
10:     if psi_r >= c then break
11:     n <- min(|A|, max(2k, ceil(|A| / eta)));  A <- TOP(A, s_hat, n)            # APS + ACS floor
12: return T_k_hat <- TOP(A, s_hat, k)
```

`TOP(A, s_hat, n)` returns the `n` ligands of `A` with the smallest estimate; `ESTIMATE` is the
structure-offset-corrected mean of Eq. (2); `STABILITY` is the bootstrap test of Eq. (4). Lines 1-2
set the top-`k` size and draw each ligand's observation order. Each round then docks the survivors up
to the round's target depth and refreshes the estimate (lines 4-7), decides whether to stop (lines
8-10), and otherwise drops the worst-estimated candidates while keeping at least `2k` of them (line
11). The three stages are roles in that loop rather than fixed round ranges: the **Early Stage**
runs up to the first elimination decision, the **Middle Stage** brings the survivor count down to
`2k`, and the **Late Stage** adds depth without removing candidates. Because termination is tested
every round, a run can end in any of the three.

The stability test recomputes offsets for each resample; the elimination rule uses the estimate from the accumulated observations. The released implementation replays these observation requests on an existing matrix rather than invoking GPU batches.

## Depth ladder and survivor count — Eq. (3)

For the default setting (`η = 2`, `N >= 2k`) Eq. (3) states the two schedules in closed form:

```
n_r = max(2k, ceil(N / 2^(r-1)))          survivors observed in round r
d_r = min(2^(r-1) + 1, M)                 target depth of round r
```

OVS shifts the depth ladder by one and caps it at `M`. APS governs the halving rule, while ACS sets its lower bound to `2k` when at least that many candidates are available. The implementation exposes the growth/pruning factor `eta` and the ACS survivor-floor multiplier `m`; the default is `eta = 2, m = 2`.

## Estimator — Eq. (2)

For a fixed ligand and a depth `d` specified independently of elimination, its random permutation includes each structure with probability `d/M` in the first `d` positions. The plain sample mean has expectation `s_i` and variance `(1/d - 1/M) V_i`. This fixed-depth result does not establish unbiasedness conditional on adaptive survival or for the offset-corrected estimator.

Unbiasedness of that mean says nothing about the error on an individual ligand, though. Ligands
observe different structures, so a plain per-ligand mean would mix each ligand's score with the
difficulty of the structures it happened to draw: a ligand that drew the generally favourable
structures first is scored too well. The estimator subtracts a per-structure offset first.

```
J_i = { j : cell (i, j) observed }     structures observed for ligand i
I_j = { i : cell (i, j) observed }     ligands that observed structure j
Q   = { j : I_j is non-empty }         structures observed by at least one ligand

mu_j    = (1 / |I_j|) * sum_{i in I_j} S_ij                        for j in Q
b_j     = mu_j - (1 / |Q|) * sum_{j' in Q} mu_j'                   for j in Q;  b_j = 0 otherwise
s_hat_i = (1 / |J_i|) * sum_{j in J_i} (S_ij - b_j)                for J_i non-empty
s_hat_i = +infinity                                                 for J_i empty
```

The offsets are centred over the **observed** structures only, so `s_hat` stays on the same scale as
`s_i`, and a ligand that has not been observed sorts last. They are computed from scores already in
hand, so the correction costs no docking. Once a surviving ligand has been observed against all `M`
structures the offsets over its row sum to zero, and `s_hat_i = s_i` exactly.

### Scope of each sum

The two index sets above range over different populations, and the difference is deliberate.

| Set | Ranges over | Used for |
|---|---|---|
| `I_j` | **every** ligand that has observed structure `j`, survivors and eliminated ligands alike | the offset `b_j` |
| `J_i` | only ligand `i`'s own observed structures | that ligand's estimate `s_hat_i` |
| `Q` | structures observed by at least one ligand | the centring constant |

An offset is a property of a structure, not of a candidate, so every score ever taken against
structure `j` is evidence about `b_j`, including scores of ligands the Aggressive Pruning Strategy
has already removed. The implementation therefore keeps the full observation mask rather than the
survivor submatrix, and `b_j` is the mean of column `j` over that mask. A ligand's own estimate, by
contrast, averages only its own cells: no other ligand's score enters `s_hat_i` except through the
offsets.

Two consequences follow. The offsets are estimated from a growing and increasingly uneven sample —
early rounds contribute many ligands at shallow depth, later rounds few ligands at great depth — so
`b_j` is not an average over a fixed design. And because survival depends on the estimate, the
ligands contributing to `b_j` at depth `d` are not a uniform sample of the library. The departure of
these offsets from the full-depth offsets is measured in
[SUPPLEMENTARY.md §1](SUPPLEMENTARY.md#1-structure-offset-drift-analysis).

The resampling of Eq. (4) uses a different scope again: it re-estimates offsets from the resampled
observations of survivors alone, described below.

## Adaptive Cap Strategy: candidate retention and rank stability — Eq. (4)

ACS combines two coupled decisions: retain at least `2k` candidates when available, and continue observing until resampled top-`k` stability reaches `c` or full depth `M` is reached. If only `k` candidates remain, top-`k` set membership cannot change, making a stability test on that set uninformative. The retained candidate pool allows competing ligands to enter or leave the estimated top-`k` set as new observations arrive. APS applies the halving rule subject to this floor.

```
psi_r = (2 / (B * (B - 1))) * sum over pairs u < u' of  |L_u  intersect  L_u'| / k
```

`ψ_r` is the mean pairwise overlap of the `B` resampled top-`k` sets, in `[0, 1]`: it is 1 when
every resample returns the same top-`k` set and falls as the sets disagree. It measures consistency
with the evidence already collected, not agreement with the unknown `T_k`.

### What a resample is

For each surviving ligand independently, one resample draws `d` positions uniformly **with
replacement** from the `d` structures that ligand has already observed, where `d` is the current
observation depth. Concretely, for resample `u`:

```
for each surviving ligand i:
    draw d indices with replacement from J_i            |J_i| = d
    R_iu = the SET of structures drawn                  duplicates collapse, so |R_iu| <= d
b_j^(u)     re-estimated by Eq. (2) over { (i, j) : j in R_iu, i surviving }
s_hat_i^(u) = (1 / |R_iu|) * sum_{j in R_iu} (S_ij - b_j^(u))
L_u         = top-k of s_hat^(u); a non-survivor has no draw, so it is +inf
                  and sorts last, leaving L_u a subset of the survivors
```

Three properties of this definition matter.

**It consumes no observation budget.** Every drawn cell is one the run has already paid for. The
draw is written into a scratch mask local to the stability test and never reaches the run's own
observation mask or its docking counter, so a stability test at any `B` costs zero dockings. Its
cost is CPU only and is no part of the docking time; within the CPU evaluation it is the
dominant term, 69 % of it at `B` = 4, 77 % at the default `B` = 6 and 97 % at `B` = 50.

It is not, however, free of side effects on the run. The resamples are drawn from the same seeded
generator as the permutation, after that permutation has been drawn, so raising or lowering `B`
consumes the stream differently and shifts every subsequent resample. The observation paths are
unaffected, but the stopping depth can move, so a change in `B` and a change in the realised stream
enter the sweep in [SUPPLEMENTARY.md §3](SUPPLEMENTARY.md#3-sensitivity-to-the-number-of-resamples)
together.

**Duplicates are dropped, not weighted.** `R_iu` is a set, so a structure drawn twice contributes
once to both the offset re-estimation and the mean. The expected number of distinct structures after
drawing `d` of `d` with replacement is `d·(1 - (1 - 1/d)^d)`. That count grows with `d`, from
`1.5` at `d` = 2 to `162.6` at `d` = 257, while the fraction it keeps falls from `0.75`
towards `1 - 1/e ≈ 0.632`; the measured counts match the closed form to four or five
significant digits at every rung. The alternative — keeping duplicates and weighting each cell by
its multiplicity — is a different estimator of the same quantity and is measured against this one
in [SUPPLEMENTARY.md §2](SUPPLEMENTARY.md#2-comparison-of-resampling-schemes).

**The offsets are re-estimated inside each resample, from survivors only.** `b_j^(u)` is computed
from the resampled cells of the surviving ligands, not from the run's accumulated mask and not from
eliminated ligands. This is the one place where the offset scope differs from Eq. (2) as the
elimination rule applies it, and it is deliberate: the test asks how stable the top-`k` set is under
re-drawing the evidence that the *current candidates* carry.

## Stage-adaptive walkthrough

<img width="900" src="assets/figure2-stage-adaptive-example.png" alt="Stage-adaptive walkthrough: depth grows along the ladder 2, 3, 5, 9, 17, 33 while the candidate set halves to the 2k floor, and the run stops when rank stability reaches the threshold." />

The example has `N = 64`, `k = 2`. The depth ladder is 2, 3, 5, 9, 17, 33; the candidate set is halved to four before the late stage. The search stops when stability reaches the threshold.

<img width="900" src="assets/figure2-stage-adaptive-example-abridged.png" alt="Abridged walkthrough: the same run drawn as a single panel, from the input score matrix through the six rounds to the output top-k set." />

The abridged drawing of the same run. It carries the same ladder, the same rounds and the same stopping point in one panel.

## Pseudocode to implementation

The line numbers are Algorithm 1's own, and they are the numbers the source docstrings cite.

| Algorithm 1 | What it does | Implementation |
|---|---|---|
| line 1 | top-`k` size from the top ratio | `Task.k` in `src/stagedock/data.py`; `Task.truth` is `T_k`, `Task.full` is the full-ensemble score `s_i`, Eq. (1) |
| line 1 | candidate set and depth | `stage_dock` in `src/stagedock/core.py` (`alive`, `depth`) |
| line 2 | LSS per-ligand structure order | `stage_dock`: a per-ligand permutation drawn from `np.random.default_rng(seed)` |
| line 4 | OVS depth ladder, Eq. (3) | `depth_ladder(warmup=1, eta=eta, cap=M, extra=[1])` in `src/stagedock/schedule.py` |
| lines 5-6 | per-structure batches and the observation | `stage_dock`: the observation mask, `Result.dockings`, `Result.dockings_per_ligand` |
| line 7 | debiased estimate, Eq. (2) | `debias_mean(S, mask)` in `src/stagedock/estimator.py`; `Result.depth` is the depth it was taken at |
| line 8 | depth cap terminates the run | `Result.stop_reason == "depth=M"` |
| lines 9-10 | ACS stability gate, Eq. (4) | `rank_stability(S, perm, alive, depth, k, B, rng)` in `src/stagedock/stability.py`; `Result.stop_reason == "stability>=c"` |
| line 11 | APS cut, Eq. (3), with ACS floor `2k` | `stage_dock`; `Result.rounds` counts the cuts actually taken and `Result.n_survivors` is the final candidate count |
| line 12 | output | `Result.selected` (indices into the ligand list), `Result.est` |

`rank_stability` is given the per-ligand structure order `perm` and the depth rather than `{J_i}`
itself; for a surviving ligand the two carry the same information, since `J_i` is the first `depth`
entries of `perm[i]`.

Recall, Spearman ρ and Kendall τ are not part of Algorithm 1; they are computed afterwards by
`evaluate(task, est, selected)` in `src/stagedock/metrics.py`.

## Implementation notes

- `load_task` applies the score-matrix QC rule described in [data/README.md](../data/README.md) before evaluation.
- `stage_dock` retains all previously observed scores, including those of eliminated ligands, for computing structure offsets. The resampling test instead uses only the resampled observations of survivors.
- The stability test is evaluated at depths of at least two, before pruning; reaching `M` terminates the search without another stability test.
- The output is selected from surviving candidates. Eliminations are irreversible, even when the remaining candidates reach depth `M`. `Result.rounds` counts elimination rounds, not all observation rounds.
- One seeded NumPy random generator supplies the permutations and stability resamples. The final candidate ranking uses `argsort`; predicted ranks for evaluation use a stable sort.
- In the reported ablation, ACS is removed as a complete policy: the survivor floor becomes `k` and the stability test is replaced by termination at `k` survivors or depth `M`. The optional `--m 2 --m-no-cap 2` setting retains the pool to examine the stopping component separately.
- A round docks before it tests, so the order within a round is: dock to `d_r`, test depth `M`, test the candidate count, test stability, prune. A run without ACS therefore does not end at the moment pruning reaches `k`; the next round observes those `k` survivors one rung deeper and the run ends after that rung, with `stop_reason = "alive<=k"`. On the bundled `partial/out/bclxl` subset (`N` = 300, `M` = 32, `k` = 20) the floor binds after the depth-9 rung and the run ends after the depth-17 rung with 20 survivors.

## Parameters

| Parameter | Default | Meaning |
|---|---:|---|
| `x` | 1.0 % | Top ratio |
| `k_min` | 20 | Minimum top-set size, capped at `N` |
| `c` | 0.94 | Stability threshold |
| `eta` | 2 | Pruning and depth growth factor |
| `m` | 2 with ACS, 1 without | ACS survivor-floor multiplier; an explicit value overrides both |
| `B` | 6 | Resamples per stability test (stability is 0 for `B = 1`) |

The algorithm uses no fixed docking budget; the realized stopping depth and reason are stored in `Result.depth` and `Result.stop_reason`.

## Baseline implementations

The comparison methods operate on the same score matrices and reference ranking. Each method uses its own intermediate allocation and elimination rules. Standalone SH uses the plain observed mean for elimination; Stage-Dock uses the corrected estimate in Eq. (2).

Hyperband is adapted to ensemble docking. The one-bracket configuration uses `(warmup, eta) = (1, 3)`; the two-bracket configuration uses `(1, 2)` and `(2, 2)`, a depth cap of `max(2, round(0.94M))`, and a survivor floor of `round(1.1k)`. Each bracket starts with all ligands and a separate observation mask, using the same seeded structure order. Docking costs are summed across bracket runs without inter-bracket caching; the final estimate uses the union of their observation masks. These are the settings of the released implementation.

LUCB uses the boundary-based selection rule with a total docking budget of `bN`, its own confidence interval, and a batch size of 1,500 in the full-benchmark configuration. By default, fully observed ligands are excluded after selecting boundary candidates; the run stops when the budget is reached or no selected candidate can be observed. The optional `exhaust_fix=True` setting excludes fully observed ligands before boundary selection.

The reduced-ensemble methods accept a supplied structure-distance matrix. Without it, the release uses `1 - corr` between score columns; this uses all score columns as a retrospective surrogate. The stratified baseline also uses uncharged pilot scores. See [partial/README.md](../partial/README.md) for the subset-specific protocol.
