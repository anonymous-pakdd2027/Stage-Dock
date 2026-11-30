# Dataset

This file documents how the 14-target ensemble-docking benchmark reported in
[docs/RESULTS.md](../docs/RESULTS.md) was collected, selected, preprocessed and
quality-controlled, and lists the receptor and ligand identifiers that can be disclosed.

- Matrix file format, directory layout and the loader's quality-control rule: [data/README.md](README.md).
- Docking pipeline for the smaller subset shipped with this repository: [partial/README.md](../partial/README.md).
- Engine, scoring function, search mode, pose count and the GPU configuration used for timing: the Protocol section of [docs/RESULTS.md](../docs/RESULTS.md).

The benchmark comprises **14 targets, 121,754 ligands and 3,312 receptor structures**, i.e.
**21,850,965 ligand–structure pairs** per campaign. Their dimensions, data sources,
selection criteria and preparation conditions are recorded below. What this repository
ships is listed in §6.

## 1. Public data sources

| Source | What it supplied | Link |
|---|---|---|
| RCSB Protein Data Bank | every receptor structure, and the Chemical Component Dictionary templates used for the pose-recovery gate | <https://www.rcsb.org/> |
| ZINC20 | neutral screening libraries for 10 targets | <https://zinc20.docking.org/> |
| ChEMBL | actives and the decoy background for `inha` | <https://www.ebi.ac.uk/chembl/> |
| DUD-E | ligand sets for `hs90a` and `mk14` | <https://dude.docking.org/> |
| LIT-PCBA | ligand set for `esr1` | <https://drugdesign.unistra.fr/LIT-PCBA/> |

Public, unauthenticated web endpoints used during preparation:

| Purpose | Endpoint |
|---|---|
| Structure search | `https://search.rcsb.org/rcsbsearch/v2/query` |
| Structure download | `https://files.rcsb.org/download/<PDB_ID>.pdb`, `.cif` |
| Ligand templates | `https://files.rcsb.org/ligands/download/<CCD_ID>_ideal.sdf`, `<CCD_ID>.cif` |
| Reference sequences | `https://rest.uniprot.org/uniprotkb/<ACCESSION>.fasta` |
| Activity data | `https://www.ebi.ac.uk/chembl/api/data/activity.json` |

Each source carries its own terms of use; this repository redistributes only the small subset
under `partial/inputs/`.

## 2. Per-target composition

Targets are ordered by ensemble size, as in Table 4 of [docs/RESULTS.md](../docs/RESULTS.md).
`M` and `N` are the dimensions of the evaluated score matrix; `N` is the post-quality-control
ligand count.

| Target | Protein | UniProt | M | N | N × M | Ligand source | Docking-ready library |
|---|---|---|---:|---:|---:|---|---:|
| bclxl | BCL2L1 (Bcl-xL) | Q07817 | 53 | 24,581 | 1,302,793 | ZINC20 | 24,674 |
| keap1 | KEAP1 | Q14145 | 63 | 6,000 | 378,000 | ZINC20 | 6,000 |
| mcl1 | MCL1 | Q07820 | 73 | 24,561 | 1,792,953 | ZINC20 | 24,674 |
| mdm2 | MDM2 | Q00987 | 79 | 6,000 | 474,000 | ZINC20 | 6,000 |
| inha | inhA, *M. tuberculosis* enoyl-ACP reductase | P9WGR1 | 91 | 8,007 | 728,637 | ChEMBL | 8,007 |
| tp53 | TP53 | P04637 | 180 | 5,999 | 1,079,820 | ZINC20 | 6,000 |
| bcl6 | BCL6 | P41182 | 208 | 6,000 | 1,248,000 | ZINC20 | 6,000 |
| mk14 | MAPK14 (p38α) | Q16539 | 241 | 7,997 | 1,927,277 | DUD-E | 7,997 |
| esr1 | ESR1 | P03372 | 293 | 3,701 | 1,084,393 | LIT-PCBA | 3,866 |
| hs90a | HSP90AA1 | P07900 | 320 | 4,935 | 1,579,200 | DUD-E | 4,935 |
| bace1 | BACE1 | P56817 | 374 | 5,974 | 2,234,276 | ZINC20 | 6,000 |
| kras | KRAS | P01116 | 384 | 5,999 | 2,303,616 | ZINC20 | 6,000 |
| brd4 | BRD4 | O60885 | 458 | 6,000 | 2,748,000 | ZINC20 | 6,000 |
| ywhas | SFN (14-3-3σ) | P31947 | 495 | 6,000 | 2,970,000 | ZINC20 | 6,000 |
| **Total** | | | **3,312** | **121,754** | **21,850,965** | | |

**Evaluated ensemble.** `M` is the number of structures in the evaluated matrix. On four
targets the docking campaign covered more structures than `M` (keap1 64, tp53 181, kras 438,
ywhas 497), and the evaluated ensemble is the subset of those columns that also has a
pocket-RMSD representation, so that the reduced-ensemble baselines and the
observation-allocation methods see the same structures. The remaining ten targets lost no
structure. The macro-average full-ensemble depth quoted as the reference row of Table 1
(3,312 / 14 = 236.57 dockings per ligand) is computed on this basis.

**Library and matrix sizes differ.** The "docking-ready library" column is the number of
prepared ligand files, also recorded per target in `partial/inputs/manifest.json`. Ligands for
which the campaign did not return a complete set of scores do not appear as matrix rows. For
`esr1` the whole difference is produced by the loader's row-completeness rule
(3,866 → 3,701, see §5.1); for `bace1`, `bclxl`, `kras`, `mcl1` and `tp53` the shortfall
precedes the matrix. `bclxl` and `mcl1` draw from the same 25,000-compound ZINC20 library,
of which 24,674 compounds were prepared successfully.

**Receptor identifiers.** The complete, ordered PDB ID list of every evaluated ensemble is in
[Appendix A](#appendix-a-receptor-pdb-identifiers). The 32-structure lists shipped at
`partial/inputs/<target>/structures.txt` are exactly the entries of those lists at the 32
evenly spaced indices `round(linspace(0, M-1, 32))`, so the subset is reconstructible from
Appendix A without further information.

## 3. Receptor collection, selection and preparation

1. **Candidate entries.** For each target's UniProt accession, the RCSB Search API was queried
   for polymer entities that map to that accession, requiring: experimental method
   `X-RAY DIFFRACTION`; combined resolution ≤ 2.8 Å; at least one non-polymer entity present
   (i.e. a ligand-bound structure); and a sample sequence length ≥ 70 residues for the entity
   carrying the accession. The length condition is applied at entity level to exclude entries
   in which the target appears only as a short peptide inside a complex. Results were sorted by
   resolution, ascending, and reduced to unique PDB entry IDs.
2. **Download.** Entries were fetched in PDB format, falling back to mmCIF plus conversion when
   RCSB publishes no PDB-format file for an entry. Without the fallback, recently deposited
   entries are silently lost and the ensemble is roughly halved for some targets.
3. **Chain selection.** For each entry, the polymer chain with the highest sequence identity to
   the UniProt reference sequence was selected, with length used only to break ties. Identity
   below 0.60 rejected the entry. Selecting by chain length instead picks up complex partners,
   and multiplying identity by coverage rejects correct structures of proteins whose mature
   form is a small part of a long reference sequence.
4. **Residue mapping.** Structure residues were mapped to reference-sequence positions through
   the alignment CIGAR string, so that insertions and deletions are attributed to the correct
   sequence. Entries with fewer than 60 mapped Cα positions were rejected.
5. **Domain consistency.** The reference structure is the one that overlaps the largest number
   of other structures, which selects the dominant domain rather than a rare multi-domain
   entry. Structures sharing fewer than 60 % of the reference's mapped positions were dropped.
6. **Superposition.** Alignment positions are those present in at least 85 % of the retained
   structures. Superposition is an iteratively trimmed Kabsch fit (20 % trimmed, three
   iterations) on those Cα atoms, so that mobile loops do not dominate the fit. Alternative
   conformations were removed before fitting. The aligned coordinates of every structure were
   written out and are the input to receptor preparation.
7. **Pocket definition.** Crystal-ligand centroids from all aligned structures were clustered
   with DBSCAN (eps 7 Å, min_samples 3). Waters, ions, and a curated list of crystallisation
   additives, buffers, glycans and cofactors were excluded, as were fragments with fewer than
   10 heavy atoms. The main site is the largest cluster that is buried in the protein, defined
   as having at least 10 reference Cα atoms within 10 Å of the cluster centre; this avoids
   selecting a surface cluster of additives.
8. **Docking box.** One box per target: the axis-aligned bounding box of the main-site crystal
   ligand centroids, padded by 6 Å. The same box is used for every structure of that target and
   for the pose-recovery gate. The box files shipped at `partial/inputs/<target>/box.json` are
   byte-identical to the boxes used for the full campaign; box side lengths are rounded to one
   decimal place when passed to the engine.
9. **Receptor files.** Ligands and waters were removed from each aligned structure, which was
   then converted to a rigid-receptor PDBQT with hydrogens added at pH 7.4. No other
   protonation or charge modelling was applied, and no side chain was repacked or minimised.
10. **Exclusions.** Entries failing steps 3–6, and structures that could not be aligned
    adequately or that produced abnormal docking scores, were excluded. No structure clustering
    or redundancy filtering was applied: the whole aligned set entered the docking campaign.
    For ten of the fourteen targets the matrix column count equals the aligned structure count.

## 4. Ligand libraries, selection and preparation

### ZINC20 (bclxl, keap1, mcl1, mdm2, tp53, bcl6, bace1, kras, brd4, ywhas)

A single neutral ZINC20 screening library of 6,000 compounds was reused unchanged across eight
of these targets, so that comparisons are not confounded by library composition. `bclxl` and
`mcl1` use a 25,000-compound ZINC20 library instead, again identical between the two targets.
These libraries carry no activity annotation; source identifiers are ZINC20 compound numbers.

### ChEMBL (inha)

`inha` has no DUD-E or DEKOIS set, so actives and decoys were constructed following the
published DUD-E procedure, with no chemical judgement added:

- **Actives**: ChEMBL target `CHEMBL1849`, binding assays (`assay_type = B`), standard relation
  `=`, standard type in {IC50, Ki, Kd, EC50}, a pChEMBL value present, aggregated to one record
  per compound by median pChEMBL. 356 compounds had reported activity; the 163 with
  pChEMBL ≥ 6 (IC50 ≤ 1 µM) were taken as actives.
- **Decoy background**: the full ChEMBL 37 compound set, excluding all 356 compounds with any
  reported InhA activity and excluding duplicate InChIKeys.
- **Property matching**: nearest neighbour in z-scaled space over six descriptors (molecular
  weight, cLogP, rotatable bonds, hydrogen-bond donors, hydrogen-bond acceptors and formal
  charge), restricted to compounds with 8–60 heavy atoms.
- **Topological dissimilarity**: maximum ECFP4 (Morgan, radius 2, 2,048 bits) Tanimoto
  similarity to every active below 0.25.
- **Count**: 50 decoys per active, giving 8,150 decoys and 8,313 compounds in total; 8,007
  survived ligand preparation.

Source identifiers are ChEMBL compound IDs for both actives and decoys.

### DUD-E (hs90a, mk14)

The DUD-E `actives_final.ism` and `decoys_final.ism` files for each target were read and
standardised identically: the largest fragment of each molecule was kept (desalting), molecules
with fewer than 8 heavy atoms were dropped, and records were deduplicated on canonical SMILES.
This yielded 4,937 compounds for `hs90a` (88 actives, 4,849 decoys, from 88 and 4,850 source
records) and 8,000 for `mk14` (578 actives, 7,422 decoys). Source identifiers are the
identifiers given in the DUD-E files: ChEMBL IDs for `mk14` actives, and DUD-E's own numeric
and `C`-prefixed identifiers elsewhere.

### LIT-PCBA (esr1)

The LIT-PCBA `ESR1_ant` actives (102 records) and inactives (4,948 records) were read and
standardised as above. LIT-PCBA lists some compounds more than once and some in both the active
and the inactive file; compounds with conflicting labels were removed outright rather than
assigned to one side. 3,868 unique compounds remained (79 actives, 3,789 inactives), of which
3,866 were prepared for docking. No subsampling was applied, since the inactive set is smaller
than the subsampling threshold. Source identifiers are the compound numbers given in the
LIT-PCBA files.

### Common 3D preparation

Every library was prepared by the same route, from SMILES only:

1. Parse SMILES, add explicit hydrogens.
2. Embed one conformer with ETKDGv3 under a fixed random seed; on failure, retry with random
   starting coordinates; on a second failure, drop the compound.
3. Optimise with MMFF94, up to 500 iterations; a failed optimisation is tolerated.
4. Write a PDBQT with Meeko. If the result contains macrocycle glue atoms (`CG*`, `G<digit>`),
   the molecule is re-prepared with rigid macrocycles. Glue atoms are not rejected by the
   engine but produce grossly wrong affinities, which would contaminate the top of the ranking.
5. Quarantine and exclude any remaining ligand whose PDBQT contains a glue atom or an atom type
   outside the supported AutoDock set. Unsupported elements such as boron and silicon abort an
   entire GPU batch rather than failing individually, so they must be removed before docking.

Exactly one conformer per ligand enters the campaign, and the same ligand file is used against
every structure of a target. The ligand files shipped in `partial/inputs/<target>/ligands.tar.gz`
are byte-identical to the files used in the full campaign.

### Activity labels are not used

The reference answer of this benchmark is the top-`x` % of the library by mean full-ensemble
docking score, not experimental activity. Activity labels therefore play no part in any reported
metric, and the ligand tables shipped in `partial/inputs/<target>/ligands.csv` carry only
`ligand_id`, `source_id` and `smiles`. The active/decoy counts above are given to describe
library composition, not as an evaluation target.

## 5. Quality control

### 5.1 Score window and row completeness

The quality-control window is defined once, as

```python
SCORE_MIN, SCORE_MAX = -20.0, 0.0   # kcal/mol
```

in `src/stagedock/data.py`, and the loader applies it as

```python
kept = frame.mask((frame < SCORE_MIN) | (frame > SCORE_MAX)).dropna()
```

A cell strictly below −20.0 or strictly above 0.0 kcal/mol is masked to missing; the interval is
closed, so exactly −20.0 and exactly 0.0 are retained. Any ligand whose row then contains a
missing value, whether masked by the window or absent from the campaign, is dropped in full,
which is what keeps the matrix rectangular. `N` is the count after this rule, and the retained
matrix defines the full-ensemble reference `s_i`. This is retrospective matrix-level filtering
applied before evaluation; it is not a missing-score policy for an incomplete matrix.
`partial/assemble.py` applies the same two constants when assembling the subset matrices.

Measured effect on the delivered benchmark:

- The window removes nothing. Every score in all fourteen matrices lies inside the interval; the
  observed range across the benchmark is −15.435 to −0.001 kcal/mol.
- Row completeness removes ligands on one target only. `esr1` has 7,269 missing cells out of
  3,866 × 293, and 165 of its ligands lack a complete row, giving `N` = 3,701. The other
  thirteen targets lose no ligand at load time.

### 5.2 Structure-level exclusions

Structures that survived sequence, domain and alignment filtering but could not be placed
consistently in the common docking box, or that produced abnormal docking scores, were excluded
before the campaign. These exclusions are per target and are already reflected in the Appendix A
lists and in `M`.

### 5.3 Pose-recovery gate

Each target's own crystal ligands were redocked into their own receptors to check that the
pocket definition and box are usable for that target:

1. The crystal ligand of each structure was extracted in the aligned coordinate frame, and bond
   orders were assigned from the RCSB Chemical Component Dictionary entry for that ligand code.
2. Two files were produced per ligand: the crystal pose, used only as the RMSD reference, and a
   fresh ETKDG conformer, used as the docking input. The crystal conformer is never fed back as
   input, which would make self-docking unfairly easy.
3. Redocking used the target's own box and the same engine settings as the campaign (nine
   output poses, `balance` search mode, fixed engine seed).
4. Symmetry-corrected best-RMS values were computed against the crystal pose for every output
   pose. The reported rate is the fraction of structures whose **top-ranked** pose is within
   2 Å.

All 14 targets were measured, with 27 to 332 evaluable crystal-ligand pairs per target. The rate
is reported both over all evaluable crystal ligands (14.8 % to 95.1 %) and restricted to the
applicability domain of the screening libraries, defined as crystal ligands with at most 8
rotatable bonds (42.5 % to 95.1 %). The restriction matters because crystal ligands are larger
and more flexible than the screened compounds: for `bclxl` the crystal ligands have a median of
11 rotatable bonds against roughly 6 for the library, so the unrestricted rate evaluates the
pipeline in a size regime it was never used in.

### 5.4 Scoring-function cross-check

All fourteen full ensembles were redocked with a second scoring function (Vinardo) on the same
structures, ligands, boxes and engine settings, to measure how much the reference set depends on
the scoring function. The top-1 % sets selected by the two functions overlap by **0.364 to
0.598, mean 0.493**, across the fourteen targets. For `inha` the comparison is restricted to the
7,673 ligands that pass quality control under both functions. The window in §5.1 cannot be
transferred to the second function unchanged, because it assigns positive scores to unfavourable
poses often enough that treating them as missing would discard most ligands; only numerically
broken values were filtered there.

### 5.5 Replicate campaign and run-to-run variability

The full ensemble was docked a second time, independently, for all fourteen targets, and the
agreement between the two campaigns' top-1 % sets is reported in the Protocol section of
[docs/RESULTS.md](../docs/RESULTS.md). The §5.1 rule is applied per campaign, so the surviving
ligand count differs slightly between the two.

Docking scores are not bit-reproducible on GPU: repeated runs of the same receptor–ligand set
with the same engine seed give different scores, and so do runs at different batch sizes.
Table 13 of [docs/RESULTS.md](../docs/RESULTS.md) quantifies this. A reader rebuilding any
matrix should expect small per-cell differences and a correspondingly shifted reference set, and
should not expect to reproduce published numbers cell for cell.

## 6. Reproducibility

**What can be rerun from this repository as shipped.** `partial/` contains, per target, 32
pocket-aligned receptor PDBQT files, 300 ligand PDBQT files, the ligand table with source
identifiers and SMILES, the structure list in matrix-column order, and the target's docking
box. That is about 24 MB in total and 134,400 ligand–structure pairs before quality
control, roughly 0.6 % of one campaign. The receptor files, ligand files and boxes are
byte-identical to the corresponding campaign inputs; only the counts are reduced. `partial/dock.py` fixes the
score-defining constants (nine poses, `balance` search mode, Vina scoring, engine seed 42) and
takes each pair's score from the first `REMARK VINA RESULT` entry rather than averaging poses,
which is the convention used throughout. `partial/assemble.py` applies §5.1 and
writes `score_matrix.csv.gz` plus `structures.txt`; `partial/verify.py` then runs the
comparison and sensitivity analyses on CPU. Uni-Dock 1.1.2 and one CUDA GPU are needed for
docking;
everything after it is CPU-only. At `x` = 1 % the subset is small enough that `k_min` = 20
binds, so the realised selection ratio is not 1 % there, unlike the benchmark, where
`k_min` binds on none of the fourteen targets.

**What the reported analyses need.** Every number in [docs/RESULTS.md](../docs/RESULTS.md)
and [docs/SUPPLEMENTARY.md](../docs/SUPPLEMENTARY.md) is computed on the 14 benchmark score
matrices described above. The subset differs from them in ensemble size, library size and
selection ratio. The evaluation scripts run on any matrices placed under `data/<target>/`
in the schema of [data/README.md](README.md), reading `N` and `M` from the files.

**Cost of building them.** One campaign is 21,850,965 dockings. Table 1 of
[docs/RESULTS.md](../docs/RESULTS.md) reports full-ensemble docking at 117.4 h of computation
time on the four-GPU configuration described there, and the campaign was run twice. The
resulting matrices are about 150 MB as uncompressed CSV, substantially less when gzipped.
Collecting and preparing the receptors additionally requires downloading between 67 and 570
candidate PDB entries per target before the filters of §3 reduce them to the 53–495 structures
listed in Appendix A.

**Reference-set limitations.** The reference ranking is itself a docking result. It shifts
between campaigns (§5.5) and between scoring functions (§5.4), and recovering it is not the
same problem as identifying experimentally active ligands (§4). See the Scope and limitations
section of [docs/RESULTS.md](../docs/RESULTS.md).

## Appendix A. Receptor PDB identifiers

The complete evaluated ensemble of each target, in matrix-column order. All entries are RCSB PDB
IDs and can be retrieved from <https://files.rcsb.org/download/>. Counts match `M` in §2 and
sum to 3,312.

**bclxl** (53)

```
2YQ6 2YQ7 2YXJ 3FDM 3INQ 3IO8 3QKD 3R85 3SP7 3SPF 3ZLN 3ZLO 3ZLR 4A1U 4BPK 4C52
4C5D 4CIN 4EHR 4IEH 4QVE 4QVX 4TUH 4Z9V 5FMJ 5FMK 5VX3 6DCO 6O0K 6O0L 6O0M 6O0O
6O0P 6UVC 6UVD 6UVG 6UVH 6VWC 6YLI 7CA4 7JGV 7JGW 7Y8D 7YAA 9AQZ 9HPS 9IGD 9IGE
9IGF 9IGG 9IGH 9O14 9O16
```

**keap1** (63)

```
3VNG 3VNH 3ZGC 3ZGD 4IFN 4IN4 4IQK 4L7B 4L7C 4L7D 4N1B 4XMB 5WFL 5WFV 5WG1 5WHL
5WHO 5WIY 5X54 6HWS 6SP1 6SP4 6T7V 6T7Z 6TYM 6TYP 6UF0 6V6Z 6Z6A 7K29 7K2C 7K2N
7K2R 7Q5H 7Q6Q 7Q6S 7Q8R 7Q96 7XM2 7XM3 7XM4 7XM5 7XOT 8IVG 8IVR 8IXS 8PKU 8PKV
8PKW 8PKX 8XGK 8XGV 9IH9 9KVW 9LH1 9M24 9QBS 9QBT 9QDU 9R1C 9R1I 9R1Z 9VD2
```

**mcl1** (73)

```
2NL9 2PQK 3D7V 3IO9 3KJ0 3KJ1 3KJ2 3KZ0 3PK1 3WIX 3WIY 4BPI 4BPJ 4HW2 4WMR 4ZBF
4ZBI 5C3F 5FC4 5FDO 5IEZ 5IF4 5KU9 5MES 5UUM 5VKC 5W89 5W8F 6B4L 6B4U 6BW2 6FS0
6FS1 6FS2 6MBD 6MBE 6NE5 6O6F 6O6G 6OQB 6OQC 6OQD 6OQN 6P3P 6QB4 6QFC 6QFI 6QFM
6QFQ 6QYP 6QZ5 6QZ6 6QZ8 6QZB 6U63 6U64 6U67 6UAB 6UD2 6UDI 6UDT 6UDU 6UDV 6UDX
6UDY 6YBG 7NB4 8AV9 8VJP 8Y1Y 9EFJ 9I85 9PW6
```

**mdm2** (79)

```
1T4E 1T4F 2AXI 3EQS 3IUX 3JZK 3JZS 3LBK 3LBL 3LNJ 3LNZ 3TPX 3TU1 3V3B 3VZV 3W69
4ERE 4ERF 4HFZ 4HG7 4JV7 4JV9 4JVE 4JVR 4JWR 4MDN 4MDQ 4OAS 4OBA 4ODF 4OGN 4OGT
4OGV 4OQ3 4QO4 4QOC 4ZFI 4ZYF 4ZYI 5AFG 5C5A 5LAV 5LAW 5LAZ 5LN2 5OAI 5OC8 5TRF
5UMM 5Z02 5ZXF 6GGN 6H22 6I29 6I3S 6Q9H 6Q9L 6T2D 6T2F 6Y4Q 7BIR 7BIT 7BIV 7BJ0
7BJ6 7BMG 7KJM 7NA3 7NA4 7NUS 7QDQ 8AEU 8F0Z 8F10 8F12 8F13 8J81 8PWC 9CDZ
```

**inha** (91)

```
1BVR 1ENY 1ENZ 1P44 1P45 2AQ8 2AQH 2AQI 2AQK 2B35 2B36 2B37 2H9I 2NSD 2X22 2X23
3FNE 3FNF 3FNG 3FNH 3OEW 3OEY 3OF2 4BGI 4BII 4BQP 4BQR 4COD 4D0R 4D0S 4DQU 4DRE
4DTI 4OHU 4OIM 4OXK 4OXN 4OXY 4OYR 4QXM 4R9R 4R9S 4TRN 4TRO 4TZK 4TZT 4U0J 4U0K
4UVD 4UVE 4UVG 4UVH 4UVI 5COQ 5CP8 5CPB 5G0S 5G0T 5G0U 5G0V 5G0W 5JFO 5MTQ 5MTR
5OIC 5OIF 5OIL 5OIM 5OIN 5OIO 5OIP 5OIQ 5OIR 5OIS 5OIT 5UGS 5UGT 5UGU 6EP8 6R9W
6SQ5 6SQ7 6SQ9 6SQB 6SQD 6SQL 6YUU 7E48 8OTL 8OTM 8OTN
```

**tp53** (180)

```
1GZH 1KZY 1TSR 1TUP 1UOL 1YCS 2AC0 2ADY 2AHI 2ATA 2BIM 2BIN 2BIO 2BIP 2BIQ 2J1W
2J1X 2J1Y 2J1Z 2J20 2J21 2OCJ 2PCX 2VUK 2WGX 2X0U 2X0V 2X0W 2XWR 2YBG 3D05 3D06
3D07 3D08 3D09 3D0A 3IGK 3IGL 3KMD 3KZ8 3Q01 3Q05 3TS8 3ZME 4AGL 4AGM 4AGN 4AGO
4AGP 4AGQ 4HJE 4IBQ 4IBS 4IBT 4IBU 4IBV 4IBW 4IBY 4IBZ 4IJT 4KVP 4LO9 4LOE 4LOF
4MZI 4QO1 4XR8 5A7B 5AB9 5ABA 5AOI 5AOJ 5AOK 5AOL 5AOM 5BUA 5G4M 5G4N 5G4O 5LAP
5MCT 5MCU 5MCV 5MCW 5MF7 5MG7 5O1A 5O1B 5O1C 5O1D 5O1E 5O1F 5O1G 5O1H 5O1I 6FF9
6FJ5 6GGA 6GGB 6GGC 6GGD 6GGE 6GGF 6LHD 6SHZ 6SI0 6SI1 6SI2 6SI3 6SI4 6SL6 6ZNC
7B46 7B47 7B48 7B49 7B4A 7B4B 7B4C 7B4D 7B4E 7B4F 7B4G 7B4H 7B4N 7DHY 7DHZ 7DVD
7EAX 7EDS 7V97 7YGI 8A31 8A32 8A92 8CG7 8DC4 8DC6 8DC7 8DC8 8E7A 8E7B 8HLL 8HLM
8HLN 8QWK 8QWL 8QWM 8QWN 8QWO 8QWP 8RBA 8RBB 8RBC 8RCI 8WD2 8XCB 8XCE 8XP5 9BR3
9BR4 9FZB 9G5H 9G6T 9G6U 9S9L 9S9M 9S9N 9S9O 9S9P 9S9Q 9S9R 9SPM 9SPO 9SPP 9SPQ
9SPR 9SPS 9SUK 9SZZ
```

**bcl6** (208)

```
5H7H 5MW2 5MWD 5N1Z 5N20 5X4M 5X4N 5X4O 5X4P 5X4Q 5X9O 5X9P 6EW6 6EW8 6TOF 6TOG
6TOH 6TOI 6TOJ 6TOK 6TOL 6TOM 6TOO 6XWF 6XZZ 7GUD 7GUE 7GUF 7GUG 7GUH 7GUI 7GUJ
7GUK 7GUL 7GUM 7GUN 7GUO 7GUP 7GUQ 7GUR 7GUS 7GUT 7GUU 7GUV 7GUW 7GUX 7GUY 7GUZ
7GV0 7GV1 7GV2 7GV3 7GV4 7GV5 7GV6 7GV7 7GV8 7GV9 7GVA 7GVB 7GVC 7GVD 7GVE 7GVF
7GVG 7GVH 7GVI 7GVJ 7GVK 7GVL 7GVM 7GVN 7GVO 7GVP 7GVQ 7GVR 7GVS 7GVT 7GVU 7GVV
7GVW 7GVX 7GVY 7GVZ 7GW0 7GW1 7GW2 7GW3 7GW4 7GW5 7GW6 7GW7 7GW8 7GW9 7GWA 7GWB
7GWC 7GWD 7GWE 7GWF 7GWG 7GWH 7GWI 7GWJ 7GWK 7GWL 7GWM 7GWN 7GWO 7GWP 7GWQ 7GWR
7GWS 7GWT 7GWU 7GWV 7GWW 7GWX 7GWY 7GWZ 7GX0 7GX1 7GX2 7GX3 7GX4 7GX5 7GX6 7GX7
7GX8 7GX9 7GXA 7GXB 7GXC 7GXD 7GXE 7GXF 7GXG 7GXH 7GXI 7GXJ 7GXK 7GXL 7GXM 7GXN
7GXP 7GXQ 7GXR 7GXS 7GXT 7GXU 7GXV 7GXW 7GXX 7GXY 7GXZ 7GY0 7GY1 7GY2 7GY3 7LWE
7LWF 7LZQ 7LZS 7OKD 7OKE 7OKF 7OKG 7OKH 7OKI 7OKJ 7OKK 7OKL 7OKM 7Q7R 7Q7S 7Q7T
7Q7U 7Q7V 7QK0 7RUW 7RUX 7RUY 7RUZ 7RV0 7RV1 7RV2 7RV3 7RV4 7RV5 7RV6 7RV7 7RV8
7RV9 7T0S 7ZWN 7ZWO 7ZWP 7ZWQ 7ZWR 7ZWS 7ZWT 7ZWU 7ZWV 7ZWW 7ZWX 7ZWY 7ZWZ 8C78
```

**mk14** (241)

```
1A9U 1BL6 1BL7 1BMK 1DI9 1IAN 1KV1 1KV2 1M7Q 1OUK 1OUY 1OVE 1OZ1 1R39 1R3C 1W7H
1W82 1W83 1W84 1WBN 1WBO 1WBS 1WBT 1WBV 1WBW 1WFC 1YQJ 1ZYJ 1ZZ2 1ZZL 2BAJ 2BAK
2BAL 2BAQ 2FSL 2FSM 2FSO 2FST 2GFS 2I0H 2NPQ 2OKR 2QD9 2RG5 2RG6 2Y8O 2YIS 2YIW
2YIX 2ZAZ 2ZB0 2ZB1 3BV2 3BV3 3BX5 3C5U 3CTQ 3D7Z 3D83 3DT1 3E92 3E93 3FC1 3FI4
3FKL 3FKN 3FKO 3FL4 3FLN 3FLQ 3FLS 3FLW 3FLY 3FLZ 3FMH 3FMJ 3FMK 3FML 3FMM 3FMN
3FSF 3FSK 3GC7 3GCP 3GCQ 3GCS 3GCU 3GCV 3GFE 3GI3 3HA8 3HEC 3HEG 3HL7 3HLL 3HP2
3HP5 3HRB 3HUB 3HUC 3HV3 3HV4 3HV5 3HV6 3HV7 3HVC 3IPH 3ITZ 3IW5 3IW6 3IW7 3IW8
3K3I 3K3J 3KF7 3KQ7 3L8S 3L8X 3LFA 3LFB 3LFC 3LFE 3LFF 3MGY 3MH0 3MH1 3MH2 3MH3
3MPA 3MPT 3MVL 3MVM 3MW1 3NEW 3NNU 3NNV 3NNW 3NNX 3NWW 3O8P 3O8T 3O8U 3OBG 3OBJ
3OC1 3OCG 3OD6 3ODY 3ODZ 3OEF 3PG3 3QUD 3QUE 3RIN 3ROC 3S3I 3S4Q 3U8W 3UVP 3UVQ
3UVR 3ZS5 3ZSG 3ZSH 3ZSI 3ZYA 4A9Y 4AA0 4AA4 4AA5 4AAC 4DLI 4DLJ 4E5A 4E5B 4E6A
4E6C 4E8A 4EH2 4EH3 4EH4 4EH5 4EH6 4EH7 4EH8 4EH9 4EHV 4EWQ 4F9W 4F9Y 4FA2 4GEO
4KIN 4KIP 4KIQ 4L8M 4R3C 4ZTH 5ETA 5ETC 5ETF 5ETI 5ML5 5MTX 5MTY 5MZ3 5N63 5N64
5N65 5N66 5N67 5N68 5O8U 5O8V 5OMG 5OMH 5TBE 5TCO 5WJJ 5XYX 5XYY 6ANL 6HWT 6HWU
6HWV 6M95 6M9L 6OHD 6QDZ 6QE1 6SFI 6SFJ 6SFK 6SFO 6ZQS 6ZWP 8X3M 8YD9 9CJ1 9CJ4
9R25
```

**esr1** (293)

```
1GWQ 1GWR 1L2I 1QKT 1SJ0 1UOM 1X7R 1XP1 1XP6 1XP9 1XPC 1XQC 1YIM 1YIN 1ZKY 2AYR
2B1V 2B1Z 2B23 2BJ4 2FAI 2G5O 2IOG 2IOK 2JF9 2OUZ 2P15 2POG 2Q70 2QA8 2QAB 2QE4
2QGT 2QGW 2QR9 2QSE 2QXM 2QXS 2QZO 2R6W 2R6Y 2YJA 3DT3 3ERD 3ERT 3HM1 3L03 3OS8
3OS9 3OSA 3Q95 3UU7 3UUA 3UUC 3UUD 4DMA 4IU7 4IUI 4IV2 4IV4 4IVW 4IVY 4IW6 4IW8
4IWC 4IWF 4MG6 4MG7 4MG8 4MG9 4MGA 4MGB 4MGC 4MGD 4PP6 4PPS 4PXM 4Q13 4TUZ 4TV1
4XI3 4ZN7 4ZN9 4ZNH 4ZNS 4ZNT 4ZNU 4ZNV 4ZNW 5AAU 5AAV 5ACC 5AK2 5DI7 5DID 5DIE
5DIG 5DK9 5DKB 5DKG 5DL4 5DLR 5DMC 5DMF 5DP0 5DRJ 5DRM 5DTV 5DU5 5DUE 5DUG 5DUH
5DVS 5DWE 5DWG 5DWI 5DWJ 5DX3 5DXB 5DXE 5DXG 5DXK 5DXM 5DXP 5DXQ 5DXR 5DY8 5DYB
5DYD 5DZ0 5DZ1 5DZ3 5DZH 5DZI 5E0W 5E0X 5E14 5E15 5E19 5E1C 5EHJ 5EI1 5FQP 5FQR
5FQS 5FQT 5FQV 5GS4 5HYR 5JMM 5KCC 5KCD 5KCE 5KCF 5KCT 5KCU 5KCW 5KD9 5KR9 5KRA
5KRC 5KRF 5KRH 5KRI 5KRK 5KRL 5KRM 5KRO 5T1Z 5TLD 5TLF 5TLG 5TLL 5TLM 5TLO 5TLP
5TLT 5TLU 5TLV 5TLX 5TLY 5TM1 5TM3 5TM4 5TM5 5TM7 5TM8 5TM9 5TML 5TMM 5TMO 5TMQ
5TMR 5TMS 5TMT 5TMU 5TMV 5TMW 5TMZ 5TN1 5TN4 5TN5 5TN6 5TN7 5TN9 5TNB 5U2B 5U2D
5UFW 5UFX 5W9C 5W9D 5WGD 5WGQ 6C42 6CBZ 6CHW 6CHZ 6CZN 6D0F 6DF6 6DFN 6IAR 6OWC
6PET 6PIT 6PSJ 6SBO 6SQ0 6SUO 6V87 6V8T 6VGH 6VJD 6VPF 6WOK 6ZOQ 6ZOR 6ZOS 7JHD
7KBS 7MSA 7N9O 7QVJ 7QVL 7R62 7RKE 7RNM 7RRX 7RRY 7RRZ 7RS0 7RS1 7RS2 7RS3 7RS4
7RS7 7RS8 7RS9 7SFO 7TE7 7UJ7 7UJ8 7UJC 7UJF 7UJM 7UJO 7UJY 7WNV 7Y8F 7Y8G 7YMK
8DU6 8DU8 8DU9 8DUB 8DUC 8DUD 8DUG 8DUH 8DUI 8DUK 8DUS 8DV5 8DV7 8DV8 8DVB 8EV1
8EV2 8W03 9BQE 9EBG 9W11
```

**hs90a** (320)

```
1BYQ 1OSF 1UY6 1UY7 1UY8 1UY9 1UYC 1UYD 1UYE 1UYF 1UYG 1UYH 1UYI 1UYK 1UYL 1YC1
1YC3 1YC4 1YER 1YES 1YET 2BSM 2BT0 2BYH 2BYI 2BZ5 2CCS 2CCT 2FWY 2FWZ 2H55 2JJC
2QFO 2QG0 2QG2 2UWD 2VCI 2VCJ 2WI1 2WI2 2WI3 2WI4 2WI5 2WI6 2WI7 2XAB 2XDK 2XDL
2XDS 2XDU 2XDX 2XHR 2XHT 2XJG 2XJJ 2XJX 2XK2 2YE2 2YE3 2YE4 2YE5 2YE7 2YE8 2YE9
2YEA 2YEB 2YEC 2YED 2YEE 2YEF 2YEG 2YEH 2YEI 2YEJ 2YI0 2YI5 2YI6 2YI7 2YJW 2YJX
2YK2 2YK9 2YKB 2YKC 2YKE 2YKI 2YKJ 3B24 3B25 3B26 3B27 3B28 3BM9 3BMY 3D0B 3EKO
3EKR 3FT5 3FT8 3HEK 3HHU 3HYY 3HYZ 3HZ1 3HZ5 3INW 3INX 3K97 3K98 3K99 3MNR 3O0I
3OW6 3OWB 3OWD 3QDD 3QTF 3R4M 3R4N 3R4P 3R91 3R92 3RKZ 3RLP 3RLQ 3RLR 3T0H 3T0Z
3T10 3T1K 3T2S 3TUH 3VHA 3VHC 3VHD 3WHA 3WQ9 4AWO 4AWP 4AWQ 4B7P 4BQG 4BQJ 4CWF
4CWN 4CWO 4CWP 4CWQ 4CWR 4CWS 4CWT 4EEH 4EFT 4EFU 4EGH 4EGI 4EGK 4FCP 4FCQ 4FCR
4HY6 4JQL 4L8Z 4L90 4L91 4L93 4L94 4LWE 4LWF 4LWG 4LWH 4LWI 4NH7 4NH8 4O04 4O05
4O07 4O09 4O0B 4R3M 4U93 4W7T 4XIP 4XIQ 4XIR 4XIT 4YKQ 4YKR 4YKT 4YKU 4YKW 4YKX
4YKY 4YKZ 5CF0 5FNC 5FND 5FNF 5GGZ 5J20 5J27 5J2V 5J2X 5J64 5J6L 5J6M 5J6N 5J80
5J82 5J86 5J8M 5J8U 5J9X 5LNY 5LNZ 5LO0 5LO5 5LO6 5LQ9 5LR1 5LR7 5LRL 5LRZ 5LS1
5M4E 5M4H 5NYH 5NYI 5OCI 5OD7 5ODX 5T21 5VYY 5XQD 5XQE 5XR5 5XR9 5XRB 5XRD 5XRE
5ZR3 6B99 6B9A 6CEO 6CYG 6CYH 6EI5 6EL5 6ELN 6ELO 6ELP 6EY8 6EY9 6EYA 6EYB 6F1N
6FCJ 6GP4 6GP8 6GPF 6GPH 6GPO 6GPP 6GPR 6GPT 6GPW 6GPY 6GQ6 6GQR 6GQS 6GQU 6GR1
6GR3 6GR4 6GR5 6HHR 6LR9 6LSZ 6LT8 6LTI 6LTK 6N8X 6OLX 6U98 6U99 6U9A 6U9B 7DMC
7H9P 7H9U 7H9W 7HA0 7HAP 7HB1 7HB5 7HB6 7HBL 7HBU 7LSZ 7LT0 7S8Y 7S8Z 7S90 7S95
7S98 7S99 7S9F 7S9G 7S9H 7S9I 7UR3 8AGI 8AGJ 8AGL 8KI4 8SBT 8W4V 8W8K 8X2R 9IMW
```

**bace1** (374)

```
1FKN 1M4H 1SGZ 1TQF 1W50 1XN2 1XN3 1YM2 1YM4 2B8L 2B8V 2F3E 2F3F 2FDP 2G94 2HIZ
2HM1 2IQG 2IRZ 2IS0 2NTR 2OAH 2OF0 2OHK 2OHN 2OHP 2OHQ 2OHR 2OHS 2OHT 2OHU 2P4J
2P83 2P8H 2PH6 2PH8 2Q11 2Q15 2QK5 2QMD 2QMF 2QMG 2QP8 2QU3 2QZK 2QZL 2VA6 2VA7
2VIE 2VIJ 2VIY 2VIZ 2VJ6 2VJ7 2VJ9 2VKM 2VNM 2VNN 2WEZ 2WF0 2WF1 2WF2 2WF3 2WF4
2WJO 2XFI 2XFJ 2XFK 2ZDZ 2ZE1 2ZHR 2ZHT 2ZHU 2ZHV 2ZJI 2ZJL 2ZJM 3BRA 3BUF 3BUG
3BUH 3CIB 3CIC 3CID 3CKP 3DUY 3DV1 3DV5 3EXO 3FKT 3HVG 3HW1 3I25 3IGB 3IN3 3IN4
3IND 3INE 3INF 3INH 3IVH 3IVI 3IXJ 3IXK 3K5C 3K5F 3K5G 3KMX 3KMY 3KN0 3L38 3L3A
3L58 3L59 3L5B 3L5C 3L5D 3L5E 3L5F 3LHG 3LNK 3LPI 3LPJ 3LPK 3MSJ 3MSK 3MSL 3NSH
3OHF 3OHH 3OOZ 3PI5 3QBH 3QI1 3RSV 3RSX 3RU1 3S7L 3S7M 3TPJ 3TPL 3TPP 3U6A 3UDH
3UDJ 3UDM 3UDN 3UDP 3UDR 3UDY 3UFL 3UQP 3UQU 3UQW 3UQX 3VV6 3VV7 3VV8 3WB4 3WB5
3ZMG 3ZOV 4ACU 4ACX 4AZY 4B00 4B05 4B0Q 4B1C 4B1D 4B1E 4B70 4B72 4B77 4B78 4BEK
4BFD 4D89 4DH6 4DI2 4DJU 4DJV 4DJW 4DJX 4DJY 4DPF 4DPI 4DUS 4DV9 4DVF 4EWO 4EXG
4FCO 4FGX 4FM7 4FM8 4FRI 4FRJ 4FRK 4FRS 4FS4 4FSL 4GID 4GMI 4H1E 4H3F 4H3G 4H3I
4H3J 4HA5 4HZT 4I0D 4I0E 4I0F 4I0G 4I0H 4I0I 4I0J 4I0Z 4I10 4I11 4I12 4I1C 4IVT
4J0P 4J0T 4J0V 4J0Y 4J0Z 4J17 4J1C 4J1E 4J1F 4J1H 4J1I 4J1K 4JOO 4JP9 4JPC 4JPE
4K8S 4K9H 4KE0 4KE1 4L7G 4L7H 4L7J 4LC7 4LXA 4LXK 4LXM 4N00 4PZW 4PZX 4R5N 4R8Y
4R91 4R92 4R93 4R95 4RCD 4RCE 4RCF 4RRN 4RRO 4RRS 4WTU 4WY1 4WY6 4X7I 4XKX 4XXS
4YBI 4ZPE 4ZPF 4ZPG 4ZSM 4ZSP 4ZSQ 4ZSR 5DQC 5ENK 5ENM 5EZX 5EZZ 5F00 5F01 5HD0
5HDU 5HDV 5HDX 5HDZ 5HE4 5HE5 5HE7 5HTZ 5HU0 5HU1 5I3V 5I3W 5I3X 5I3Y 5IE1 5KQF
5KR8 5MCO 5MCQ 5QCP 5QCQ 5QCR 5QCS 5QCT 5QCU 5QCV 5QCW 5QCX 5QCY 5QCZ 5QD1 5QD2
5QD3 5QD4 5QD5 5QD7 5QD8 5QDA 5QDB 5QDC 5QDD 5T1U 5UYU 5V0N 5YGX 5YGY 6BFD 6BFE
6BFW 6BFX 6C2I 6DMI 6E3Z 6EJ2 6EJ3 6EQM 6FGY 6JSE 6JSF 6JSG 6JT3 6JT4 6NV7 6NV9
6NW3 6OD6 6PZ4 6UVP 6UVV 6UVY 6UWP 6UWV 6WNY 7B1E 7B1P 7B1Q 7D2V 7D2X 7D36 7D5A
7DCZ 7F1D 7MYI 7MYR 7MYU 7N66
```

**kras** (384)

```
10JT 10NU 10NV 11QE 12KZ 12LA 12LB 12LC 24HR 24HS 24HT 36OI 36OJ 36OK 36OL 36OM
4DSN 4DSO 4DST 4EPR 4EPT 4EPV 4EPW 4EPX 4EPY 4LDJ 4LPK 4LUC 4LV6 4LYF 4LYH 4LYJ
4M1O 4M1S 4M1T 4M1W 4M1Y 4M22 4NMM 4OBE 4PZY 4PZZ 4Q01 4Q02 4Q03 4QL3 4TQ9 4TQA
5F2E 5KYK 5MLA 5O2T 5OCG 5OCO 5TAR 5TB5 5UFE 5UFQ 5UK9 5UQW 5V6S 5V6V 5V71 5V9L
5V9O 5V9U 5VP7 5W22 5WHA 5WHB 5WHD 5WHE 5WLB 5WPM 5XCO 5YXZ 5YY1 6ASA 6ASE 6B0V
6B0Y 6BOF 6BP1 6CU6 6E6G 6EPL 6EPM 6EPN 6EPO 6EPP 6FA1 6FA2 6FA3 6FA4 6GJ7 6GJ8
6GOD 6GOF 6GOG 6GQW 6H46 6H47 6M9W 6MBQ 6MBT 6MBU 6MNX 6MQG 6MQN 6MS9 6N2J 6N2K
6O36 6O46 6OB3 6OIM 6P0Z 6P8W 6P8X 6P8Y 6P8Z 6PGP 6PQ3 6QUU 6QUV 6QUW 6QUX 6T5B
6T5U 6T5V 6TAM 6TAN 6USX 6USZ 6UT0 6V65 6V6F 6VJJ 6WGN 6WS2 6WS4 6XI7 6YXW 6ZLI
7A1W 7A1X 7A1Y 7A47 7ACA 7ACF 7ACH 7C40 7C41 7EW9 7EWA 7EWB 7EYX 7F0W 7KMR 7LC1
7LC2 7LZ5 7MDP 7NY8 7O70 7OK3 7OK4 7OO7 7R0M 7R0N 7R0Q 7ROV 7RP2 7RP3 7RP4 7RPZ
7RT1 7RT2 7RT3 7RT4 7RT5 7SCW 7SCX 7T1F 7T47 7TLE 7TLG 7TLK 7U8H 7VVB 7YCE 7YUZ
7YV1 8AFB 8AFC 8AFD 8AQ5 8AQ7 8AZR 8AZV 8AZX 8AZY 8AZZ 8B00 8B6I 8B78 8BLR 8CPR
8CX5 8DNI 8DNJ 8DNK 8EBZ 8EDY 8EER 8EPW 8FMI 8FMJ 8G9P 8G9Q 8JGD 8JHL 8JJS 8ONV
8QUG 8QVU 8QW6 8QW7 8R7W 8R7X 8STM 8STN 8T4V 8T71 8T73 8T74 8TBF 8TBH 8TBJ 8TBK
8TBL 8TBM 8TBN 8TVK 8TXE 8TXG 8TXH 8TXJ 8TXK 8TY2 8TY8 8TY9 8UN3 8UN4 8UN5 8V39
8V3A 9AX6 9BAI 9BAJ 9BAK 9BFV 9BFW 9BFX 9BFY 9BFZ 9BG1 9BG2 9BG4 9BG5 9BG6 9BG7
9BG9 9BGA 9BGB 9BGC 9BHO 9BHP 9BHQ 9BI1 9BI2 9BL0 9C3M 9C3N 9C3Q 9C40 9C43 9CT7
9CT8 9CT9 9CTA 9CTB 9DMM 9E3S 9E5D 9E5F 9E9H 9E9I 9G0Y 9G4B 9GBJ 9GGT 9GGU 9GGV
9GGX 9GGY 9GLU 9GTK 9IAP 9IAW 9IAY 9IB4 9IB5 9KPM 9L6A 9N44 9N9N 9NF2 9NZM 9NZN
9O0N 9O0O 9O0R 9O0S 9OEL 9OEX 9OU0 9OU2 9OU3 9OU4 9OUH 9OUI 9OUJ 9P44 9P45 9PIZ
9PVF 9PZF 9PZY 9QPZ 9QQ0 9QQ1 9RK8 9RKC 9TBM 9TBR 9TBW 9TC0 9TC2 9TC5 9TC6 9U50
9U5T 9U8J 9U8L 9U8T 9U8U 9U8W 9U8X 9U8Y 9U8Z 9U90 9U95 9U97 9U99 9UOH 9USB 9XAM
9XB3 9XB7 9XBZ 9XF7 9XF8 9XZ1 9YGS 9YMN 9YMO 9YMP 9YMQ 9YMR 9YOW 9ZO9 9ZPA 9ZPE
```

**brd4** (458)

```
24KM 2OSS 2YEL 32PP 32RX 32RY 32RZ 32SB 32SC 32SN 3MXF 3P5O 3SVF 3SVG 3U5J 3U5K
3U5L 3UVW 3UVX 3ZYU 4A9L 4BJX 4BW1 4BW2 4BW3 4BW4 4C66 4C67 4CFK 4CFL 4CL9 4CLB
4DON 4E96 4F3I 4GPJ 4HBV 4HBW 4HBX 4HBY 4HXK 4HXL 4HXM 4HXN 4HXO 4HXP 4HXR 4HXS
4IOO 4IOQ 4IOR 4J0R 4J0S 4J3I 4LR6 4LRG 4LYI 4LYS 4LYW 4LZR 4LZS 4MEN 4MEO 4MEP
4MEQ 4MR3 4MR4 4NQM 4NR8 4NUC 4NUD 4NUE 4O72 4O74 4O75 4O77 4O78 4O7A 4O7B 4O7C
4O7F 4OGI 4PCE 4PCI 4PS5 4QB3 4QR3 4QR4 4QR5 4QZS 4UIX 4UIY 4UIZ 4UYD 4WHW 4WIV
4X2I 4XY9 4XYA 4YH3 4YH4 4Z1Q 4Z1S 4ZC9 4ZW1 5A5S 5A85 5ACY 5CFW 5COI 5CP5 5CPE
5CQT 5CRM 5CRZ 5CS8 5CTL 5CY9 5D0C 5D24 5D25 5D26 5D3H 5D3J 5D3L 5D3N 5D3P 5D3R
5D3S 5D3T 5DLX 5DLZ 5DW2 5DX4 5E0R 5EGU 5EI4 5EIS 5F5Z 5F60 5F61 5F62 5F63 5FBX
5H21 5HCL 5HLS 5HM0 5HQ5 5HQ6 5HQ7 5I80 5I88 5IGK 5KDH 5KJ0 5KU3 5LJ1 5LJ2 5LRQ
5LUU 5M39 5M3A 5MKZ 5MLI 5N2M 5NND 5NNE 5NNG 5O97 5OVB 5OWM 5S9Q 5S9R 5TI2 5TI3
5TI4 5TI5 5TI6 5TI7 5U28 5U2E 5U2F 5ULA 5V67 5VBO 5VBP 5VOM 5VZS 5W55 5WA5 5WMA
5WMD 5WMG 5WUU 5XHY 5XI2 5XI3 5XI4 5Y1Y 5Y8C 5Y8W 5Y8Y 5Y8Z 5Y93 5Y94 5YOU 5YOV
5YQX 5Z1R 5Z1S 5Z1T 5Z5T 5Z5U 5Z5V 5Z8G 5Z8R 5Z8Z 5Z90 5Z9K 6AFR 6AJV 6AJW 6AJX
6AJY 6AJZ 6C7R 6CD4 6CD5 6CIS 6CIY 6CJ1 6CJ2 6CKR 6CKS 6CZU 6CZV 6DJC 6DL2 6DMJ
6DML 6E4A 6FNX 6FO5 6FSY 6FT3 6FT4 6G0D 6G0E 6G0F 6G0G 6G0H 6G0O 6G0P 6G0Q 6G0R
6HDQ 6HOV 6I7X 6I7Y 6IN1 6JI3 6JI4 6JI5 6JJ3 6JJ5 6JJ6 6JJB 6KEC 6KED 6KEE 6KEF
6KEG 6KEH 6KEI 6KEJ 6KEK 6LG4 6LG5 6LG6 6LG7 6LG8 6LG9 6LIH 6LIM 6MAU 6MH1 6MH7
6P05 6PRT 6PS9 6PSB 6Q3Y 6Q3Z 6RWJ 6S25 6S4B 6S6K 6SA2 6SA3 6SAH 6SAJ 6SB8 6SE4
6U0D 6U72 6U8M 6ULV 6UVJ 6UVM 6UWU 6UWX 6V0U 6V1K 6V1L 6V1U 6VUB 6VUC 6VUF 6VUJ
6WGX 6WVX 6WW8 6X7B 6X7C 6X7D 6XUZ 6XV3 6XV7 6XVC 6YIN 6YQN 6YQO 6YQP 6YQZ 6ZCI
7AJN 7AXR 7B1T 7C2Z 7DHS 7EHW 7EHY 7EIG 7EIK 7EIL 7FH2 7JKW 7JKX 7JKY 7K6G 7K6H
7KHL 7L9M 7LH8 7M16 7MCE 7MCF 7MLQ 7MLR 7MLS 7MR5 7MR6 7MR8 7MR9 7MRA 7MRB 7Q3F
7R5B 7R9C 7REK 7REL 7REM 7RJO 7RJP 7RJQ 7RJR 7RMD 7RN2 7RUI 7RXR 7RXS 7RXT 7T3F
7UGF 7UTY 7UZN 7V1U 7V2J 7W3D 7WWZ 7X6T 7YL2 7YMG 7YQ9 7ZAQ 7ZE6 7ZEF 7ZFV 8B5B
8B96 8B98 8C11 8CKF 8DYR 8E17 8E3W 8EAD 8FVK 8GPZ 8GQ0 8IBQ 8K14 8P9F 8P9G 8P9H
8P9I 8P9J 8P9K 8P9L 8PIQ 8Q34 8QAL 8QAN 8QAP 8QAR 8V92 8V9F 8WIU 8WQO 8WY3 8WYP
8X7G 8YME 8YMF 8YMG 8YMH 8YMI 9F1J 9F1K 9F1L 9F1M 9F1N 9FBY 9FWX 9FXP 9HT0 9HT1
9HT2 9IV5 9MXK 9P33 9P34 9QNV 9QOB 9QW8 9VCZ 9ZG4
```

**ywhas** (495)

```
1YWT 3IQJ 3IQU 3IQV 3LW1 3MHR 3O8I 3P1N 3P1O 3P1P 3P1Q 3P1R 3P1S 3SML 3SMM 3SMN
3SMO 3SP5 3SPR 3T0L 3T0M 3U9X 3UX0 4DAT 4DHM 4DHN 4DHO 4DHP 4DHQ 4DHR 4DHS 4DHT
4DHU 4FL5 4FR3 4JC3 4JDD 4QLI 4Y32 4Y5I 5BTV 5LU1 5MHC 5MOC 5MY9 5MYC 5N5R 5N5T
5N5W 5N75 5OEH 5OK9 6FAU 6FAV 6FAW 6FBB 6FBW 6FBY 6FCP 6FI4 6FI5 6G6X 6G8I 6G8J
6G8K 6G8L 6G8P 6G8Q 6GHP 6HHP 6HKB 6HKF 6HMT 6HMU 6HN2 6NV2 6QDR 6QDS 6QDT 6QDU
6QHL 6QIU 6QZR 6QZS 6R5L 6RHC 6RJL 6RJQ 6RJZ 6RK8 6RKI 6RKK 6RKM 6RL3 6RL4 6RL6
6RM5 6RM7 6RP6 6RWH 6RWI 6RWS 6RWU 6RX2 6S39 6S3C 6S40 6S9Q 6SIN 6SIO 6SIP 6SIQ
6SLV 6SLW 6SLX 6T5H 6TCH 6TJM 6TL3 6TLG 6W0L 6XWD 6XXC 6XY5 6Y18 6Y1D 6Y1J 6Y3M
6Y3O 6Y3R 6Y3S 6Y3V 6Y3W 6Y40 6Y44 6Y58 6Y7T 6Y8A 6Y8B 6Y8D 6Y8E 6YE9 6YIA 6YIB
6YIC 6YLU 6YOW 6YOX 6YOY 6YP2 6YP3 6YP8 6YPL 6YPY 6YQ2 6YR5 6YR6 6YR7 6ZCJ 6ZVB
6ZVC 6ZVD 6ZVE 7AOG 7AXN 7AYF 7AZ1 7AZ2 7B13 7B15 7B9M 7B9R 7B9T 7BA3 7BA5 7BA6
7BA7 7BA8 7BA9 7BAA 7BAB 7BDP 7BDT 7BDY 7BFW 7BG3 7BGQ 7BGR 7BGV 7BGW 7BI3 7BIQ
7BIW 7BIY 7BJB 7BJF 7BJL 7BJW 7BKH 7BM9 7BMC 7NIF 7NIG 7NIX 7NIZ 7NJ6 7NJ8 7NJ9
7NJA 7NJB 7NK3 7NK5 7NLA 7NLE 7NM1 7NM3 7NM9 7NMA 7NMH 7NMW 7NMX 7NN2 7NND 7NNE
7NP2 7NPB 7NPG 7NQP 7NR7 7NRK 7NRL 7NSV 7NV4 7NVI 7NWS 7NXS 7NXT 7NXW 7NXY 7NY4
7NYE 7NYF 7NYG 7NZ6 7NZG 7NZK 7NZV 7O07 7O34 7O3A 7O3F 7O3P 7O3Q 7O3R 7O3S 7O57
7O59 7O5A 7O5C 7O5D 7O5F 7O5G 7O5O 7O5P 7O5S 7O5U 7O5X 7O6F 7O6G 7O6I 7O6J 7O6K
7O6M 7O6O 7OB5 7OB8 7OBC 7OBD 7OBG 7OBH 7OBK 7OBL 7OBS 7OBT 7OBX 7OBY 7OPW 7OQ7
7OQ8 7OQ9 7OQA 7OQG 7OQJ 7OQS 7OQU 7OQW 7OR3 7OR5 7OR7 7OR8 7ORG 7ORH 7ORS 7ORT
7PWT 7PWZ 7QIK 7QIP 7ZMU 7ZMW 8A62 8A65 8A68 8A6F 8A6H 8ADM 8AFN 8AI0 8ALR 8ALT
8ALV 8ALW 8AM7 8ANB 8ANC 8ANF 8AOY 8APS 8AQ1 8AQC 8AQE 8AQZ 8AR4 8AR5 8ARG 8ARO
8ARQ 8ARR 8ARW 8ARX 8ARY 8ARZ 8AS1 8AT9 8ATP 8ATR 8ATS 8AU2 8AUS 8AUY 8AV0 8AV3
8AV4 8AV7 8AV8 8AWG 8AXE 8AXU 8AZE 8B2I 8B2K 8B39 8B4Q 8B5P 8BFC 8BI7 8BJG 8BJN
8BM5 8BTQ 8BWE 8BWH 8BWJ 8BWX 8BWZ 8BX0 8BX3 8BX4 8BXI 8BXM 8BXN 8BXO 8BXQ 8BXS
8BY9 8BYB 8BYC 8BYD 8BYE 8BYF 8BYG 8BYO 8BYY 8BYZ 8BZ0 8BZ9 8BZA 8BZB 8BZC 8BZD
8BZE 8BZF 8BZG 8BZH 8BZT 8BZW 8C04 8C0K 8C0L 8C1Y 8C2E 8C2F 8C2G 8C3C 8C3Z 8C40
8C42 8C43 8C4F 8C4G 8P0D 8Q55 8Q5C 8QS2 8QS3 8QS4 8QS5 8QS6 8QS7 8QS8 8QS9 8QSA
8QSB 8QSC 8QSD 8QSE 8QSF 8QSG 8QSH 8R0Z 8RRK 8RRL 8RRM 8S42 8VSL 8VSM 8VSN 8VSO
9EW1 9EW3 9EW4 9EW5 9EW6 9EW7 9FS4 9FVG 9FVH 9FVI 9FVN 9FVP 9GFA 9GG7 9GG8 9GGA
9I6S 9I6T 9I6U 9I6V 9I6W 9I6X 9I6Y 9I6Z 9I70 9I71 9I72 9I73 9I74 9I75 9QNG 9QNH
9QNI 9QNJ 9QNK 9QNL 9S2I 9S2J 9S2K 9S2L 9S2M 9S2N 9S2O 9S2P 9SA9 9SAB 9SAE
```

## Appendix B. Ligand source identifiers

Each library is identified by its public source and by the selection criteria of §4:

- **ZINC20 targets**: the ZINC20 compound numbers of the shared 6,000-compound and
  25,000-compound neutral libraries.
- **inha**: ChEMBL compound IDs, drawn from target `CHEMBL1849` and the ChEMBL 37
  background under the criteria of §4.
- **mk14, hs90a**: the identifiers in the DUD-E `actives_final.ism` and `decoys_final.ism`
  files for those targets.
- **esr1**: the compound numbers in the LIT-PCBA `ESR1_ant` actives and inactives files.

**What is shipped.** Source identifiers and canonical SMILES for every ligand of the included
subset, in `partial/inputs/<target>/ligands.csv` (300 ligands per target, 4,200 in total),
with the corresponding prepared 3D files in `partial/inputs/<target>/ligands.tar.gz`.
`partial/dock.py` produces the scores for those ligands.
