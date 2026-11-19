# Choosing splits without FM: similarity candidates (parked)

Status, 2026-11-20: exploratory and parked on branch `nofm-similarity`. It is **not** part of
wQFM-TREE: it removes FM, the step the QFM family is built around. This note records what was tried and
found, so that we can decide whether to pursue it as a project of its own.

## The method

It keeps wQFM-TREE's divide and conquer: dummy taxa with the Eq. 1 weights, and quartets counted from the
gene trees. Only the way each subproblem's bipartition is chosen changes. Instead of a consensus start
followed by FM, every subproblem:

1. **Collects candidate bipartitions:**
   - the consensus-tree edges with 2+ units per side (wQFM-TREE's own candidates);
   - every split of a neighbour-joining tree, and every cut along the first MDS axis, of two unit-by-unit
     matrices:
     - mean internode distance in the gene trees (the matrix of NJst and ASTRID);
     - quartet dissimilarity: 1 minus the fraction of a pair's quartets in which the two taxa are siblings.

   Both matrices are computed once per taxon pair, in O(k n²). A subproblem's unit matrix averages them over
   each unit's taxa with the Eq. 1 weights.
2. **Scores each candidate on the gene trees.** S is satisfied quartets, V violated, U unresolved, and D
   quartets split 3 against 1.
3. **Takes the best candidate, with no FM.** The selection rule varies by variant:

| Variant | Selection rule |
|---|---|
| simB | S − V (wQFM-TREE's objective) |
| `z` | (S − V) / √(S + V), a sign-test statistic; in general (2F − T)/√T with F = S + U/2, T = S + V + U |
| `tqmc` | TREE-QMC's ratio (4S + 2V + 2D) / (2V + D), the score its α search maximises |
| `frac` | S / (S + V) |

## Results

Error is the RF rate in percent. All trees in these runs are binary, so it equals the missed-branch rate.
Comparisons are paired sign tests, given as better/tie/worse with p.

### Controls: both the candidates and the absence of FM are needed

Three dataset groups:
- 200 taxa: 150 replicates of the three ASTRAL-II conditions where TREE-QMC led wQFM-TREE (2M/1e-7,
  500K/1e-6, 500K/1e-7);
- 48 taxa: 138 replicates;
- 37 taxa: 240 replicates.

| Variant | Start | FM | 200 taxa | 48 taxa | 37 taxa |
|---|---|---|---|---|---|
| wQFM-TREE (default) | consensus | yes | 5.82 | 14.70 | 3.87 |
| nofm | consensus | no | 14.51 | 25.88 | 5.26 |
| simA | best candidate by S − V | yes | 5.89 | 14.70 | 3.87 |
| **simB** | best candidate by S − V | **no** | **5.59** (61/53/36, p=0.014) | **13.72** (53/63/22, p=0.0005) | 3.91 (4/230/6) |
| TREE-QMC | | | 5.42 | 13.46 | 3.88 |

Sign tests in the table are against the default.

- Dropping FM alone is far worse (nofm).
- Giving FM better starts changes almost nothing (simA). Its trees are the default's at 37 and 48 taxa;
  at 200 taxa they differ in 34 of 150 replicates (13/116/21, p=0.23).
- The gain appears only when the similarity candidates are used and FM is not run.

### simB on the 11 ASTRAL-II conditions (550 replicates)

| Condition (taxa/height/rate) | Default | simB | TREE-QMC | simB vs default | simB vs TREE-QMC | Default/simB time |
|---|---|---|---|---|---|---|
| 10/2M/1e-6 | 1.75 | 1.75 | 1.75 | 0/50/0 | 0/50/0 | 1.00 |
| 50/2M/1e-6 | 2.88 | 2.83 | 2.92 | 2/47/1 | 3/46/1 | 1.29 |
| 100/2M/1e-6 | 3.31 | 3.27 | 3.29 | 5/42/3 | 4/43/3 | 1.11 |
| 200/10M/1e-6 | 1.74 | 1.68 | 1.75 | 3/47/0 | 4/44/2 | 1.00 |
| 200/10M/1e-7 | 4.25 | 4.35 | 4.47 | 1/44/5 | 12/29/9 | 1.06 |
| 200/2M/1e-6 | 3.17 | 3.12 | 3.10 | 9/37/4 | 9/34/7 | 1.14 |
| 200/2M/1e-7 | 4.18 | 4.22 | 3.97 | 10/30/10 | 10/21/19 (p=0.14) | 1.38 |
| 200/500K/1e-6 | 6.76 | 6.45 | 6.19 | 22/13/15 | 13/13/24 (p=0.10) | 1.42 |
| 200/500K/1e-7 | 6.53 | 6.10 | 6.09 | 29/10/11 (p=0.006) | 22/8/20 | 1.78 |
| 500/2M/1e-6 | 2.84 | 2.76 | 2.76 | 18/27/5 (p=0.011) | 16/18/16 | 1.06 |
| 1000/2M/1e-6 | 4.18 | 4.11 | 4.11 | 15/15/20 | **9/11/30 (p=0.001)** | 1.13 |
| **Pooled** | **3.78** | **3.69** | **3.67** | **114/362/74 (p=0.004)** | 102/317/131 (p=0.066) | 3.16 h / 2.35 h |

- simB is 2.2% better than the default and 0.6% behind TREE-QMC.
- At 1000 taxa the means tie, but TREE-QMC wins 30 of 50 replicates, by 1 to 4 branches.
- simB is never noticeably slower than the default, and up to 1.8 times faster at 200 taxa with high ILS.
  It uses 10–50% more memory, for the two matrices.
- Notes on the data:
  - Times are both on an Apple M3, 4 runs at a time, one thread each.
  - The 1000-taxon default comes from 16 reruns on that Mac. The other 34 replicates use the earlier CloudLab
    trees, which are identical.

### Choosing by a ratio (200 taxa, the 3 conditions, 150 replicates)

| Variant | 2M/1e-7 | 500K/1e-6 | 500K/1e-7 | Pooled | vs simB | vs TREE-QMC | Time per run |
|---|---|---|---|---|---|---|---|
| Default | 4.18 | 6.76 | 6.53 | 5.82 | 36/53/61 (p=0.014) | 33/41/76 (p=5e-5) | 43 s |
| simB | 4.22 | 6.45 | 6.10 | 5.59 | | 45/42/63 (p=0.10) | 27 s |
| simB + `tqmc` | 4.04 | 6.65 | **5.78** | 5.49 | 62/47/41 (p=0.048) | 42/56/52 (p=0.35) | 18 s |
| simB + `z` | 4.10 | 6.34 | 5.81 | **5.42** | 58/53/39 (p=0.067) | 49/45/56 (p=0.56) | 92 s |
| TREE-QMC | **3.97** | **6.19** | 6.09 | **5.42** | 63/42/45 (p=0.10) | | ~235 s* |

\* TREE-QMC was timed on CloudLab EPYC nodes. The Mac takes 52–97% of the EPYC time, depending on the
condition.

**`z`** ties TREE-QMC on average. Neither ratio differs significantly from TREE-QMC in any condition. Even
so, `z` is 3.4 times slower than simB. It splits less evenly, so its subproblems stay large for longer.

**`tqmc`** is the fastest variant, but its gain is fragile. On replicates 01–10 (30 runs) it scores 5.76,
against 5.39 for simB. Most of that comes from 500K/1e-6, where it scores 8.13 against 6.57.

**`frac`** peels off two units per split, so it is about 600 s per run. On replicates 01–10 it scores 5.69,
against 5.39 for simB, 5.25 for `z` and 5.29 for TREE-QMC. It was dropped.

### Tried, no effect

- **Gene-tree bipartitions as extra candidates** (`--sim-starts ...,gene`), tested on 30 replicates: 5.35
  against simB's 5.39 (7/18/5). They win only 0–4 subproblems per run.
- **Weighting violated quartets in the selection** (S − κV): κ < 1 is worse. On 150 replicates κ = 1.1 gives
  5.50 against 5.59 (57/49/44, p=0.23), and κ = 1.05 makes no difference.

## Open questions

1. Does `z` hold up on the other 8 ASTRAL-II conditions and on the 37/48-taxon data? 1000 taxa matters
   most, because simB loses there.
2. Why does FM erase the gain (simA = default)? One hypothesis: in weak-signal subproblems, the bipartition
   with the highest S − V is not the most accurate one, and limiting the choice to the candidates acts as a
   regulariser. This is untested.
   - Against it: at 48 taxa, enumerating every bipartition (a higher S − V) also improved accuracy, by 5.9%.
3. Theory. Neighbour joining on the mean internode distance (NJst/ASTRID) has consistency results under the
   multispecies coalescent. Whether these carry over to choosing per subproblem, with dummy taxa, is open.
4. Novelty needs a literature check. ASTRAL-II already uses a quartet-based taxon similarity matrix to
   enlarge its search space, and that is the closest idea we know of.
5. The unit matrices are approximations: quartets with two taxa in the same unit are not excluded.

## Reproducing

```
git switch nofm-similarity && make
build/wqfm-tree -i <gene trees> -o <tree> --sim-starts all --no-fm [--sim-ratio z|tqmc|frac] [--sim-log <file>]
```

Code:
- `src/similarity.{hpp,cpp}`: matrices, candidates, `score_sides`.
- `Search::sim_start` in `src/wqfm.cpp`.
- Brute-force checks, built by hand like the `brute_check` target:
  - `tests/sim_check.cpp`: matrices against BFS and the four-point condition;
  - `tests/gene_check.cpp`: gene-tree candidates against the uncompressed trees.

Default trees are unchanged.

The branch's first commit holds the wQFM-TREE experiments that keep FM: `--init-*` (best start) and
`--cons-*` (consensus alternatives). Those belong to the wQFM-TREE track.

Runs and scripts are on the APFS work image of the external SSD (`experiments/wqfm-work.sparseimage`,
mounted at `/Volumes/wqfm-work`):

| Location | Contents |
|---|---|
| `sim/run.sh` | 37/48-taxon and 200-taxon controls; results in `runs/` and `astral200/runs/` |
| `sim/run2.sh`, `astral2/analyze2.py` | the 11 conditions |
| `sim/probe/` | ratio, κ and gene-candidate probes: trees, per-subproblem logs, `runr.sh`, `summr.py`, `rfcond.py` |
