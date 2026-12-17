# GDL mode: wQFM-GDL-T in C++

This document describes how the C++ program runs wQFM-GDL-T (Rafi, Rumi, Hakim, Bayzid, RECOMB-CG 2026) and how the port was checked. For how to run it, and the input and output formats, see [gdl-usage.md](gdl-usage.md).

`build/wqfm-tree` runs it when a species occurs twice in a gene tree, or when given `--mode gdl`. The search is wQFM's: consensus-based starting bipartitions, FM passes, divide and conquer with dummy taxa. The objective counts only speciation-driven quartets (SQs), one per equivalence class, with locus-aware normalization.

Everything the Java pipeline did with outside tools happens inside the program:

| Java pipeline (`wQFM-GDL.sh`) | C++ (`src/gdl_prep.*`) |
|---|---|
| `uniquify_leaves.py`, `treeCleaner.py` | species from the label: the label itself, the text before `--species-delim`, or a `-a` gene→species map |
| `arb_resolve_polytomies.py` (DendroPy, no random generator) | `resolve_polytomies_dendropy`: the first two children are joined under a new node, which becomes the last child |
| `disco.py --no-decomp` (rooting, tagging) | `disco_root`, `disco_tag`: DISCO's minimum-score rooting and tagging, including treeswift's child orders and tie-breaking |
| `disco.py` (decomposition), PAUP `contree all / majrule le50` | `disco_decompose`, `greedy_consensus_family`: species omitted from a decomposed tree join the complement of every split, as in PAUP |
| `wQFM-GDL-v1.0.3.jar` | `GdlData` (species-set DAG, distinct speciation tripartitions), `GdlScorer` (an `IScorer`), the existing `Search` |

## A bug in the Java version

`InternalNode.convertToString` deduplicates speciation tripartitions with a key that sorts the parent-side species set together with the two child sets. So two tripartitions that differ only in which set lies on the parent side are merged, and are then counted with the roles of whichever came first. The score is not symmetric in those roles, so this is wrong.

The C++ key keeps the two child sets unordered and the parent set separate. `tools/gdl/build_java_gdl.sh` builds two Java versions:

- `build/gdl-java`: as released.
- `build/gdl-java-fixed`: only this key is changed.

The C++ results equal the fixed one.

How much the bug matters depends on the data:

- **SIM200 (one extra copy, 250 genes):** the key merges 10 of 58,608 tripartitions. All are too small to hold a quartet, so scores and the tree are unchanged.
- **S25:** 5 of 23 subproblems score differently, and the final tree differs by one split.

## Verification

| Check | Result |
|---|---|
| polytomy resolution, rooting, decomposition vs DendroPy + `disco.py` | identical, tree by tree, on S25, fungi16 (7,180 families) and SIM200/SIM500 replicates (up to 1,000 families, 2 M nodes, 88,225 decomposed trees) |
| consensus vs PAUP's | split for split on 3 SIM200/SIM500 conditions (198–488 splits) |
| `tests/gdl_brute_check.cpp` | 2,000 random cases (duplications, losses, nested dummies, 1–4 threads): score, every real and dummy gain, swaps, batches, kappa 0. On complete single-copy trees it also equals `Scorer` (the wQFM-TREE objective). 0 failures |
| `tests/gdl_java_check.cpp` vs `gdl-java-fixed` dumps | every score and gain equal (largest difference 5e-12 relative) on all 23 S25, all 13 fungi16 and 60 SIM200 subproblems; 59 of the SIM200 subproblems have dummy taxa |
| final trees | identical to `gdl-java-fixed` on S25 and fungi16, and to the published Java trees on SIM200 (250 and 1,000 genes) |
| threads | byte-identical output with 1 and 4 threads |

## Performance

All numbers are from a MacBook M3. FastTree was running on all cores in the background, so the times are upper bounds.

| Data | Java wQFM-GDL | C++ |
|---|---|---|
| SIM200, 1 extra copy, ILS 25%, 250 genes | 1,407 s, 1.7 GB | 15 s (4 threads), 0.3 GB |
| SIM200, same condition, 1,000 genes | ~23 min in the paper (server) | 40 s (4 threads), 0.9 GB |
| SIM500, 3 extra copies, loss/dup 0.1, 1,000 genes (2.0 M gene-tree nodes, 1.73 M distinct speciation tripartitions) | 20-22 h and 16 GB in the paper (server) | 853 s (4 threads, machine swapping), 3.4 GB |

On the SIM500 replicate the C++ tree has RF 9.6% to the true species tree. The stored Java trees for that replicate, which come from earlier normalisation variants, have 9.2% and 9.8%, and ASTRAL-Pro3 has 11.2%. The top-level subproblem alone took about 340 s there: 1,503 FM moves, each a sweep over 1.73 M tripartitions.

These C++ times predate the pruning of tripartitions that cannot score (first item below). With it, on an idle machine: SIM200 1,000 genes 1.9 s and SIM500 79 s (4 threads), same trees.

Where the time goes now (500 species, 1,000 true families, one thread, 37 s): FM passes 70%, starting bipartitions 20%, subproblem setup 5%. Every FM move and every starting-bipartition candidate is a sweep over the subproblem's kept tripartitions. So, as in TREE mode, the largest subproblems dominate: the top one alone takes about half of the run.

Optimizations so far:

- **Only tripartitions that can score are kept, and child subproblems start from their parent's.** A tripartition is kept if four distinct units fit one of its SQ class types: two units in each child part, or two in one child part, one in the other and one on the parent side. A real taxon lies in one part; a dummy can lie in several, so the test is Hall's condition over the three parts. A child's units are unions of its parent's, so a dropped tripartition can never score again.
  - The earlier rule kept every tripartition with four distinct units in its three parts together. Deep subproblems are mostly dummies, and there most such tripartitions hold no class: on 500 species (1,000 true families, 3 extra copies) 84–97% of those kept in subproblems below 250 units, and 46% at the top. The 444 subproblems of 4–15 units took 46% of the run.
  - Dropping them gives the same trees; the measured speed-ups are in the table after this list.
  - The class-mean weighted scorer now keeps the same tripartitions; see [Class-mean weighting](#class-mean-weighting---weight-supportlengthhybrid).
- **The locus-aware weights come from per-component sparse counts per nesting dummy**, summed up the DAG, instead of walking every species of every tripartition. This cut setup by 5×.
- **Real units are counted, and gains pushed down, only on the components that hold real units** below active tripartitions.
- **Gains use closed forms**: a moved unit changes only a few of the pair weights F, W and L (as Java's `transferRealTaxon` and `transferDummyTaxon` do). This cut FM time by about 25%.
- **Starting-bipartition candidates can be scored as one sequence of taxon moves** (`--init-moves`, default `auto`). A tripartition's score is affine in the real counts of its parent side, and the parent side of a node is the union of the sibling parts at its speciation ancestors. So the score is a sum of per-tripartition terms plus one term per speciation node, and a move recomputes only the nodes above the moved species' leaves. A batch sweep runs over components shared by many trees, but a move runs over tree nodes, so this pays only for the largest subproblems of species-rich inputs. On one thread, the step takes 18 s instead of 32 s on 1,000 species (1,000 estimated families) and 5.5 s instead of 7.3 s on 500. On 1KP and SIM500 the rule keeps the batch. The trees are the same. The class-mean weighted scorer (below) has its own move scorer and gains more, because its passes are per tree: on the SIM500 replicate with hybrid weights, 62 s instead of 206 s.

Pruning the tripartitions that cannot score, before and after. Same trees, FM passes and moves in every row; also the same trees on all 199 SIM200 weighted-test replicates, with `--no-compress`, and with 1 and 4 threads. MacBook M3, otherwise idle:

| Data | Threads | Before | After |
|---|---|---|---|
| SIM200, 1 extra copy, ILS 25%, replicate 01, 1,000 genes | 4 | 8.3 s, 1.26 GB | 1.9 s, 0.23 GB |
| 1KP, 9,237 trees, 83 species | 4 | 11.3 s, 1.77 GB | 4.4 s, 0.80 GB |
| SIM500, 3 extra copies, loss/dup 0.1, replicate 01 | 4 | 221 s, 3.0 GB | 79 s, 1.3 GB |
| 500 species, 1,000 true families (3 extra copies, loss/dup 1, ILS 25%) | 1 | 204 s, 0.98 GB | 37 s, 0.54 GB |
| 1,000 species, 1,000 estimated families (same rates, 100 bp) | 1 | 909 s, 1.93 GB | 137 s, 1.18 GB |

Merging tripartitions that the score cannot tell apart would gain little. In the first 60 SIM200 subproblems only 9% of them are mergeable, even after identifying components by their real units, because the locus-aware dummy weights differ.

### Memory and threads

**Child subproblems are set up when they are solved.** A subproblem used to set up both children's scorers, including their starting bipartitions, before freeing its own scorer. The second child's scorer then waited in memory while the first child's whole subtree was solved, at every level of the recursion. Now the GDL scorers give the search a stub that holds only what `setup_child` reads: the kept tripartitions, the dummy pool and the thread pool. The search frees the parent's scorer first, then sets up each child just before solving it. The work and the trees are the same.

- This matters most for the weighted scorer, whose state per subproblem is large. On the SIM500 replicate with hybrid weights and 8 threads (pc777), peak memory fell from 6.1 to 3.2 GB.
- With the weighted pruning as well, alternating runs went from 7:41 and 7:45 at 5.9 GB to 6:40 and 6:38 at 2.6 GB.
- Unweighted peaks are set by the top subproblem, so they change little: by −3% to +7% in the runs below.

**The DAG loops of large threaded sweeps run level by level.** Each sweep counts the real units of every local component bottom up. With gains, it also pushes the tripartitions' deltas top down.

- **Before.** Both loops were serial. On 1,000 species with 16 threads (pc777), they took 79 s of the top subproblem's 99 s of sweeps.
- **Now.** With at least 8 threads and 65,536 local components, both run as one parallel loop over blocks of 64 components in level order. The thresholds are `level_threads`, `level_min` and `level_block` in `gdl_scorer.hpp`. Each component waits only for the components it reads.
- **Same sums.** The tripartitions write their deltas into slots ordered by component. Each component adds its slots, then its parents' totals, in the order the serial loops used. So every sum is the same to the last bit, and `gdl_brute_check` compares the two paths bitwise.
- **Fewer threads.** Below 8 threads the level loops cost more than they save: on 500 species, +70% with 2 threads and +16% with 4. So they are off there.
- **One thread.** The serial loops compile as before: the level loops are out of line, and the tripartition loop has a separate instance for each path. A first version shared the code and slowed one-thread runs by 5%.

The table compares 3fbfb20 with the current code in alternating runs. Every run gave the same tree. The inputs are true gene-family trees: 1,000 families, 3 extra copies, loss/dup 1, ILS 25%. The machines are pc777 and pc778 (2 × 8-core Xeon E5-2630 v3), with one hardware thread per core.

| species | threads | 3fbfb20 | now |
|---|---|---|---|
| 500 | 1 | 2:50, 2:48, 2:49 | 2:51, 2:50, 2:50 |
| 500 | 2 | 2:29 | 2:27 |
| 500 | 4 | 1:54 | 1:52 |
| 1,000 | 8 | 5:32, 5:23 | 5:21, 5:21 |
| 1,000 | 16 | 4:25 | 3:45 |
| 2,000 | 4 | 28:09 | 28:02 |
| 2,000 | 16 | 18:57 | 15:42 |

## Anchor-branch support weighting (removed)

Commit 8cfecc6 added an experimental weighting (GDL mode, support only; later `--gdl-anchor-weights`). It has been removed: the class-mean weighting of the next section ties it with support weighting and beats it with hybrid weighting. Its results are kept here for comparison. It weighted each SQ class by the supports of the branches from its anchor (a speciation node u) to the children on its quartet's internal path:

- a class with its pair in one child part weighs s, the support of the branch to that child;
- a class with a pair on both child sides weighs 1 − (1 − s0)(1 − s1); at the root the two branches are one branch, so it weighs s;
- a branch without support counts as 0.

Every member gene quartet of the class has these branches on its internal path, so the weight is a lower bound of the weighted-ASTRAL support weight 1 − Π(1 − s) over the whole path. The score stayed linear in three weights per tripartition, so equal tripartitions still merged and the scorer kept its speed.

Branch supports now survive preprocessing: parsing, polytomy resolution, DISCO rerooting (supports move with their branches) and unifurcation suppression. `tests/gdl_brute_check.cpp` checks this on random trees, and on SIM200 all 250,752 supported branches of 1,000 FastTree gene-family trees came through unchanged. The weighted scorer passed the same brute-force checks, with class weights taken from each enumerated quartet's own path, and it equalled the unweighted scorer when every support was 1.

On the 199 SIM200 replicates of the weighting test (`experiments/gdl-weighted`, 1,000 FastTree gene-family trees each), mean RF to the true species tree:

| condition | GDL | GDL, anchor-branch weights | DISCO + wQFM-TREE-C | DISCO + support | DISCO + hybrid |
|---|---|---|---|---|---|
| dup0_ILS25 | 3.43 | 3.41 | 3.43 | 2.85 | 2.50 |
| dup0_ILS70 | 6.59 | 6.67 | 6.59 | 6.41 | 5.91 |
| dup0.25_loss0.1 | 4.72 | 4.32 | 4.75 | 4.24 | 3.71 |
| dup0.25_loss1 | 4.92 | 5.00 | 5.10 | 4.86 | 4.65 |
| dup1_ILS25 | 2.55 | 2.37 | 2.63 | 2.30 | 2.25 |
| dup1_loss0.1 | 4.09 | 3.76 | 4.17 | 3.99 | 3.89 |
| dup1_loss1 | 5.53 | 5.10 | 6.29 | 5.43 | 5.30 |
| dup3_ILS25 | 2.45 | 2.10 | 2.50 | 2.32 | 1.94 |
| dup3_loss0.1 | 3.51 | 3.36 | 4.24 | 4.07 | 4.07 |
| dup3_loss1 | 4.14 | 4.02 | 4.92 | 4.37 | 4.62 |
| all | 4.19 | 4.00 | 4.46 | 4.08 | 3.88 |

How the anchor-branch weights compare, as better / tied / worse replicates (sign-test p):

| against | better / tied / worse | p |
|---|---|---|
| unweighted GDL mode | 85 / 62 / 52 | 0.006 |
| DISCO + support | 80 / 57 / 62 | 0.15 |
| DISCO + hybrid | 73 / 45 / 81 | 0.57 |

The anchor-branch weights help where there are duplications, and they are the best of these methods at dup1 and dup3 with losses.

The dup0 rows of the GDL columns are not GDL mode: these runs used `--mode auto`, which falls back to TREE mode when no species occurs twice in a tree. They are wQFM-TREE-C on the resolved trees, and with weighting, TREE mode then counted a branch without support as fully supported (DISCO + support counts it as 0; TREE mode now does too, see `--support-default` in the README). The dup0 values of the anchor-branch column (3.41, 6.67) are those of DISCO + support with missing supports counted as 1. The pooled comparisons above include these rows.

## Class-mean weighting (`--weight support|length|hybrid`)

In GDL mode, `--weight` weights every SQ class by the mean, over its member gene quartets, of each member's weighted-ASTRAL weight. A member picks one copy of each of the class's four species inside that species' part. Its weight is computed as wQFM-TREE-C's WScorer weights a quartet:

- support: 1 − Π(1 − s) over the branches between the member's two anchor nodes;
- length: exp(−total length of its four pendant paths);
- hybrid: the product of the two.

The class weight is this mean times the locus-aware weights, so a class still counts once, as in GDL-T. A branch without support counts as 0 (`--support-default D` changes this, as in TREE mode; branches added by polytomy resolution always count as 0) and one without length as 0, and the root's two branches are one branch. With every support 1 and every length 0 the objective is the unweighted GDL objective, and on complete single-copy trees it is WScorer's. The scorer is `WGdlScorer` in `src/wgdl.{hpp,cpp}`.

How it is computed:

- **Leaf weights.** Each leaf weighs ω/n, where n is the number of copies of its species in its part. The mean over members then becomes an ordinary leaf-weighted sum.
- **One pass per speciation cluster.** Within a cluster (speciation nodes joined by parent–child edges) n and ω are constant. So one bottom-up pass gives every part's singles and pair sums, the latter both plain and discounted by Π(1 − s). Each pass also keeps per-dummy sums for the exclusions within one unit. The parent side's singles come from a top-down recursion.
- **Gains.** Real taxa's gains come from an adjoint pass: the score is multilinear in each real taxon's side, and the squares of copies of one species are written as exact polynomials. Dummy taxa's gains are exact per anchor: an anchor's value is a function of its part sums and of a few sums over its dummies and dummy pairs. One pass over the anchor's dummy pairs gives how each of these sums changes when any one dummy moves.
- **Contraction per subproblem.** A subtree whose leaves all belong to one unit enters a pass as a single leaf: all its pairs are excluded anyway, as same-species or same-dummy pairs.
- **Only tripartitions that can score are kept**, by the unweighted scorer's rule (see [Performance](#performance)), and child subproblems start from their parent's. Only the clusters of the kept tripartitions and the clusters above them get passes. The parent-side recursion runs only along the paths from the root to the kept nodes.
- **Dummy weights per cluster.** All tripartitions of a cluster see the same species: a node's two child parts and its parent side together are its parent's. So they all have the same locus-aware weights, and a cluster's pass takes them from any kept tripartition of the cluster. A cluster above the kept ones without one of its own gets a pass only for the real taxa's parent-side sums, and its dummies get no weight there.

| check | result |
|---|---|
| `tests/wgdl_brute_check.cpp` vs explicit enumeration of every member gene quartet (random multi-copy trees with dummies, NaN supports and lengths, duplications at the root, ≥4 copies; every third trial with many trees and small dummies) | score at κ 1 and 0, every real and dummy gain by moving it and recomputing, swaps, batch scores, move sequences, 1 vs 3 threads bitwise. Both children of the bipartition, set up from the parent's kept tripartitions: the same tripartitions as a set-up from all of them, bitwise the same score and gains, and score at κ 1 and 0 and every gain as the reference. Every kept tripartition of a cluster has the same dummy weights. 8 seeds × 300 trials, about 80,300 checks, no failures; they include 1,220 clusters whose top tripartition is dropped while a lower one is kept |
| reductions | supports 1 and lengths 0 give the unweighted GDL scorer; complete single-copy trees give WScorer for support, length and hybrid |
| planted mutations | all 34 caught except two that cannot change results (one only lowers contraction; one only affects clusters that never get passes). Taking a cluster's dummy weights from its top tripartition again, with the pruning on, fails 2,348 checks (seed 1, 300 trials) |
| contracted vs uncontracted scorer, SIM200 | identical trees on 18 hybrid, 4 support and 2 length replicates |
| only tripartitions that can score vs all with four units (3fbfb20) | identical trees on replicate 01 of the 8 SIM200 conditions with duplications (hybrid, 1 and 4 threads; support and length on 3 of them with 4 threads and 1 with 1 thread), on the SIM500 replicate and on 1,000 species (hybrid, 1 and 4 threads) |
| threads | identical trees with 1 and 4 threads (SIM200; S25 in `tools/check.sh`) |

On the 199 SIM200 replicates, class-mean hybrid weighting, mean RF % on the 159 replicates with duplications:

| condition | GDL, class-mean hybrid | DISCO + hybrid | GDL, anchor-branch | GDL | ASTRAL-Pro3 (stored) | class-mean vs GDL | class-mean vs DISCO + hybrid |
|---|---|---|---|---|---|---|---|
| dup0.25_loss0.1 | **3.66** | 3.71 | 4.32 | 4.72 | 5.91 | 14/2/4 | 8/7/5 |
| dup0.25_loss1 | **4.41** | 4.65 | 5.00 | 4.92 | 6.14 | 9/4/6 | 9/6/4 |
| dup1_ILS25 | **2.05** | 2.25 | 2.37 | 2.55 | 3.18 | 14/3/3 | 9/7/4 |
| dup1_loss0.1 | **3.38** | 3.89 | 3.76 | 4.09 | 5.05 | 13/3/4 | 13/2/5 |
| dup1_loss1 | **4.90** | 5.30 | 5.10 | 5.53 | 6.92 | 10/4/6 | 8/9/3 |
| dup3_ILS25 | **1.84** | 1.94 | 2.10 | 2.45 | 3.31 | 15/4/1 | 7/9/4 |
| dup3_loss0.1 | **3.23** | 4.07 | 3.36 | 3.51 | 4.67 | 8/7/5 | 16/1/3 |
| dup3_loss1 | 4.14 | 4.62 | **4.02** | 4.14 | 5.28 | 8/5/7 | 13/1/6 |
| all 159 | **3.45** | 3.80 | 3.75 | 3.98 | 5.05 | 91/32/36, p = 1e-6 | 83/42/34, p = 7e-6 |

The comparison columns count replicates where class-mean hybrid is better / tied / worse; p is the sign test. Against the anchor-branch weights it is 77/39/43 (p = 0.002). The dup0 conditions are left out because those runs fall back to TREE mode (see the previous section).

Support and length weighting alone, same 159 replicates:

| condition | GDL, class-mean support | GDL, anchor-branch support | DISCO + support | GDL, class-mean length | DISCO + length | GDL |
|---|---|---|---|---|---|---|
| dup0.25_loss0.1 | 4.39 | 4.32 | 4.24 | **4.22** | 4.39 | 4.72 |
| dup0.25_loss1 | 4.86 | 5.00 | 4.86 | **4.68** | 5.05 | 4.92 |
| dup1_ILS25 | **2.20** | 2.37 | 2.30 | 2.53 | 2.55 | 2.55 |
| dup1_loss0.1 | **3.66** | 3.76 | 3.99 | 3.86 | 4.32 | 4.09 |
| dup1_loss1 | 5.35 | **5.10** | 5.43 | 5.58 | 6.11 | 5.53 |
| dup3_ILS25 | 2.12 | **2.10** | 2.32 | 2.25 | 2.35 | 2.45 |
| dup3_loss0.1 | 3.43 | 3.36 | 4.07 | **3.33** | 4.27 | 3.51 |
| dup3_loss1 | **3.81** | 4.02 | 4.37 | 4.12 | 4.87 | 4.14 |
| all 159 | **3.72** | 3.75 | 3.94 | 3.81 | 4.23 | 3.98 |

Paired over the 159 (better / tied / worse, sign test):

| comparison | result |
|---|---|
| class-mean support vs GDL | 73/46/40, p = 0.003 |
| class-mean support vs DISCO + support | 73/49/37, p = 0.0008 |
| class-mean support vs anchor-branch support | 41/79/39, p = 0.91 |
| class-mean length vs GDL | 63/57/39, p = 0.02 |
| class-mean length vs DISCO + length | 83/44/32, p = 2e-6 |
| class-mean hybrid vs class-mean support | 74/51/34, p = 0.0002 |
| class-mean hybrid vs class-mean length | 76/45/38, p = 0.0005 |

Each weighting beats unweighted GDL mode and the same weighting on the DISCO-decomposed trees. Support and length alone are about equal (64/40/55, p = 0.46), and together (hybrid) they are clearly better than either. Class-mean support and anchor-branch support are equal overall; the anchor-branch weights do best only at dup1_loss1 (9 vs 2 replicates, p = 0.07), where class-mean hybrid is better than both.

Speed (MacBook M3 running other jobs, so the times are upper bounds):

| data, 4 threads | GDL, unweighted | class-mean, first version | class-mean, contracted |
|---|---|---|---|
| SIM200 dup1_ILS25/01, 1,000 genes | 35.5 s | 174 s | 34 s |
| 16 SIM200 replicates, 2 per condition with duplications | | 4,693 s in total | 966 s in total |
| SIM500 dup3_loss0.1/01, 1,000 genes (the replicate in the performance section, here without swapping) | 221 s, 3.4 GB | | 374 s, 3.7 GB |

On that SIM500 replicate, class-mean hybrid's tree has RF 5.02% against 9.64% for unweighted GDL mode (stored ASTRAL-Pro3: 11.24%); one replicate only.

In the first version, every starting-bipartition candidate and every FM step swept every tree of every subproblem in full, and moving a dummy re-evaluated each anchor (O(D³) per anchor). Contraction makes the sweeps shrink with recursion depth, and the per-anchor dummy sums make dummy gains O(D + dummy pairs). On one thread, a SIM200 run then spent about 29% in starting-bipartition scores, 38% in FM steps and 34% in subproblem setup; a third of the setup was the activity filtering that the unweighted scorer also does.

**Only tripartitions that can score.** The weighted scorer now drops the tripartitions without an SQ class of four distinct units, as the unweighted scorer does, and child subproblems start from their parent's kept ones. Before, it kept every tripartition with four units in its parts together. Its passes took a cluster's dummy weights from the cluster's top tripartition, and that one can be dropped while a lower one in the cluster is kept (`wgdl_brute_check` meets this in about one cluster per two trials). All tripartitions of a cluster have the same weights (see "Dummy weights per cluster" above), so a pass now takes them from any kept tripartition of its cluster.

A dropped tripartition only ever added rounding noise. On SIM200 dup3_loss1/01, the old scorer evaluated dropped tripartitions 28.8 M times. 1.9% of these values were not exactly 0, and the largest was 8.6e-16, at most 1e-17 of the subproblem's largest score. The trees are the same as before (table above).

Before (3fbfb20) and after, run back to back on a MacBook M3 that was otherwise idle, hybrid weighting; memory is the peak footprint:

| data | threads | before | after |
|---|---|---|---|
| SIM200, replicate 01 of the 8 conditions with duplications, 1,000 genes each | 1 | 328 s in total, 0.71–1.96 GB | 245 s, 0.44–1.01 GB |
| same | 4 | 124 s in total, 0.96–2.78 GB | 93 s, 0.45–1.16 GB |
| SIM500 dup3_loss0.1/01, 1,000 genes | 1 | 710 s, 4.95 GB | 625 s, 3.39 GB |
| same | 4 | 305 s, 6.18 GB | 272 s, 4.35 GB |
| 1,000 species, 1,000 estimated families (the input of the performance section's last row) | 1 | 849 s, 3.65 GB | 667 s, 2.79 GB |
| same | 4 | 387 s, 12.0 GB | 316 s, 3.26 GB |

Setup falls to between a half and a quarter of its old time (one thread: SIM500 108 → 51 s, 1,000 species 226 → 74 s), and memory falls by a quarter to three quarters. The runs are only 1.1–1.35x faster, though (up to 1.6x on single SIM200 replicates), against 2.6–6.6x for the unweighted scorer, because most of a weighted run is FM passes over the largest subproblems. There nearly every kept tripartition can score: on SIM200 dup3_loss1/01, 99% of the scored speciation nodes of the top subproblem. FM passes take 516 of 625 s on SIM500 (535 before) and 548 of 667 s on 1,000 species (567 before). In the 1,000-species run, the top subproblem and its first child, with their children's setup, take the first 295 s. In the subproblems below 16 units, 63% of the pass nodes (SIM200 dup3_loss1/01) belong to clusters that are passed only for the real taxa's parent-side sums. Those subproblems take about a quarter of that run's scorer time (9.8 of 36.7 s), so passing only what those sums need could save at most about 15% there.
