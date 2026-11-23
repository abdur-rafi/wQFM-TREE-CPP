# GDL mode: wQFM-GDL-T in C++

This document describes how the C++ program runs wQFM-GDL-T (Rafi, Rumi, Hakim, Bayzid, RECOMB-CG 2026) and how the port was checked.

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

Where the time goes (1,000 genes, one thread, after the optimizations below): about two thirds is the per-tripartition sweep that every FM step and every starting-bipartition candidate needs, one sixth is setting up subproblems, and the rest is the serial sums over the species-set DAG.

Optimizations so far:

- **Child subproblems start from their parent's active tripartitions.** A child's units are coarser than its parent's, so a tripartition that has fewer than four distinct units stays that way.
- **The locus-aware weights come from per-component sparse counts per nesting dummy**, summed up the DAG, instead of walking every species of every tripartition. This cut setup by 5×.
- **Real units are counted, and gains pushed down, only on the components that hold real units** below active tripartitions.
- **Gains use closed forms**: a moved unit changes only a few of the pair weights F, W and L (as Java's `transferRealTaxon` and `transferDummyTaxon` do). This cut FM time by about 25%.

Merging tripartitions that the score cannot tell apart would gain little. In the first 60 SIM200 subproblems only 9% of them are mergeable, even after identifying components by their real units, because the locus-aware dummy weights differ.

## Experimental: anchor-branch support weighting

`--weight support` in GDL mode weights each SQ class by the supports of the branches from its anchor (a speciation node u) to the children on its quartet's internal path:

- a class with its pair in one child part weighs s, the support of the branch to that child;
- a class with a pair on both child sides weighs 1 − (1 − s0)(1 − s1); at the root the two branches are one branch, so it weighs s;
- a branch without support counts as 0.

Every member gene quartet of the class has these branches on its internal path, so the weight is a lower bound of the weighted-ASTRAL support weight 1 − Π(1 − s) over the whole path. The score stays linear in three weights per tripartition, so equal tripartitions still merge and the scorer keeps its speed.

Branch supports now survive preprocessing: parsing, polytomy resolution, DISCO rerooting (supports move with their branches) and unifurcation suppression. `tests/gdl_brute_check.cpp` checks this on random trees, and on SIM200 all 250,752 supported branches of 1,000 FastTree gene-family trees came through unchanged. The weighted scorer passes the same brute-force checks, with class weights taken from each enumerated quartet's own path, and it equals the unweighted scorer when every support is 1.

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

The anchor-branch weights help where there are duplications, and they are the best method at dup1 and dup3 with losses. Without duplications they change nothing (3.41 against 3.43), while full-path weighting of the same trees reaches 2.85 with supports and 2.50 with the hybrid weights. So the deeper branches of each quartet's path matter. Full class-mean weighting is the next step: every member gene quartet weighted over its whole path, the class weighing the mean over its members.
