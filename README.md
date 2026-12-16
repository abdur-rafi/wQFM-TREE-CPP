# wqfm-tree-cpp

A C++20 reimplementation of [wQFM-TREE](https://github.com/abdur-rafi/wQFM-TREE) (Rafi, Rumi et al.,
*Bioinformatics Advances* 5(1), vbaf053, 2025), aiming to be much faster and lighter on memory, with
multithreading, while running the same search as the published Java version.

**Status: Phase 3 done; ASTRAL-II benchmark done.**
- `build/wqfm-tree` runs the full algorithm without PAUP, and its output is byte-identical for any
  thread count.
- **Same trees as Java.** It matches the Java version on every test, including the published 1KP
  plant tree. On the paper's ASTRAL-II datasets, Java-trace replays agree number by number, and over
  1,101 runs accuracy equals the published trees.
- **Speed and memory.** On an 8-core laptop it is 110–240× faster than the Java times in the paper,
  with about 1/6–1/9 of the memory.

See [docs/astral2-results.md](docs/astral2-results.md) and [docs/phase3-status.md](docs/phase3-status.md).

**GDL mode (wQFM-GDL-T).** The same program also runs [wQFM-GDL](https://github.com/abdur-rafi/wQFM-GDL)
on multi-copy gene-family trees (gene duplication and loss): `--mode gdl`, or automatically when a species
occurs twice in a gene tree. The whole Java pipeline is native here: DendroPy's polytomy resolution, DISCO's
rooting, tagging and decomposition, PAUP's greedy consensus, and the speciation-driven-quartet search. Every
subproblem's score and gains equal the Java version's, with one bug fixed (see
[docs/gdl-status.md](docs/gdl-status.md)), and the output is byte-identical for any thread count. GDL mode can
also weight quartets by gene-tree branch support and length (`--weight`, class-mean weighting).
**How to run it, and the input and output formats: [docs/gdl-usage.md](docs/gdl-usage.md).**

The repository also contains:

- `prototype/gainsweep.cpp`: the core of one FM iteration at the top level (score, gains of every
  taxon, taxon moves, one full FM pass). It reproduces the Java results **bit for bit** and runs
  19–78× faster single-threaded.
- Validation tools: brute-force quartet-enumeration checkers, and a harness that runs the Java and
  C++ code on the same input and compares every gain, every FM move and the final partition.
- Measurement tools: instrumentation for a copy of the Java code, a coalescent simulator, and a
  log analyzer.

See [docs/plan.md](docs/plan.md) for the design and phases, [docs/phase0-results.md](docs/phase0-results.md)
for the Phase 0 measurements, [docs/phase1-status.md](docs/phase1-status.md) for the Phase 1 validation,
[docs/phase2-status.md](docs/phase2-status.md) for the Phase 2 optimizations,
[docs/phase3-status.md](docs/phase3-status.md) for multithreading and the built-in consensus, and
[docs/astral2-results.md](docs/astral2-results.md) for validation, accuracy and speed on the paper's
ASTRAL-II datasets (and the kernel work done there), [docs/oracle-experiment.md](docs/oracle-experiment.md)
for the oracle experiment (initial bipartitions from the true species tree),
[docs/gdl-usage.md](docs/gdl-usage.md) for running GDL mode, and [docs/gdl-status.md](docs/gdl-status.md) for
the GDL port's validation, weighting and performance.

## Layout

| Path | Contents |
|---|---|
| `src/` | the C++ implementation (`wqfm-tree`): parser, forest, scorer, consensus split, search, thread pool, greedy consensus, trace/replay; `qfm.cpp`: wQFM (2020) on explicit weighted quartets (`--quartets`); `qscore` (exact quartet score of a species tree) |
| `tests/brute_check.cpp` | C++ scorer, polytomy resolution and quartet score vs explicit quartet enumeration |
| `src/gdl_prep.*`, `src/gdl_scorer.*`, `src/wgdl.*` | GDL mode: DendroPy/DISCO-equivalent preprocessing, the consensus of decomposed trees, species-set DAG and speciation tripartitions, the speciation-driven quartet scorer; `wgdl.*`: the class-mean weighted GDL scorer (`--weight` in GDL mode) |
| `tests/gdl_brute_check.cpp`, `tests/gdl_prep_check.cpp`, `tests/gdl_java_check.cpp`, `tests/wgdl_brute_check.cpp` | GDL scorer vs explicit enumeration of speciation-driven quartet classes; preprocessing vs DendroPy/DISCO/PAUP output files; scores and gains vs Java wQFM-GDL dumps; weighted GDL scorer vs explicit enumeration of member gene quartets |
| `tools/gdl/` | builds Java wQFM-GDL (as released, and with the tripartition key fixed) with dump and trace hooks |
| `tests/bench_scorer.cpp` | kernel micro-benchmark (ns per node, checksum of all results) |
| `tools/astral2/` | ASTRAL-II runs scored against true and published trees; Java/C++ validation batches; `run_methods.py`: weighted ASTRAL, TREE-QMC or wQFM-TREE sweeps (parallel single-thread jobs, resumable) |
| `tools/oracle/` | oracle experiment: default vs true-tree initial bipartitions, quartet scores and FN rates |
| `tools/weighted/` | low-support contraction baseline; `compare_fn.py`: paired FN comparison of two sweeps (sign test) |
| `prototype/gainsweep.cpp` | Phase 0 top-level gain sweep and FM pass (multithreaded) |
| `tools/java/` | `TopLevelBench`, `BruteCheck`, `CompressCheck`, `Phase0Stats` + `instrument.py`, `Trace` + `trace_instrument.py` |
| `tools/build_java.sh` | builds the Java reference and instrumented copies from the parent wQFM-TREE `src/` |
| `tools/check.sh` | all correctness checks (`make check`) |
| `tools/compare/` | `validate.sh` (full search: Java trace vs C++ run and replay), `qfm_compare.sh` (`--quartets` vs the wQFM v1.4 jar), `trace_compare.py`, `rf.py`, `compare.sh` (prototype) |
| `tools/phase0/` | Phase 0 measurement on any gene-tree file, and the log analyzer |
| `tools/greedy_consensus.py` | PAUP-free greedy consensus (complete gene trees) and Newick cleaning |
| `tools/sim/` | multispecies-coalescent simulator used for the synthetic measurements |

This repository lives inside a wQFM-TREE checkout and is ignored by it. The Java tooling compiles
from a copy of `../src`, so the upstream sources are never modified.

## Build and run

Requirements: a C++20 compiler with `<barrier>` (Apple clang 16, GCC ≥ 11, clang ≥ 14), a JDK
(tested with 21), and Python 3.

```sh
make            # build/wqfm-tree, build/qscore, build/brute_check, build/bench_scorer, build/gainsweep
make java       # Java reference + instrumented builds (from ../src; override with WQFM_TREE_DIR=...)
make gdl-java   # Java wQFM-GDL builds for the GDL checks (from ../../wQFM-GDL)
make check      # brute-force checks + exact Java/C++ agreement; fails on any mismatch
                # (GDL_PYTHON=<python with dendropy and treeswift> adds the DendroPy/DISCO comparison)

# species tree (built-in greedy consensus; or pass one with -c, e.g. PAUP's as in run.sh)
build/wqfm-tree -i <gene trees> -o <output> [-c <consensus tree>] [-t <threads>]
                [--write-consensus <file>] [--relative-eps] [--fm-keep-flips] [--fm-patience K]
                [--resolve-polytomies] [--taxa-order <file>] [--trace <file>] [--no-compress]
                [--subproblem-log <file>] [--weight support|length|hybrid] [--support-scale MIN MAX]
                [--support-default D] [--length-scale C] [--support-power P]

# GDL mode: multi-copy gene-family trees (auto-detected; species = label, the text before C, or a gene->species map)
build/wqfm-tree -i <gene-family trees> -o <output> [--mode gdl] [--species-delim C] [-a <gene species map>]
                [-t <threads>] [-c <consensus tree>] [--write-consensus <file>]
                [--write-rooted <file>] [--write-decomposed <file>]
                [--weight support|length|hybrid] [--support-scale MIN MAX] [--length-scale C] [--support-power P]
                [--support-default D]
                                       # class-mean weighting: each quartet class weighted by the mean
                                       # wASTRAL-style weight of its member gene quartets

# wQFM (2020) instead: weighted quartets ("((a,b),(c,d)); w" lines), or gene trees (embedded quartets)
build/wqfm-tree --quartets -i <weighted quartets | gene trees> -o <output> [-t <threads>]
                [--write-quartets <file>] [--quartet-beta B] [--qfm-jdk N] [--resolve-polytomies]

# --quartets against the wQFM v1.4 jar on the same quartets (needs the jar's lib/ next to it)
tools/compare/qfm_compare.sh <wQFM-v1.4.jar> <weighted quartets | gene trees> <out dir>

# quartet score of species trees (exact; ASTRAL's normalised score is the third column)
build/qscore -g <gene trees> [-t <threads>] <species tree file>...

# full-search validation against the Java version on your data
tools/compare/validate.sh <gene trees> <consensus tree> <out dir>

# Phase 0 measurement: compression, initial-split candidates, time split
tools/phase0/run_phase0.sh <gene trees> <out dir> [consensus tree]
```

`--taxa-order` takes `id label` lines or a Java trace. Taxon ids decide ties, and Java numbers taxa in
`HashSet` order, so pass Java's order to reproduce a Java run exactly (see the phase 1 notes on ties).

## Input and output

GDL mode (multi-copy gene-family trees) has its own guide: [docs/gdl-usage.md](docs/gdl-usage.md). This section
covers single-copy gene trees (wQFM-TREE).

**Gene trees (`-i`)**
- One Newick tree per line; lines without `(` are skipped. Trees may be rooted or unrooted.
- Leaf labels are the taxon names. Each taxon may appear at most once per tree: with the default `--mode auto`,
  a repeated label switches to GDL mode; with `--mode tree` it is an error.
- Quoted labels (`'...'`) and comments in square brackets are accepted.
- Polytomies are allowed and scored exactly.
- Trees may miss taxa. The built-in consensus then cannot be built (`the built-in consensus needs complete gene
  trees`), so pass one with `-c`, e.g. PAUP's greedy consensus as the Java wQFM-TREE's `run.sh` does.
- Branch lengths (`:0.12`) and supports (a number as an internal node's label, `(a,b)95:0.12`) are optional and
  used only with `--weight` (support on a 0–1 or 0–100 scale, detected or set with `--support-scale`).

**Consensus tree (`-c`, optional).** A Newick tree on the same taxon names (the first line with `(`). It
provides the initial bipartitions. By default it is built in; `--write-consensus` saves it.

**Output (`-o`).** One line of Newick: the species tree, unrooted (the outermost node has three children),
topology only, with no branch lengths or supports. ASTER's `astral -C -c species.tre -u 2 -o annotated.tre
genes.tre` adds them to this topology if needed.

**Log and exit status**
- Progress messages go to stderr (`--quiet` hides them). Two summary lines with counts and times are always
  printed at the end.
- The exit status is 0 on success, 1 on an error (`error: ...` on stderr) and 2 on a bad command line.

## Notes

- **Threads.** `-t` defaults to 1. Every FM move ends with a parallel loop, so when several jobs
  share a machine, keep their total threads within the core count: oversubscribed runs slow down
  ~10×, not 2×.
- **`--relative-eps`.** Java keeps a longer prefix of FM moves only if its cumulative gain beats the
  best by more than an absolute 1e-5. At large score scales, rounding in the running sum can exceed
  that (see [docs/astral2-results.md](docs/astral2-results.md)); this option uses
  1e-5 + 1e-12 × (sum of |gain| so far). Off by default, so results match the Java version.
- **Full-flip FM passes (`--fm-keep-flips`).** A pass whose best prefix moves every unit returns the
  same bipartition with the sides swapped, so its "gain" is rounding; Java counts it as an improvement
  and starts another pass (up to the limit of six). By default such a pass ends the subproblem's FM
  instead: same trees in our tests, and on ASTRAL-II at 500–1000 taxa these passes were 17–62% of the
  FM work (runs 1.4–2.1× faster). `--fm-keep-flips` restores Java's behaviour, to reproduce its search
  pass by pass (`tools/compare/validate.sh` uses it; replays of a Java trace follow Java either way).
- **`--fm-patience K`.** Ends an FM pass after K moves in a row without a new best prefix instead of
  moving every unit (the kept prefix is the best so far, as before). Traces of ASTRAL-II runs show the
  best prefix is almost always within the first few moves and new bests come at most 5 moves apart,
  apart from rare long climbs. With K = 10 on ASTRAL-II (450 unweighted runs, 9 conditions; 350 hybrid
  runs, 100 and 200 taxa) 88–89% of the trees are identical and the FN rate is unchanged (4.105% →
  4.089% and 3.961% → 3.954%; sign tests p = 0.36 and 1.0); runs are 1.3–1.8× faster at 200 taxa and
  2.7× (unweighted) to 4.8× (hybrid) at 1000 taxa. Experimental and off by default (0): it changes the
  search, so some trees differ from the published algorithm's (Java replays ignore it).
- **Initial bipartitions by moves (`--init-moves auto|on|off`).** Each subproblem scores every
  candidate bipartition its consensus-tree edges give. Scoring them as a batch costs about one pass over
  the gene trees per candidate, so this step grows with the square of the number of taxa; it was ~40% of
  the unweighted single-copy run time at every size from 2,000 to 50,000 taxa. Unweighted wQFM-TREE can
  instead visit the candidates as one sequence of taxon moves (small to large through the consensus
  tree) and update the score after each move. A node's quartet count is a polynomial in its tree's side
  totals, so a move recomputes only the nodes above the moved taxa. `auto` (the default) picks the
  cheaper path per subproblem from a cost estimate. The scores agree with the batch's up to rounding
  (at most 2e-11 of the largest score on 2,000 taxa), below the 1e-9 tolerance within which candidates
  count as tied, so the bipartitions and trees are the same (checked on every subproblem of 2,000-taxon
  runs). At 2,000 taxa and 1,000 gene trees on one thread, the step takes 17.9 s instead of 42.8 s on
  true gene trees and 23.8 s instead of 62.1 s on estimated ones; the top-level subproblem's share drops
  from 14.4 s to 2.6 s. At 5,000 taxa the step takes 59 s instead of 285 s and the run 417 s instead of
  649 s; at 10,000 taxa the top-level subproblem's step takes 18 s instead of 392 s.
  Weighted mode, GDL mode and weighted GDL mode have their own move scorers. In each, a node's or
  tripartition's value is linear in the sums of its parent side, which change along one path per moved
  taxon. Weighted mode gains the most: at 2,000 taxa with hybrid weights (estimated gene trees, one
  thread) the step takes 57 s instead of 365 s, and the run about 710 s instead of 1,017 s. Weighted
  GDL mode (hybrid) on a SIM500 replicate with 3 extra copies takes 62 s instead of 206 s. Unweighted
  GDL mode gains little, because its batch pass already runs over subtrees shared by many trees: 18 s
  instead of 32 s on 1,000 species, 5.5 s instead of 7.3 s on 500, and no change on 1KP or SIM500,
  where the rule keeps the batch. Every input gave the same tree both ways.
- **`--resolve-polytomies`.** Resolves gene-tree polytomies arbitrarily before the search, replacing
  the upstream `runResolvingPolytomy.sh` step. It uses DendroPy's deterministic rule
  (`resolve_polytomies()` without a random generator): join a node's first two children under a new
  node, appended as the last child, until two children remain, so the resolved trees are exactly
  DendroPy's. As in that script, the built-in consensus is still built from the unresolved trees.
  Polytomies are scored exactly without this option, so it is not needed for speed.
- **Branches without support (`--support-default D`).** With `--weight support` or `hybrid`, a branch
  without a support value counts as support D, on the input's scale (as weighted ASTRAL's `-d`). The
  default is MIN of `--support-scale`, i.e. 0 after rescaling, as in weighted ASTRAL: such a branch then
  drops out of 1 − Π(1 − s), as if it were contracted. Earlier versions counted it as fully supported;
  `--support-default` with MAX (1, or 100 for bootstrap-scale supports) restores that. In FastTree gene
  trees these branches are mostly the ones above groups of identical sequences, often of length ~0.
  Branches added by `--resolve-polytomies` always have support 0. If no branch has a support, support
  and hybrid weighting stop with an error.

- **Quartet mode (`--quartets`).** Runs wQFM itself (Mahbub et al. 2021, v1.4 of
  [wQFM-2020](https://github.com/Mahim1997/wQFM-2020)), the quartet-amalgamation algorithm wQFM-TREE derives
  from, instead of wQFM-TREE. `-i` is either weighted quartets in wQFM's format or gene trees, from which the
  embedded quartets are counted (weight: the number of gene trees showing the quartet, as wQFM's
  `-im gene-trees`). Quartets a gene-tree polytomy leaves unresolved are left out; wQFM itself stops at
  such "stars". `--write-quartets` writes the counted quartets in wQFM's format, so the jar can run on the
  same input.
  - *Normalization.* When a subproblem is divided, every quartet with three taxa on one side gets its odd
    taxon replaced by the new dummy taxon, and quartets that thereby become the same quartet are merged into
    one with the **mean** of their weights. The running update is (count · w + w') / (count + 1), where count
    is the number of quartets merged so far (`Config.NORMALIZE_DUMMY_QUARTETS`; not described in the paper).
    This differs from wQFM-TREE's normalization by the number of taxa a dummy stands for.
  - *Ties.* The search follows wQFM's control flow and Java's tie-breaking, including Java `HashMap` iteration
    order where wQFM relies on it: the order of a subproblem's taxa, the order of the new dummy quartets, and
    the leftover taxa of the greedy initial split. Copied maps are sized differently before JDK 19
    (JDK-8281631); `--qfm-jdk 17` (or any N < 19) emulates the older sizing.
  - *Limits.* The mode does not follow the order inside a `HashMap` bin that turns into a tree (9+ keys in one
    bucket of a table of 64+); `wqfm-tree` prints a note when that happens (2 of 218 test runs, both still
    identical). When such a bin holds equal hash codes, Java breaks the ties by `System.identityHashCode`, so
    the jar's own order is not fixed. The mode lists every quartet: the counting keeps 3 · C(n, 4) counters
    (47 MB at 100 taxa) and refuses more than about 210 taxa. wQFM's `-beta dynamic`, branch annotations
    (`-t`) and quartet scores (`-q`) are not implemented; `build/qscore` gives quartet scores.
  - *Validation* (`tools/compare/qfm_compare.sh`, topology of the jar's tree vs ours on the same quartets):
    identical on every weighted-quartet file bundled with wQFM-2020, including the 48-taxon avian data
    (584K quartets). Also identical on 100 replicates of the ASTRAL-II 10-taxon condition (true and
    estimated gene trees), on 100 subsets of 5 or 20 genes (many tied weights), with `--quartet-beta`
    0.5, 0.8 and 1.5 on three inputs, and on 100-taxon replicates (2 with 10 genes, 3 with 1000). At 100
    taxa and 1000 genes (11.8–12.2M quartets) the jar takes 1,182–1,509 s; `wqfm-tree --quartets` takes 45 s
    on one thread (13 s of it counting quartets) or 23 s on four. The tree does not depend on the thread
    count.
- **exFAT drives.** macOS writes `._*` AppleDouble files next to every file it writes on exFAT.
  The scripts filter them out, and `.gitignore` ignores them. If git reports "non-monotonic index",
  delete `.git/objects/pack/._*`.
- **Upstream build quirks.** The upstream Java tree does not compile as-is (the legacy v1 classes
  are out of date). `tools/build_java.sh` excludes them; the algorithm (`Main` → `QFM2` → `*v2`
  classes) is unaffected.
