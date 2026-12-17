# Running wQFM-GDL (GDL mode)

`build/wqfm-tree` runs **wQFM-GDL-T** (Rafi, Rumi, Hakim, Bayzid, RECOMB-CG 2026) on multi-copy gene-family trees, that is, gene trees shaped by gene duplication and loss as well as incomplete lineage sorting. This page covers:

- how to run it;
- the input and output formats;
- the options.

How the port was checked against the Java version, and its accuracy and speed, are in [gdl-status.md](gdl-status.md).

## Quick start

```sh
make build/wqfm-tree

# leaves labelled with species names, repeated for each copy: ((human,mouse),(human,dog));
build/wqfm-tree -i gene_family_trees.tre -o species_tree.tre -t 4

# leaves labelled species_copy (human_1, human_2, ...): the species is the text before the first "_"
build/wqfm-tree -i gene_family_trees.tre -o species_tree.tre --species-delim _ -t 4

# leaves labelled with gene names, plus a gene -> species map
build/wqfm-tree -i gene_family_trees.tre -o species_tree.tre -a gene_to_species.txt -t 4

# estimated gene trees with branch supports and lengths: weighted (class-mean hybrid weighting)
build/wqfm-tree -i gene_family_trees.tre -o species_tree.tre --species-delim _ --weight hybrid -t 4
```

The `testData/` folder of the [wQFM-GDL repository](https://github.com/abdur-rafi/wQFM-GDL) has two small inputs:

- `S25_genetrees.newick` uses repeated species labels;
- `fungi16_genetrees.newick` uses `species_copy` labels.

```sh
build/wqfm-tree -i testData/S25_genetrees.newick -o s25.tre
build/wqfm-tree -i testData/fungi16_genetrees.newick -o fungi16.tre --species-delim _ -t 4
```

The first line of the log reads `GDL mode (wQFM-GDL-T)` when GDL mode runs. If it does not appear, see [When GDL mode runs](#when-gdl-mode-runs).

## Input

### Gene-family trees (`-i`)

**File layout**
- One tree in Newick format per line, ending with `;`.
- Lines without `(` are skipped, so blank lines and headers are fine.
- A second tree on the same line is an error.

**Tree shape**
- Trees may be rooted or unrooted. The given root is ignored: every tree is rerooted as DISCO does (minimum duplication score), then each internal node is tagged as a speciation or a duplication.
- **Polytomies** are allowed. They are resolved arbitrarily before rooting, with DendroPy's deterministic rule (join the first two children under a new node until two remain), as the Java pipeline does. Single-child nodes are removed.
- **Missing species** are allowed. Trees with fewer than four leaves are read but contain no quartets. The input as a whole needs at least four species.

**Labels, supports and lengths**
- Leaf labels may be quoted (`'...'`, with `''` for a quote character) when they contain spaces or punctuation.
- Comments in square brackets are skipped.
- **Branch lengths** (`:0.12`) and **supports** (a number as the internal node's label, e.g. `(a,b)0.95:0.12`) are optional. They are used only with `--weight`. An internal label that is not a number is ignored.
- Supports may be on a 0–1 or a 0–100 scale. If any support exceeds 1, the scale is taken as 0–100; `--support-scale MIN MAX` sets it explicitly.

### The species of a leaf

Each leaf label is turned into a species name by the first rule that applies:

1. **`-a FILE`:** if the label is in the map, the species the map gives.
2. **`--species-delim C`:** the text before the **first** occurrence of the character C. A label without C is used whole.
3. Otherwise, the label itself.

| Leaf label | Options | Species |
|---|---|---|
| `scer` | (none) | `scer` |
| `scer_1` | `--species-delim _` | `scer` |
| `Homo_sapiens_g1` | `--species-delim _` | `Homo` (the delimiter must not occur in species names; use another one, or a map) |
| `Homo_sapiens\|g1` | `--species-delim '\|'` | `Homo_sapiens` |
| `g17` | `-a map.txt`, with the line `g17 Homo_sapiens` | `Homo_sapiens` |

**The map file (`-a`)**
- One gene per line: the gene label, then the species name, separated by spaces or tabs.
- Blank lines are skipped and further columns are ignored. A line with only one field is an error.
- A leaf that is not in the map falls through to rules 2 and 3, so a forgotten entry quietly becomes a species of its own. Check the species count in the log.

### When GDL mode runs

| `--mode` | Behaviour |
|---|---|
| `auto` (default) | GDL mode if some gene tree contains a species more than once (after the label rules above); otherwise the single-copy wQFM-TREE algorithm. |
| `gdl` | GDL mode always, also on single-copy trees. |
| `tree` | The single-copy wQFM-TREE algorithm. |

**Pitfall: copies with distinct labels.** If copies have distinct labels (`scer_0`, `scer_1`) and neither `--species-delim` nor `-a` is given, every label counts as a separate species. No species then repeats, so auto mode runs single-copy wQFM-TREE on gene names. It usually stops with `the built-in consensus needs complete gene trees`. Add `--species-delim _` or a map.

### Consensus tree (`-c`, optional)

The search starts from bipartitions taken from a greedy consensus tree.

- **Default:** the program builds it from the DISCO-decomposed single-copy trees. This matches PAUP's `contree all / majrule le50` in the Java pipeline: a species missing from a decomposed tree joins the complement side of each of its splits.
- **`-c FILE`:** uses a tree you supply instead. The file holds a Newick tree on the species names; the first line that contains `(` is used.

## Output

### The species tree (`-o`)

One line of Newick:

- leaves are the species names;
- the tree is unrooted, so the outermost node has three children;
- it has no branch lengths or supports.

The fungi16 run above, for example, writes:

```
((kwal,(agos,klac)),(cgla,(scas,(sbay,(smik,(scer,spar))))),((clus,(cgui,dhan)),((cpar,lelo),(calb,ctro))));
```

**Branch lengths and supports.** These are not computed. The Java `wQFM-GDL.sh --annotate-branches` gets them from ASTRAL-Pro3 (ASTER), and the same works on this program's tree:

```sh
astral-pro3 -C -c species_tree.tre -u 2 -o species_tree.annotated.tre gene_family_trees.tre
```

`-C -c` keeps the topology fixed. ASTRAL-Pro3 has to recognise the species: repeated species labels work as they are. For `species_copy` labels, convert them back to repeated species names first, as the Java pipeline does, or give ASTRAL-Pro3 a gene-to-species map.

### Optional files

| Option | Contents |
|---|---|
| `--write-consensus FILE` | the consensus tree the search started from |
| `--write-rooted FILE` | the gene-family trees after polytomy resolution and DISCO rooting, one per line in input order, leaves as species names. With `--weight support` or `hybrid` it includes the supports (rescaled to 0–1); with any `--weight`, the branch lengths. Duplication tags are not written: a node is a duplication exactly when its two child subtrees share a species. |
| `--write-decomposed FILE` | the single-copy trees from the DISCO decomposition (the input of the consensus), unrooted, topology only. There are usually many more lines than input trees; pieces with fewer than four leaves are dropped. |

### Log and exit status

- **Log:** progress goes to stderr, each line prefixed with the elapsed time. `--quiet` hides it; `--progress S` sets how often the search reports, in seconds. Two summary lines are always printed at the end, for example:

  ```
  GDL: species 16, gene-family trees 7180, tripartitions 12132; subproblems 13, FM passes 16, moves 64; 4 threads; 0.12 s
  time (summed over threads): initial bipartitions 0.01 s, FM passes 0.02 s, subproblem setup 0.01 s
  ```

- **Exit status:** 0 on success; 1 on an error, with the message after `error:` on stderr; 2 on a bad command line, with the usage printed.

## Options in GDL mode

| Option | Meaning |
|---|---|
| `-i FILE` | gene-family trees (required) |
| `-o FILE` | output species tree (required) |
| `-t N` | threads (default 1). The output is byte-identical for any N. |
| `--mode auto\|tree\|gdl` | see [When GDL mode runs](#when-gdl-mode-runs) |
| `--species-delim C` | species = the text before the first C (a single character) |
| `-a FILE` | gene → species map |
| `-c FILE` | consensus tree to start from (default: built in) |
| `--write-consensus FILE`, `--write-rooted FILE`, `--write-decomposed FILE` | intermediate trees (see [Optional files](#optional-files)) |
| `--weight support\|length\|hybrid` | class-mean weighting (see [Weighting](#weighting)). Default: unweighted, as in the Java wQFM-GDL. |
| `--support-scale MIN MAX` | rescale supports from [MIN, MAX] to [0, 1]. Default: 0–1, or 0–100 if any support exceeds 1. |
| `--support-default D` | support of a branch that has none, on the input's scale. Default: MIN, so such a branch counts as 0. |
| `--length-scale C` | length weight exp(−C × length) (default 1) |
| `--support-power P` | support weight 1 − Π(1 − s)^P (default 1) |
| `--fm-patience K`, `--fm-keep-flips`, `--relative-eps` | search options, as in single-copy mode (see the README) |
| `--init-moves auto\|on\|off` | how each subproblem scores its starting-bipartition candidates: as one sequence of taxon moves, as a batch, or (`auto`, the default) whichever a cost estimate finds cheaper. The tree is the same. `off` also skips building a per-node table of the gene trees. |
| `--quiet`, `--progress S` | log control |

GDL mode rejects options that only make sense for single-copy wQFM-TREE:

- `--trace`, `--replay`, `--taxa-order` and `--subproblem-log`;
- `--resolve-polytomies` (GDL mode always resolves polytomies);
- the experimental objectives and starting-bipartition options.

## Weighting

By default, GDL mode is the unweighted wQFM-GDL-T. With `--weight`, each speciation-driven quartet class is weighted by the mean, over its member gene quartets, of each member's weighted-ASTRAL weight:

| Weighting | Member weight |
|---|---|
| support | 1 − Π(1 − s) over the branches on the quartet's internal path |
| length | exp(−total length of the four pendant paths) |
| hybrid | the product of the two |

A class still counts once, as in GDL-T.

**When to use it.** Use it on estimated gene trees that carry branch supports (bootstrap, SH-like or aLRT) and branch lengths in substitutions per site. On 159 SIM200 replicates with duplications, mean RF to the true species tree was:

| Method | Mean RF |
|---|---|
| hybrid weighting | 3.45% |
| unweighted GDL mode | 3.98% |
| DISCO-decomposed trees + weighted wQFM-TREE | 3.80% |

Per-condition results, support-only and length-only weighting, and the algorithm are in [gdl-status.md](gdl-status.md#class-mean-weighting---weight-supportlengthhybrid).

**Missing supports.** A branch without a support counts as 0. Branches added when polytomies are resolved always count as 0. `--support-default` changes this for branches that had no support in the input. If no branch has a support, `--weight support` and `--weight hybrid` stop with an error; use `--weight length`, or no weighting.

## Time and memory

All runs below were on an Apple M3 laptop.

| Data | Weighting | Threads | Time | Memory |
|---|---|---|---|---|
| fungi16: 7,180 trees, 16 species | none | 4 | 0.1 s | 0.05 GB |
| SIM200, 1 extra copy, ILS 25%, 1,000 gene-family trees | none | 4 | 1.9 s | 0.2 GB |
| 1KP: 9,237 trees, 83 species, up to 6,030 leaves per tree | none | 4 | 4.4 s | 0.8 GB |
| SIM500, 3 extra copies, 1,000 trees (2.0 M nodes) | none | 4 | 79 s | 1.3 GB |
| same SIM500 replicate | hybrid | 4 | 272 s | 4.4 GB |

Time and memory grow with the total number of gene-tree nodes and the number of distinct speciation tripartitions, so duplication-rich data cost the most. Runs skip the tripartitions that cannot score in a subproblem (see [gdl-status.md](gdl-status.md#performance)). On the inputs above this makes unweighted runs 2.6-4.3x faster than before, with half the memory and the same trees. Weighted runs gain less, 1.1-1.35x with a quarter to three quarters less memory and the same trees, because most of their time goes into the largest subproblems, where nearly every tripartition can score. (The hybrid row above: run back to back, the build without this took 305 s and 6.2 GB of peak memory.)

## Differences from the Java wQFM-GDL (`wQFM-GDL.sh -t`)

- **One binary.** The whole pipeline runs inside one program: label cleaning, DendroPy polytomy resolution, DISCO rooting, tagging and decomposition, PAUP's consensus, and the search. No Java, Python, DendroPy, DISCO or PAUP is needed.
- **Labels.**
  - The Java pipeline always splits labels at `_` and rejects labels with more than one `_`.
  - Here, labels are used whole unless you give `--species-delim _` (which splits at the first `_`) or a map.
  - Repeated species labels work in both.
- **A bug fix.** The Java version merges speciation tripartitions that differ only in which species set lies on the parent side (see [gdl-status.md](gdl-status.md#a-bug-in-the-java-version)). This program keeps them apart, so on some inputs the tree differs from the released jar's (S25: one split). It equals the Java version with that key fixed.
- **Only the tree-based variant (wQFM-GDL-T).** wQFM-GDL-Q (`-q`) is not implemented. `--quartets` in this program is wQFM (2020) on single-copy quartets, not GDL-Q.
- **No branch annotation and no intermediate-files folder.** Use ASTRAL-Pro3 as shown above for annotation, and the `--write-*` options for intermediate trees. There is no Java heap option (`-m`).
- **New here:** weighting (`--weight`) and multithreading (`-t`).
