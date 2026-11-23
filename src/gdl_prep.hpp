#pragma once

// Native replacement for the wQFM-GDL input pipeline (wQFM-GDL.sh: DendroPy polytomy resolution, DISCO rooting,
// tagging and decomposition). Every step reproduces the Python tools' choices, including their tie-breaking, so
// the rooted trees and the decomposed trees match the files the Java pipeline wrote (checked by tools/gdl).

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "forest.hpp"
#include "newick.hpp"

namespace wqfm {

// How a leaf label names its species: an explicit table (-a file) first, else the text before the first
// delimiter (--species-delim), else the whole label (repeated labels are copies of one species).
struct SpeciesMap {
    char delim = 0;
    std::unordered_map<std::string, std::string> table;
    std::string species(const std::string& label) const;
};

// Reads "gene species" lines (whitespace separated; a third column and beyond are ignored).
std::unordered_map<std::string, std::string> read_species_table(const std::string& path);

// A rooted multi-copy gene-family tree with children in Newick (left-to-right) order, as treeswift and DendroPy
// keep them. Nodes can be detached while editing; `root` and the parent/children links define the tree.
//
// Branch supports follow their branches through every edit, so the unrooted tree keeps its supports: rerooting
// moves them along the reversed path (treeswift's reroot with branch_support), the two branches at a two-child
// root are one branch of the unrooted tree (same_branch_support), and suppressing a single-child node joins two
// branches into one (path_support). A branch added by polytomy resolution has none. Branch lengths likewise: the
// two halves of a rerooted branch keep its length, and joined branches add up (combine_length).
struct FamilyTree {
    std::vector<int> parent;                   // -1: the root, or a detached node
    std::vector<std::vector<int>> children;
    std::vector<int> species;                  // a leaf's species id, -1 for internal nodes
    std::vector<double> support;               // of the branch to the parent; NaN: none (always at leaves and the root)
    std::vector<double> length;                // of the branch to the parent; NaN: none (always at the root)
    int root = -1;

    int add(int sp = -1);
    bool leaf(int v) const { return children[v].empty(); }
    int leaves() const;
    std::vector<int> postorder() const;        // left to right (treeswift traverse_postorder)
};

// Supports (in [0, 1], NaN: none) of a path of two branches joined into one: 1 - (1 - a)(1 - b), a missing support
// counting as 0; NaN if both are missing.
double path_support(double a, double b);
// ... and of the two halves of one branch (the two branches at a two-child root): the larger; NaN if both are missing.
double same_branch_support(double a, double b);

// Species ids in the Java order: numeric if every label is an integer, else lexicographic.
Taxa java_species_order(std::vector<std::string> labels);

// The tree with leaves mapped to species ids (labels must be in `species`), and the supports of internal branches
// (combined by path_support where a single-child node is suppressed; the root's label is ignored) and branch lengths
// (added up there).
FamilyTree family_tree(const ParsedTree& p, const SpeciesMap& map, const Taxa& species);

// DendroPy's resolve_polytomies(rng=None) on a force-rooted tree: for every node with more than two children
// (postorder), repeatedly join the first two children under a new node appended as the last child. The new
// branches get support 0 (an arbitrary resolution) and no length, except the root's last one: with its sibling's
// branch it forms one branch of the unrooted tree, which keeps the sibling's support.
void resolve_polytomies_dendropy(FamilyTree& t);

// DISCO's get_min_root + reroot_on_edge + the unifurcation suppression of tag(): reroots t at the edge with the
// smallest duplication/loss score (n = number of species). t must be binary (resolve polytomies first).
// Returns the score of the chosen root.
int disco_root(FamilyTree& t, int n);

// Per node: 1 if internal and its children share no species (speciation), else 0 (duplication or leaf).
std::vector<char> disco_tag(const FamilyTree& t, int n);

// DISCO's decompose() + output filtering for a rooted, tagged tree: at each duplication node (postorder) the
// child with fewer species is cut off as its own tree (the right one on ties); trees with fewer than
// min_leaves leaves are dropped, and each tree is "unrooted" as DISCO does (a two-child root has its right child
// contracted if internal, else its left). The trees come out in DISCO's order and are single-copy.
std::vector<FamilyTree> disco_decompose(const FamilyTree& t, const std::vector<char>& spec, int n, int min_leaves = 4);

// PAUP's "contree all / majrule le50" as the Java pipeline ran it on the DISCO-decomposed trees: every tree adds,
// for each internal node v other than its root, the split C_v | T \ C_v of all n species (species missing from the
// tree join the complement, as PAUP attaches omitted taxa at the base). Splits are ranked by frequency (ties: first
// seen, in tree order and postorder) and added greedily (greedy_consensus_from_clades).
std::string greedy_consensus_family(const std::vector<FamilyTree>& trees, int n, const Taxa& species);

// supports / lengths: also write the supports of internal branches and the branch lengths (as %.6g), where present.
std::string newick(const FamilyTree& t, const Taxa& species, bool supports = false, bool lengths = false);

// Canonical text of a rooted multi-copy tree (children sorted), for comparing topologies.
std::string canonical(const FamilyTree& t, const Taxa& species);

}  // namespace wqfm
