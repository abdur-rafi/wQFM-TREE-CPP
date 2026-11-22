#pragma once

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "forest.hpp"

namespace wqfm {

// Greedy (majority-rule extended) consensus of the gene trees, the role PAUP's
// "contree all / majrule le50" plays in the Java pipeline (run.sh). Splits are added in order of
// decreasing frequency (ties: first seen, in gene-tree order), each kept if compatible with all
// accepted splits, until the tree is fully resolved.
//
// PAUP may break frequency ties differently, which can change the initial bipartition of a
// subproblem in rare cases; pass PAUP's consensus with -c to reproduce a Java run exactly.
// Requires complete gene trees (every taxon in every tree); throws otherwise.
std::string greedy_consensus_newick(const Forest& f, const Taxa& taxa);

// The distinct splits of the gene trees and how many gene trees contain each (experimental, --cons-collapse).
// A split is given by the membership of its side without taxon 0. Requires complete gene trees (throws
// otherwise); f must outlive this and stay unchanged.
class SplitCounts {
public:
    explicit SplitCounts(const Forest& f);
    ~SplitCounts();
    int trees() const;
    // the gene trees with the split in | rest (in: one flag per taxon; either side)
    int count(const std::vector<char>& in) const;
    // the splits, the most frequent first (ties: first seen): f(side without taxon 0, count) until it returns false
    void for_each(const std::function<bool(const std::vector<char>&, int)>& f) const;

private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

// The tree-building half of the greedy consensus, shared with the GDL mode (greedy_consensus_family):
// next_clade(r, clade) fills the r-th ranked split's side without taxon 0 (taxon ids), or returns false to skip
// it. Splits are tried in that order, each kept if compatible with all kept ones, until the tree is resolved.
std::string greedy_consensus_from_clades(int n, int ranked_count,
                                        const std::function<bool(int, std::vector<int>&)>& next_clade,
                                        const Taxa& taxa);

}  // namespace wqfm
