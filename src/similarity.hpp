#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "forest.hpp"
#include "units.hpp"

namespace wqfm {

class IScorer;
struct SubForest;

// Experimental (--sim-starts): candidate bipartitions of a subproblem from how similar its units are in the
// gene trees. Two taxon-level dissimilarities, computed once (O(k n^2)):
//   dist     the mean number of branches between two taxa over the gene trees with both (internode distance,
//            as ASTRID / NJst; a degree-2 root is not a node);
//   quartet  1 - the fraction of the quartets with both taxa in which they are siblings (per gene tree from
//            the subtrees hanging off the path between them; the denominator counts unresolved quartets too).
// A subproblem's unit matrix averages the taxon entries with the taxa's weights (1 for a real taxon,
// 1 / coefficient under a dummy, Eq. 1, normalised per unit); quartets with two taxa under one unit are not
// excluded, so this approximates the subproblem's own similarity. From each unit matrix two kinds of
// candidates, all with 2+ units per side: every split of a neighbour-joining tree, and every cut of the units
// sorted along the first principal coordinate (classical MDS of the squared dissimilarities).
//
// A third source, gene, takes the bipartitions of the subproblem's own gene trees (the scorer's forest of the
// subproblem): every branch of a gene tree splits the units, a real unit on its side and a dummy on the side
// with more than half of its weight in that tree (half and half, and the units missing from the tree: with the
// tree's real unit of lowest index, so that a branch gives one bipartition from either end; a tree with no real
// unit of the subproblem gives none);
// the splits with 2+ units per side are counted once per tree, and the most frequent ones (ties: the first
// seen) are candidates, at most gene_max * m of them. Unlike the consensus candidates (the edges of one greedy
// consensus tree) they include splits that conflict with more frequent ones.
class SimilarityStarts {
public:
    enum Source { NJ_DIST = 1, NJ_QUARTET = 2, MDS_DIST = 4, MDS_QUARTET = 8, GENE = 16 };
    static constexpr int kSources = 5;
    static constexpr int kMatrixSources = NJ_DIST | NJ_QUARTET | MDS_DIST | MDS_QUARTET;
    // "nj-dist,nj-quartet,mds-dist,mds-quartet,gene" (any of them); "all" is the four matrix sources (not gene);
    // throws on anything else
    static int parse(const std::string& list);
    static const char* name(int bit);   // of one Source bit

    SimilarityStarts(const Forest& f, int sources, double gene_max = 2);   // the matrices only for matrix sources
    int sources() const { return sources_; }

    // The distinct candidates of sp (a bipartition and its sides swapped count once; unit 0 is on side 0), the
    // real then the dummy units' sides per candidate, and the sources that produced each (Source bits): first
    // the matrix sources, then gene (from sf, the scorer's forest of sp; none if sf is null).
    void candidates(const Subproblem& sp, const DummyPool& pool, const SubForest* sf, std::vector<int8_t>& sides,
                    std::vector<int>& kinds) const;

    // The distinct bipartitions with 2+ units per side of the gene trees of a subproblem forest (R real and D
    // dummy units), the most frequent first (ties: the first seen), at most max of them: sides (R + D each, unit 0
    // on side 0) and the number of gene trees with each.
    // One bipartition of sp, without scoring (--sim-single): the split on the longest internal branch of the
    // neighbour-joining tree of the units' dist matrix (ties: the first found). false if m < 4 or no dist matrix.
    bool single(const Subproblem& sp, const DummyPool& pool, std::vector<int8_t>& side) const;
    // Neighbour joining with branch lengths on an m x m dissimilarity matrix: the side of its longest internal
    // branch (one flag per unit, unit 0 on side 0; ties: the first found, joins in order, then the last three
    // nodes) and that branch's length. false if m < 4.
    static bool nj_longest(std::vector<double> d, int m, std::vector<int8_t>& side, double* length = nullptr);

    static void gene_splits(const SubForest& sf, int R, int D, size_t max, std::vector<int8_t>& sides,
                            std::vector<int>& counts);

    // the taxon matrices (n x n, 0 on the diagonal), for tests
    const std::vector<double>& dist() const { return dist_; }
    const std::vector<double>& quartet() const { return qdis_; }

private:
    int n_ = 0, sources_ = 0;
    double gene_max_ = 2;
    std::vector<double> dist_, qdis_;
};

// Scores bipartitions (sides: R + D per bipartition) with the scorer in one batch, reaching each from the one
// before by moving real taxa where that is cheaper than a reset (as the consensus candidates). Leaves the
// scorer's partition undefined.
void score_sides(IScorer& scorer, int R, int D, const std::vector<int8_t>& sides, std::vector<double>& out);

}  // namespace wqfm
