#pragma once

// wQFM-GDL-T scoring (paper Section 2.3): only speciation-driven quartets (SQs) of rooted, tagged multi-copy
// gene-family trees count, one per equivalence class (same four species, same anchor LCA), with locus-aware
// normalization. Scores and gains equal the Java NumSatSQBin2 / BookKeepingPerLevelDC values (with the
// tripartition key fixed, see GdlData) and a brute-force SQ enumeration (tests/gdl_brute_check.cpp).
//
// Anchor-branch support weighting (experimental, --weight support in GDL mode): an SQ class anchored at a
// speciation node u is weighted by the supports of the branches from u to its children that lie on the internal
// path of the class's quartet topology (between the two anchor nodes of the quartet) -- the branch to the child
// holding the pair of a ((a,b),c),d class, both branches for an ((a,b),(c,d)) class: s, or 1 - (1 - s0)(1 - s1)
// (at the root the two branches are one branch, weight s). Every member gene quartet of the class has these
// branches on its internal path, so this is a lower bound of the weighted-ASTRAL support weight 1 - prod(1 - s)
// over the whole path, the same for all members of the class. A branch without support counts as 0.

#include <cstdint>
#include <vector>

#include "gdl_prep.hpp"
#include "scorer.hpp"
#include "units.hpp"

namespace wqfm {

// Everything the scorer needs from the gene-family trees, built once.
//
// Components are species sets, shared by all trees (hash-consed by a 128-bit XOR hash of their species): ids
// 0..n-1 are the single species; a larger id has children whose species sets partition its own, all with
// smaller ids (so the children of every component lead to each of its species along exactly one path).
//
// Anchors are the distinct speciation tripartitions over all trees: for a speciation node u, its two child
// components c0, c1 and the parent-side component k = the species in the sibling subtrees of the speciation
// nodes on the path from u to the root (-1 if none). An SQ equivalence class anchored at u is determined by its
// four species and these three sets. Equal tripartitions (c0, c1 unordered, k separate) are merged with a
// multiplicity. (Java's InternalNode key also sorted k in with c0 and c1, merging tripartitions that differ in
// which set is on the parent side; they score differently, so this is a bug there.)
struct GdlData {
    int n = 0;                         // species
    int k = 0;                         // gene-family trees
    std::vector<int> comp_off{0};      // children of component c (>= n) in comp_child[comp_off[c-n] .. comp_off[c-n+1])
    std::vector<int> comp_child;
    std::vector<int> comp_size;        // species per component
    std::vector<int> a0, a1, ak;       // anchors: c0 <= c1, k (-1: empty)
    std::vector<double> mult;          // how many speciation nodes have this tripartition
    // with anchor-branch support weighting: 3 per anchor, summed over its speciation nodes, the weights of its
    // classes with a pair on both child sides, with the pair in c0 (and one species in c1, one in k), and with the
    // pair in c1; empty: unweighted (every class weighs mult)
    std::vector<double> wt;
    long speciation_nodes = 0, duplication_nodes = 0;

    int components() const { return static_cast<int>(comp_size.size()); }
    int anchors() const { return static_cast<int>(a0.size()); }
    const int* children(int c) const { return comp_child.data() + comp_off[c - n]; }
    int nchildren(int c) const { return c < n ? 0 : comp_off[c - n + 1] - comp_off[c - n]; }
};

// trees: rooted binary family trees (disco_root), spec: their disco_tag flags; n species. support_weights: also fill
// GdlData::wt from the trees' branch supports (in [0, 1]; NaN counts as 0).
GdlData build_gdl_data(const std::vector<FamilyTree>& trees, const std::vector<std::vector<char>>& spec, int n,
                       bool support_weights = false);

class GdlScorer final : public IScorer {
public:
    explicit GdlScorer(const GdlData& d);

    void setup(const Subproblem& sp, const DummyPool& pool) override;
    void setup_child(const Subproblem& child, const IScorer& parent, int side) override;
    void set_partition(const std::vector<int8_t>& part_r, const std::vector<int8_t>& part_d) override;
    double score() override;
    double gains(std::vector<double>& real_gain, std::vector<double>& dummy_gain) override;
    void scores(const ScoreBatch& batch, std::vector<double>& out) override;
    void swap_real(int i) override { pr_[i] ^= 1; }
    void swap_dummy(int j) override { pd_[j] ^= 1; }
    void set_pool(ThreadPool* pool) override { tp_ = pool; }
    int part_real(int i) const override { return pr_[i]; }
    int part_dummy(int j) const override { return pd_[j]; }
    const SubForest& forest() const override { return empty_; }
    double scale() const override { return scale_; }
    // score = (2 - kappa) sat - kappa vio: kappa 1 is the published objective (sat - vio), kappa 0 gives 2 sat,
    // so their difference is sat + vio, as T in Scorer::set_kappa
    void set_kappa(double kappa) override { kappa_ = kappa; }
    double kappa() const override { return kappa_; }
    void set_dummy_gamma(double gamma) override;
    const int8_t* part_r_data() const override { return pr_.data(); }
    const int8_t* part_d_data() const override { return pd_.data(); }
    int reals() const override { return static_cast<int>(reals_.size()); }
    int dummies() const override { return static_cast<int>(pd_.size()); }

    int active_anchors() const { return static_cast<int>(an_.size()); }
    // active anchors that differ in what the score sees (local parts and dummy weights); for measurements
    int distinct_anchors() const;

private:
    struct Weights { int j; double w[3]; };      // a dummy's locus-aware weight in c0, c1 and k of an anchor
    // candidates: the anchors that may be active (a child subproblem's units are coarser than its parent's, so
    // an anchor without four distinct units there has none here either); nullptr: all
    void setup_from(const Subproblem& sp, const DummyPool& pool, const std::vector<int>* candidates);
    double sweep(bool want_gains, std::vector<double>* gr, std::vector<double>* gd);

    const GdlData& d_;
    const DummyPool* pool_ = nullptr;
    ThreadPool* tp_ = nullptr;
    double kappa_ = 1.0, scale_ = 1.0;
    std::vector<int> reals_;                     // taxon (species) ids of the real units
    std::vector<int8_t> pr_, pd_;
    std::vector<int> an_;                        // active anchors (GdlData indices)
    std::vector<int> woff_;                      // their dummy weights: wts_[woff_[a] .. woff_[a+1])
    std::vector<Weights> wts_;
    // The components that hold real units and lie below an active anchor, renumbered 0..L-1 in increasing id
    // order (children first), with only their children that hold real units: real counts per side are summed
    // up this DAG and real-taxon gain deltas pushed down it.
    std::vector<int> lcoff_{0}, lch_;            // local children
    std::vector<int> lp_;                        // 3 per active anchor: local c0, c1, k (-1: no real units there)
    std::vector<int> rleaf_;                     // local index of each real unit (-1: below no active anchor)
    int L_ = 0;
    // per sweep
    std::vector<int> rc_;                        // 2 per local component: real units on each side
    std::vector<double> acc_;                    // 2 per local component: pushed real-taxon gain deltas
    std::vector<double> delta_;                  // 6 per active anchor: real move deltas per (part, side)
    SubForest empty_;
};

}  // namespace wqfm
