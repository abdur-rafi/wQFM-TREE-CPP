#pragma once

// Class-mean weighted wQFM-GDL-T (--weight support|length|hybrid in GDL mode).
//
// The objective is GdlScorer's, with every speciation-driven quartet class weighted by the mean, over its member gene
// quartets, of the weighted-ASTRAL weight of each member (as WScorer weights a quartet): 1 - prod(1 - s) over the
// branches between the member's two anchor nodes (support), exp(-total length of its four pendant paths) (length), or
// both. A class anchored at a speciation node v with children x, y and parent side K(v) has its pair(s) in x or y and
// its members are all choices of one copy per species inside the species' part. A branch without support counts as
// WGdlOptions::support_missing (0 by default), without length as 0; the root's two branches are one branch. With supports 1 and lengths 0 the objective is
// GdlScorer's, and on complete single-copy trees WScorer's.
//
// The mean over members is an ordinary leaf-weighted sum once each leaf of species a weighs omega_a(v) / n_a(part)
// (n_a: copies of a in the part). Both factors change only across duplication nodes, so within a speciation cluster
// (a maximal set of speciation nodes joined by parent-child edges) one bottom-up pass over the subtree of the
// cluster's top gives every part's single sums S, pair sums P (lengths to the pair's LCA) and Q (also discounted by
// prod(1 - s) from the pair's LCA to the part's root), per side, and per dummy taxon the sums that the exclusions of
// pairs and quartets within one unit need. The parent side's single sums come from a top-down recursion over the
// sibling parts of the speciation ancestors. Gains of real taxa are derivatives (the score is multilinear in each real
// taxon's side; the squares of copies of one species are written as exact polynomials), computed by an adjoint pass;
// gains of dummy taxa are exact per anchor: an anchor's value is a function of its part sums and of a few sums over
// the dummies present there (and over the pairs of dummies whose leaves pair up in a child part), and moving one dummy
// changes each of these by an amount that one pass over the anchor's dummy pairs gives for all dummies at once.

#include <cstdint>
#include <utility>
#include <vector>

#include "gdl_prep.hpp"
#include "gdl_scorer.hpp"
#include "scorer.hpp"
#include "units.hpp"

namespace wqfm {

struct WGdlOptions {
    bool support = false, length = false;
    double length_scale = 1.0;      // a branch counts exp(-length_scale * length)
    double support_power = 1.0;     // ... and (1 - s)^support_power in the support discounts
    double support_missing = 0.0;   // the support (in [0, 1]) of a branch without one
};

// The rooted, tagged gene-family trees as flat arrays, built once. Nodes are renumbered in postorder per tree, so the
// subtree of v is the range first(v) .. v.
struct WGdlGeometry {
    int n = 0;                                  // species
    std::vector<int> tree_off{0};               // nodes of tree g: tree_off[g] .. tree_off[g+1]-1, the root last
    std::vector<int> c0, c1, parent, size, species, anchor, cluster;   // anchor, cluster: speciation nodes, else -1
    std::vector<char> spec;
    std::vector<double> e, d;                   // the branch to the parent: exp(-C l) (1 without lengths), (1 - s)^P (0 without support weighting)
    std::vector<double> d_root;                 // per tree: (1 - s)^P of the root's branch (its two branches as one)
    std::vector<int> cfirst{0};                 // clusters of tree g: cfirst[g] .. cfirst[g+1]-1
    std::vector<int> ctop;                      // per cluster: its top node
    std::vector<size_t> lam_off;                // per cluster: 1 / n_a(part) of each leaf of its top's subtree at lam_off + (v - first(top))
    std::vector<double> lam;
    std::vector<int> ss_off{0};                 // per node: copies of one species split here (duplication nodes): entries ss_off[v] ..
    std::vector<int> ss_leaf;                   //   a leaf of the species below the node
    std::vector<double> ss_w;                   //   E0 * E1, E_i = sum over its copies below child i of exp(-length to the node)
    std::vector<int> anode_off{0}, anode;       // per GdlData anchor: its speciation nodes, ascending

    int trees() const { return static_cast<int>(tree_off.size()) - 1; }
    int nodes() const { return static_cast<int>(c0.size()); }
    int clusters() const { return static_cast<int>(ctop.size()); }
    int first(int v) const { return v - size[v] + 1; }
    int root(int g) const { return tree_off[g + 1] - 1; }
    bool leaf(int v) const { return c0[v] < 0; }
};

// trees: rooted binary family trees (disco_root) with supports in [0, 1] and lengths; spec: disco_tag flags;
// node_anchor: from build_gdl_data.
WGdlGeometry build_wgdl_geometry(const std::vector<FamilyTree>& trees, const std::vector<std::vector<char>>& spec,
                                 const std::vector<std::vector<int>>& node_anchor, int n, const WGdlOptions& o);

// A subproblem's kept anchors, those with an SQ class of four distinct units (gdl_can_score, as GdlScorer keeps them),
// and the locus-aware weights of the dummy taxa's species there, as GdlScorer computes them. An anchor without such a
// class adds nothing to any score or gain, here or in any later subproblem (a child's units are unions of its
// parent's), so a child subproblem takes its parent's kept anchors as candidates (nullptr: all anchors).
struct GdlActivation {
    std::vector<int> anchors;                   // kept anchors (GdlData indices), in candidate order
    std::vector<int> units;                     // per kept anchor: distinct units present
    std::vector<int> woff{0};                   // per kept anchor: (nesting node, weight of its direct species) at w[woff[a] ..]
    std::vector<std::pair<int, double>> w;
    std::vector<int> nest_of;                   // species -> nesting node (-1: a real taxon)
    std::vector<int> nest_top;                  // nesting node -> top-level dummy
};
GdlActivation gdl_activate(const GdlData& d, const Subproblem& sp, const DummyPool& pool, const std::vector<int>* candidates,
                           ThreadPool* tp);

// Per subproblem, only the kept anchors (GdlActivation) are scored, and each tree's passes are contracted: a subtree
// whose leaves all belong to one unit (copies of one real taxon, or species of one dummy) has no pairs that count (its
// pairs are all excluded as same-species or same-dummy pairs), so it enters a pass as a single leaf with its weighted
// single sum. Only the speciation clusters of the kept anchors' nodes and of the speciation nodes above them get
// passes, and the parent-side recursion runs only along the paths from the root to those nodes. The anchors of a
// cluster all see the same species, so they have the same locus-aware weights, and a cluster's pass takes them from
// one of its kept anchors; a cluster above them without one needs its pass only for real single sums.
class WGdlScorer final : public IScorer {
public:
    struct NPair { int j, k; double N, NQ; };   // pair sums between the leaves of dummies j < k in a part
    struct Scratch;                             // per thread: one tree's passes (wgdl.cpp)
    // a pass node: a < 0 for a (contracted) leaf of kind 1 (real unit r = unit), 2 (dummy j = unit) or 3 (no weight)
    // with weighted single sum w; else children a, b (indices in the tree's pass nodes) and same-species entries
    // ssr_[ss0 .. ss1); e, d: the branch to the node's parent
    struct PNode { int a, b, kind, unit, ss0, ss1; double e, d, w; };
    // a node on a path from the root to a scored anchor: its parent's entry (-1: the root), the branch factor to the
    // parent, and the sibling's pass node if the parent is a speciation node (-1 otherwise) with its branch factor
    struct KEnt { int parent, sib; double ec, es; };
    // a scored anchor: its children's pass nodes, its parent-side entry, its index among the active nodes (dummy
    // constants), and its branch factors
    struct AEnt { int ix, iy, k, ai; double ex, ey, dx, dy, Delta; };

    WGdlScorer(const GdlData& d, const WGdlGeometry& g);
    ~WGdlScorer() override;

    void setup(const Subproblem& sp, const DummyPool& pool) override;
    void setup_child(const Subproblem& child, const IScorer& parent, int side) override;
    std::unique_ptr<IScorer> child_stub() const override;   // the active anchors and the dummy pool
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
    void set_kappa(double kappa) override { kappa_ = kappa; }
    double kappa() const override { return kappa_; }
    void set_dummy_gamma(double gamma) override;
    const int8_t* part_r_data() const override { return pr_.data(); }
    const int8_t* part_d_data() const override { return pd_.data(); }
    int reals() const override { return static_cast<int>(reals_.size()); }
    int dummies() const override { return static_cast<int>(pd_.size()); }

    int active_anchors() const { return static_cast<int>(an_.size()); }

    // Incremental scores (IScorer::score_moves): an anchor's value is linear in its parent side's real single sums,
    // so the score splits into per-anchor terms and per-path-entry terms; a step recomputes the pass nodes above the
    // moved units' leaves, the anchors that see them, and the path entries above those anchors (wgdl.cpp).
    bool move_costs(double& setup, std::vector<double>& per_unit) const override;
    void score_moves(const MoveSeq& seq, std::vector<double>& out) override;

private:
    void setup_from(const Subproblem& sp, const DummyPool& pool, const std::vector<int>* candidates);
    double sweep(bool want_gains, std::vector<double>* gr, std::vector<double>* gd);
    double tree_pass(int t, bool want_gains, double* dz, double* gd, Scratch& S) const;
    void anchor_state(int e, const double* vx, const double* vy, const int* xr, const int* yr, const double* tkp,
                      const int8_t* pd, double ks, double kv, Scratch& S) const;
    void dummy_constants(int t, Scratch& S, std::vector<std::pair<int, double>>& kap, std::vector<NPair>& nx,
                         std::vector<NPair>& ny, std::vector<int>& ko, std::vector<int>& xo, std::vector<int>& yo) const;
    struct TreePlan;
    void plan_tree(int t, Scratch& S, TreePlan& out) const;
    void ensure_scratch();

    const GdlData& d_;
    const WGdlGeometry& g_;
    const DummyPool* pool_ = nullptr;
    ThreadPool* tp_ = nullptr;
    double kappa_ = 1.0, scale_ = 1.0;
    std::vector<int> reals_;
    std::vector<int8_t> pr_, pd_;
    std::vector<int> runit_, dunit_;            // species -> real unit / top-level dummy (-1: neither)
    std::vector<int> nest_of_;                  // species -> nesting node (-1: real)
    std::vector<int> nest_top_;                 // nesting node -> top-level dummy
    int NN_ = 0;                                // nesting nodes
    std::vector<int> an_;                       // kept anchors (candidates of child subproblems)
    std::vector<int> aslot_;                    // GdlData anchor -> index into an_ (-1: not kept)
    std::vector<int> woff_;
    std::vector<std::pair<int, double>> w_;
    std::vector<int> trees_;                    // trees with a scored anchor
    std::vector<int> toff_{0};                  // their scored anchors' nodes: anodes_[toff_[t] .. toff_[t+1])
    std::vector<int> anodes_;
    // the contracted passes, per tree t: pass nodes pn_[pn_off_[t] ..], path entries ke_[ke_off_[t] ..], anchors
    // ae_[ae_off_[t] ..] (in anodes_ order)
    std::vector<PNode> pn_;
    std::vector<int> pn_off_{0}, ke_off_{0}, ae_off_{0};
    std::vector<std::pair<int, double>> ssr_;   // (real unit, lambda^2 E0 E1) of copies of one species split at a node
    std::vector<KEnt> ke_;
    std::vector<AEnt> ae_;
    // per active node: its dummies' parent-side single sums (top-level dummy, kappa) and the pair sums between two
    // dummies' leaves in each child part (j < k, N, NQ)
    std::vector<int> koff_{0}, nxoff_{0}, nyoff_{0};
    std::vector<std::pair<int, double>> kap_;
    std::vector<NPair> npx_, npy_;
    std::vector<Scratch*> scratch_;             // owned; one per thread slot
    SubForest empty_;
};

}  // namespace wqfm
