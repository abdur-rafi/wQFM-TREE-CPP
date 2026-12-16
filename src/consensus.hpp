#pragma once

#include <limits>
#include <vector>

#include "forest.hpp"
#include "scorer.hpp"
#include "units.hpp"

namespace wqfm {

class SplitCounts;
class Trace;
struct Replay;

// Initial bipartition of a subproblem from a greedy consensus tree (paper Section 2.4, Supplementary
// Algorithm 1), replicating the Java ConsensusTreePartition: every consensus edge that splits the units
// into two sides of at least 2 (or 1 with allow_singleton) is scored, and the first best one wins.
// The candidate order decides ties, so the tree keeps the Java parser's reversed child order and the
// Java root re-balancing.
class ConsensusPartitioner {
public:
    ConsensusPartitioner(const ParsedTree& tree, const Taxa& taxa);   // throws if a taxon is missing

    // candidates are compared by (2F - kappa T) / T^power (Search options); default: the scorer's score
    void set_objective(double kappa, double power) { kappa_ = kappa; power_ = power; }
    // score the candidates with this kappa instead of the scorer's (linear objectives; < 0: off)
    void set_init_kappa(double kappa) { init_kappa_ = kappa; }
    // score the candidates through one sequence of moves (IScorer::score_moves, where the scorer has it): -1 never,
    // 0 when its cost estimate is below a batch's (default), 1 always. Same values up to rounding.
    void set_moves(int mode) { moves_ = mode; }
    // compare the candidates by tqmc_objective (units.hpp) with k gene trees (alpha < 0: the ratio); always false:
    // only in make() calls that pass an alpha
    void set_tqmc(double alpha, double k, double dscale, bool always = true) {
        tqmc_ = always; tqmc_alpha_ = alpha; tqmc_k_ = k; tqmc_dscale_ = dscale;
    }

    // sets sp.part_r and sp.part_d; `scorer` must be set up for sp. alpha: compare by tqmc_objective with this
    // alpha (NaN: as set_tqmc says). candidates: if given, only collect the distinct candidate bipartitions
    // (sides of the real then the dummy units, one after another) without scoring them; sp is left as it is
    void make(Subproblem& sp, bool allow_singleton, IScorer& scorer, const DummyPool& pool,
              Trace* trace, const Replay* replay, double alpha = std::numeric_limits<double>::quiet_NaN(),
              std::vector<int8_t>* candidates = nullptr) const;

    // Experimental (--cons-*): more candidate bipartitions from the consensus tree.
    //
    // extend() treats the consensus splits found in fewer than `collapse` of the gene trees as unresolved
    // (a greedy consensus resolves polytomies with weakly supported splits, picking one of several
    // conflicting ones) and collects alternatives to them, the most frequent in the gene trees first: every
    // grouping of a polytomy with at most `groupings` neighbours (2+ of them on each side), and the gene-tree
    // splits that refine a polytomy (compatible with the kept splits) but are not in the consensus tree, at
    // most `pool` of these.
    struct Extension { int kept = 0, splits = 0, polytomies = 0, max_degree = 0, groupings = 0, alternatives = 0; };
    Extension extend(const SplitCounts& counts, double collapse, int groupings, int pool);

    // alternatives(): the candidates of sp, all distinct (a bipartition and its sides swapped count once):
    // first the consensus edges as make() takes them (allow_singleton), then up to `alternatives` that the
    // extension's list adds; a candidate places a dummy on the side with at least half its weight, and one
    // variant per combination of the up to dummy_max ambiguous dummies (in [lo, hi] of their weight on
    // side 1; the closest to half first) on the other side. Returns sides (R + D per candidate), their
    // scores (the scorer's objective) and kinds (0 a consensus edge, 1 an alternative; +2 with dummies moved).
    struct AltOptions { double lo = 1, hi = 0; int dummy_max = 4, alternatives = 100; };
    void alternatives(const Subproblem& sp, IScorer& scorer, const DummyPool& pool, const AltOptions& opt,
                      std::vector<int8_t>& sides, std::vector<double>& scores, std::vector<int>& kinds) const;

private:
    void balance_root();
    // make(): the candidate nodes (is_cand) as one MoveSeq; step_of: each candidate's step
    void moves_small_to_large(const std::vector<char>& is_cand, const std::vector<int>& real_index,
                              const std::vector<double>& dw, int R, int D, MoveSeq& seq, std::vector<int>& step_of) const;
    std::vector<std::vector<char>> alts_;   // extend(): the alternatives' taxa (one side), the most frequent first

    std::vector<std::vector<int>> childs_;
    std::vector<int> parent_, taxon_, topo_;
    int root_ = -1;
    int n_ = 0;
    double kappa_ = 1, power_ = 0, init_kappa_ = -1;
    int moves_ = 0;
    bool tqmc_ = false;
    double tqmc_alpha_ = -1, tqmc_k_ = 0, tqmc_dscale_ = 1;
};

}  // namespace wqfm
