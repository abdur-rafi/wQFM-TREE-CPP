#pragma once

#include <atomic>
#include <chrono>
#include <cstdio>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

#include "consensus.hpp"
#include "forest.hpp"
#include "scorer.hpp"
#include "thread_pool.hpp"
#include "trace.hpp"
#include "units.hpp"

namespace wqfm {

class SimilarityStarts;

// Unrooted species tree (or subtree with dummy-taxon leaves) as an adjacency list.
struct SpeciesTree {
    std::vector<std::vector<int>> adj;
    std::vector<int> taxon;    // real taxon at a leaf, else -1
    std::vector<int> dummy;    // dummy taxon at a leaf, else -1

    int add(int t, int d);
    std::string newick(const Taxa& taxa) const;
};

struct SearchOptions {
    bool compress = true;      // compressed subproblem forests (exact; off only for testing)
    int threads = 1;
    double progress_secs = 0;  // print the search progress to stderr this often (0: never)
    // FM keeps a longer prefix of moves only if its cumulative gain beats the best so far by more than
    // 1e-5 (Java's EPS). With relative_eps the margin is 1e-5 + 1e-12 * (sum of |gain| of the moves so
    // far): at large score scales, rounding in the running sum can exceed 1e-5 (in Java a pass that
    // moved every unit, i.e. the same bipartition, summed to +2.9e-4 and counted as an improvement).
    bool relative_eps = false;
    // FM ends a pass once this many moves in a row have not set a new best prefix (0: every pass moves
    // every unit it can, as in Java). The kept prefix is the best one so far, as for a full pass. Not
    // applied when replaying a Java trace.
    int fm_patience = 0;
    // FM counts a pass whose best prefix moves every unit as no improvement: that is the same bipartition
    // with the sides swapped, so its gain is rounding (Java counts it and starts another pass; false does
    // the same, to reproduce Java's search exactly)
    bool fm_skip_flips = true;
    // if set, one line per subproblem: real taxa, dummy taxa, score of the initial bipartition, score
    // after the FM passes, FM passes, and 1 if FM changed the bipartition (lines in completion order)
    std::FILE* subproblem_log = nullptr;
    // Experimental objectives (defaults: the published wQFM-TREE): FM and the initial bipartition
    // maximise (2F - kappa T) / T^power per subproblem, with F and T as in Scorer::set_kappa and
    // dummy-taxon weights by dummy_gamma (Scorer::set_dummy_gamma).
    double kappa = 1, power = 0, dummy_gamma = 0;
    double init_kappa = -1;    // kappa for scoring the initial-bipartition candidates (< 0: kappa)
    bool tqmc = false;         // experimental: tqmc_objective (units.hpp) instead, with tqmc_alpha (< 0: the ratio)
    double tqmc_alpha = -1, tqmc_dscale = 1;
    bool tqmc_search = false;  // with tqmc: TREE-QMC's search over alpha per subproblem (Search::search_alpha)
    // Experimental, weak subproblems (no side with one unit, objective <= 0: no split with more satisfied than
    // violated quartets): fm_skip_weak keeps such an initial bipartition (no FM; an initial one-unit side, which wins when
    // every other candidate scores <= 0, is replaced by the best candidate with 2+ units per side); weak_alpha, when FM ends weak, runs
    // the search over alpha in [0, 3) (TREE-QMC lowers alpha below 3 where no cut is positive) and keeps the
    // FM bipartition if no alpha qualifies
    bool fm_skip_weak = false, weak_alpha = false;
    // weighted quartets (WScorer): 0 off, 1 support, 2 length, 3 both; supports rescaled from [smin, smax]
    int weighting = 0;
    double support_min = 0, support_max = 1;
    // Experimental, the limit of the initial bipartition (default objective only). After the usual initial
    // bipartition and FM, a subproblem of m units looks for a higher-scoring bipartition, which replaces FM's
    // result only if it scores higher (Search::best_start):
    //   m <= init_exact (<= 31): every bipartition with 2+ units per side, scored from the subproblem's quartet
    //     table (UnitQuartets, from quartet_counts);
    //   m <= init_local (<= 96): local search on that table (UnitQuartets::local_best) from FM's result, every
    //     consensus candidate, the init_small best splits with a two- or three-unit side, init_randoms random
    //     bipartitions and init_kicks perturbations of the best so far; m <= init_verify (<= 31) also enumerates
    //     every bipartition, for the log only (how often the local search finds the best);
    //   larger: init_starts runs of the usual FM on the gene trees, each from the best so far with a few random
    //     units moved.
    // Random choices are seeded by init_seed and the subproblem's taxa. Every replacement is checked against the
    // scorer. exact_log: one line per such subproblem.
    int init_exact = 0, init_local = 0, init_verify = 0, init_starts = 0;
    int init_kicks = 300, init_randoms = 30, init_small = 20;
    uint64_t init_seed = 1;
    const std::vector<uint32_t>* quartet_counts = nullptr;
    std::FILE* exact_log = nullptr;
    // Experimental, more consensus starts instead (same objective condition): exact_no_fm, with init_exact,
    // takes the best of all bipartitions of a subproblem of up to init_exact units without running FM (ties:
    // the initial bipartition when it is one of the best). cons_fm > 0: in larger subproblems FM also runs
    // from the cons_fm - 1 best-scoring other candidates of ConsensusPartitioner::alternatives (cons_alt), and
    // the best result replaces FM's if it scores higher.
    bool exact_no_fm = false;
    int cons_fm = 0;
    ConsensusPartitioner::AltOptions cons_alt;
    // Experimental (same objective condition): sim adds the candidates of SimilarityStarts to the consensus
    // ones, and the best-scoring of them replaces the consensus initial bipartition if it scores higher. no_fm:
    // no FM passes in any subproblem, and the initial bipartition needs 2+ units per side (exact_no_fm with
    // init_exact still enumerates the small subproblems). sim_log: one line per subproblem.
    const SimilarityStarts* sim = nullptr;
    bool no_fm = false;
    std::FILE* sim_log = nullptr;
    // sim_always: the best-scoring similarity candidate (by the objective) is the initial bipartition even when it
    // scores lower than the consensus one; FM then runs as usual (unless no_fm)
    bool sim_always = false;
    // sim_single: no consensus start and no candidates scored: the initial bipartition is SimilarityStarts::single
    // (the longest internal branch of the units' neighbour-joining tree on dist); FM as usual (unless no_fm)
    bool sim_single = false;
    // Experimental, with sim and no_fm: choose the split among the consensus candidates (2+ units per side) and
    // the similarity ones by a ratio instead of satisfied - violated; first best wins (consensus edges first).
    // 1 frac: F / T (= S / (S + V) for binary gene trees); 2 z: (2F - T) / sqrt(T); 3 tqmc: TREE-QMC's
    // (4S + 2V + 2D) / (2V + D) (tqmc_objective, alpha < 0). F, T as in Scorer::set_kappa.
    int sim_ratio = 0;
    // Experimental: satisfied - alpha violated (kappa = 2 alpha / (1 + alpha)) with alpha chosen per subproblem by
    // TREE-QMC's bisection: alpha in [0, sv_alpha_max] halved down to a width of 0.1, keeping the bipartition of the
    // largest alpha whose objective is positive with 2+ units per side (with an exact optimiser: the largest S / V of
    // any bipartition, capped at sv_alpha_max). Without sim, each alpha gets its own consensus start and FM
    // (Search::search_sv_alpha); with sim and no_fm (simB), the consensus candidates with 2+ units per side and the
    // similarity ones are compared at each alpha, without FM. Default objective otherwise; the subproblem log gets an
    // alpha column.
    bool sv_search = false;
    double sv_alpha_max = 6;
};

struct SearchStats {
    long subproblems = 0, passes = 0, moves = 0;
    long tqmc_unresolved = 0;   // tqmc_search, weak_alpha: subproblems where no alpha gave a positive cut
    long weak = 0;              // fm_skip_weak, weak_alpha: weak subproblems
    long exact = 0, exact_better = 0, starts = 0, starts_better = 0;   // init_exact, init_starts: subproblems, improved
    long local = 0, local_better = 0;                                  // init_local
    long cons = 0, cons_better = 0;                                    // cons_fm
    long sim = 0, sim_better = 0;                                      // sim: subproblems, start replaced
    double t_setup = 0, t_initial = 0, t_fm = 0;   // seconds summed over threads
    int threads = 1;
};

// The wQFM divide-and-conquer (paper Section 2, Supplementary Fig. 1), replicating QFM2.java:
// consensus-based initial bipartition, FM passes (at most MAX_ITERATION + 1 = 6) with the Java
// tie-breaking, divide with one new dummy taxon per side, and joining the two subtrees.
//
// With several threads, each subproblem spreads its per-tree work over the pool, and the two children
// of a divide step run concurrently (one inline, one as a task). Every subproblem is computed the same
// way whatever thread runs it, so the tree does not depend on the thread count. Tracing and replay
// process subproblems one at a time (their per-tree work is still parallel).
class Search {
public:
    Search(const Forest& f, const ConsensusPartitioner& cons, Trace* trace, const Replay* replay,
           const SearchOptions& opt = {});

    SpeciesTree run();
    SearchStats stats() const;

private:
    // a subproblem's scorer is set up once, used for its initial bipartition and then for its FM passes
    // (child subproblems derive their forest from the parent's: pass the parent scorer and the side)
    std::unique_ptr<IScorer> prepare(Subproblem& sp, const IScorer* parent, int side);
    SpeciesTree recurse(Subproblem& sp, std::unique_ptr<IScorer> sc);
    bool fm_pass(Subproblem& sp, IScorer& sc, const Replay::Pass* rp, double alpha);
    bool search_alpha(Subproblem& sp, IScorer& sc, double lower, double upper, size_t& passes);
    bool search_sv_alpha(Subproblem& sp, IScorer& sc, double lower, double upper, size_t& passes);   // sv_search
    void best_start(Subproblem& sp, IScorer& sc, size_t& passes);   // init_exact, init_starts
    void sim_start(Subproblem& sp, IScorer& sc);                    // sim, no_fm
    std::unique_ptr<IScorer> acquire();
    void release(std::unique_ptr<IScorer> sc);
    void add_time(double& total, double secs);
    void report_progress();

    const Forest& F_;
    const ConsensusPartitioner& cons_;
    Trace* trace_;
    const Replay* replay_;
    bool compress_, relative_eps_;
    int fm_patience_;
    bool fm_skip_flips_;
    double progress_secs_ = 0;
    std::chrono::steady_clock::time_point t_start_;
    std::atomic<long long> next_report_ns_{0};   // since t_start_
    std::unique_ptr<ThreadPool> threads_;
    bool tasks_ = false;
    DummyPool pool_;
    mutable std::mutex mu_;                       // the times
    std::FILE* sublog_ = nullptr;
    std::mutex log_mu_;
    double kappa_ = 1, power_ = 0, gamma_ = 0;
    bool tqmc_ = false, tqmc_search_ = false;
    double tqmc_dscale_ = 1;
    double fm_alpha_;                             // --tqmc-alpha with tqmc, else NaN (the default objective)
    bool fm_skip_weak_ = false, weak_alpha_ = false;
    int side0_units(IScorer& sc) const;
    int weighting_ = 0;
    double smin_ = 0, smax_ = 1;
    // alpha: tqmc_objective's (the search passes each one it tries; otherwise fm_alpha_), NaN: the default objective
    double objective_gains(IScorer& sc, std::vector<double>& gr, std::vector<double>& gd, double alpha);
    double objective_value(IScorer& sc, double alpha);
    std::atomic<long> subproblems_{0}, passes_{0}, moves_{0}, tqmc_unresolved_{0}, weak_{0};
    int init_exact_ = 0, init_local_ = 0, init_verify_ = 0, init_starts_ = 0;
    int init_kicks_ = 300, init_randoms_ = 30, init_small_ = 20;
    uint64_t init_seed_ = 1;
    const std::vector<uint32_t>* qcounts_ = nullptr;
    std::FILE* exact_log_ = nullptr;
    std::atomic<long> exact_{0}, exact_better_{0}, starts_{0}, starts_better_{0}, local_{0}, local_better_{0};
    bool exact_no_fm_ = false;
    int cons_fm_ = 0;
    ConsensusPartitioner::AltOptions cons_alt_;
    std::atomic<long> consfm_{0}, consfm_better_{0};
    const SimilarityStarts* sim_ = nullptr;
    bool no_fm_ = false, sim_always_ = false, sim_single_ = false;
    int sim_ratio_ = 0;
    bool sv_search_ = false;
    double sv_max_ = 6;
    std::FILE* sim_log_ = nullptr;
    std::atomic<long> sim_n_{0}, sim_better_{0};
    double t_setup_ = 0, t_initial_ = 0, t_fm_ = 0;
};

}  // namespace wqfm
