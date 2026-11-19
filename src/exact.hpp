#pragma once

#include <cstdint>
#include <vector>

namespace wqfm {

class ThreadPool;

// Experimental (--init-exact): the quartets of one subproblem as weights per four units, from the dense
// quartet counts of the gene trees (quartet_counts, qfm.hpp), and the best of all its bipartitions under
// the default objective (satisfied - violated, kappa 1, unweighted).
//
// A quartet of taxa a, b, c, d under four different units counts with the product of the taxa's weights
// (1 for a real taxon, 1 / coefficient under a dummy, as the Scorer); quartets with two taxa under one unit
// do not count, and neither do unresolved ones (they weigh 1 - kappa = 0). A bipartition that puts two of
// four units on each side scores 2 W_sat - T for them: W_sat the weight of the topology it satisfies, T
// the weight of all three.
class UnitQuartets {
public:
    // counts: quartet_counts on n taxa; unit[t] in [0, m) and weight[t] for every taxon t
    UnitQuartets(const std::vector<uint32_t>& counts, int n, const std::vector<int>& unit,
                 const std::vector<double>& weight, int m);
    int units() const { return m_; }
    double score(const std::vector<int8_t>& side) const;
    // The highest score over the bipartitions with at least two units per side (m in [4, 31]); side gets
    // the first one found with it (enumeration order: Gray code within chunks of the high units; independent
    // of the thread count). pool: enumerate the chunks in parallel (nullptr: here).
    double best(std::vector<int8_t>& side, ThreadPool* pool) const;

    // Local search on the table (--init-local): FM passes (the best gain among unlocked units on a side with
    // more than 2 units, the best prefix kept, passes until one gains nothing) from each start: `starts`
    // (bipartitions of the units with 2+ per side), the `small` best splits with a two- or three-unit side,
    // `randoms` random bipartitions, then `kicks` times from the best so far with a few random units moved.
    // Returns the best score found (from scratch) and its bipartition in side; from: the kind of start that
    // found it (0 given, 1 small side, 2 random, 3 kick). Deterministic for a given seed.
    struct LocalOptions { int kicks = 300, randoms = 30, small = 20; uint64_t seed = 1; };
    double local_best(std::vector<int8_t>& side, const std::vector<std::vector<int8_t>>& starts,
                      const LocalOptions& opt, int* from) const;

private:
    int m_;
    std::vector<double> w_;   // 3 per four units p < q < r < s in co-lexicographic order: pq|rs, pr|qs, ps|qr
    double score_mask(uint32_t mask) const;
};

}  // namespace wqfm
