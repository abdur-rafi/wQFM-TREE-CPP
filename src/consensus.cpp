#include "consensus.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "greedy.hpp"
#include "trace.hpp"

namespace wqfm {
namespace {

void erase_first(std::vector<int>& v, int x) {
    auto it = std::find(v.begin(), v.end(), x);
    if (it != v.end()) v.erase(it);
}

}  // namespace

ConsensusPartitioner::ConsensusPartitioner(const ParsedTree& t, const Taxa& taxa)
    : childs_(t.children), parent_(t.parent), root_(t.root), n_(taxa.size()) {
    taxon_.assign(t.parent.size(), -1);
    std::vector<char> seen(n_, 0);
    for (size_t v = 0; v < t.parent.size(); ++v) {
        if (!t.children[v].empty()) continue;
        const int id = taxa.find(t.label[v]);
        if (id < 0) throw std::runtime_error("consensus tree: unknown taxon '" + t.label[v] + "'");
        if (seen[id]) throw std::runtime_error("consensus tree: taxon '" + t.label[v] + "' appears twice");
        seen[id] = 1;
        taxon_[v] = id;
    }
    for (int id = 0; id < n_; ++id)
        if (!seen[id]) throw std::runtime_error("consensus tree is missing taxon '" + taxa.label[id] + "'");

    if (childs_[root_].size() > 2) balance_root();

    // post-order in child-list order (Java Tree.topSort)
    std::vector<std::pair<int, size_t>> st{{root_, 0}};
    while (!st.empty()) {
        auto& [v, k] = st.back();
        if (k < childs_[v].size()) {
            const int c = childs_[v][k++];
            st.emplace_back(c, 0);
        } else {
            topo_.push_back(v);
            st.pop_back();
        }
    }
}

// Java Tree.balanceRoot: re-root next to the node whose subtree node count is closest to half
void ConsensusPartitioner::balance_root() {
    const int n = static_cast<int>(parent_.size());
    std::vector<int> cnt(n, 1);
    for (int v = 0; v < n; ++v)                   // creation order: children before parents
        for (int c : childs_[v]) cnt[v] += cnt[c];
    int closest = root_, diff = n;
    for (int i = 0; i < n; ++i) {
        const int v = std::abs(n / 2 - cnt[i]);
        if (v < diff) { diff = v; closest = i; }
    }
    const int cp = parent_[closest];
    if (cp < 0) throw std::runtime_error("consensus tree: cannot re-balance the root");
    erase_first(childs_[cp], closest);
    int curr = cp, currp = parent_[curr];
    while (curr != -1 && currp != -1) {
        childs_[curr].push_back(currp);
        erase_first(childs_[currp], curr);
        const int temp = currp;
        currp = parent_[currp];
        parent_[temp] = curr;
        curr = temp;
    }
    const int r = n;
    childs_.push_back({closest, cp});
    parent_.push_back(-1);
    taxon_.push_back(-1);
    parent_[closest] = r;
    parent_[cp] = r;
    root_ = r;
}

void ConsensusPartitioner::make(Subproblem& sp, bool allow_singleton, IScorer& scorer, const DummyPool& pool,
                                Trace* trace, const Replay* replay, double alpha, std::vector<int8_t>* candidates) const {
    const bool tqmc = tqmc_ || !std::isnan(alpha);
    if (std::isnan(alpha)) alpha = tqmc_alpha_;
    const int R = static_cast<int>(sp.reals.size()), D = static_cast<int>(sp.dummies.size());
    const std::string key = (trace || replay) ? sub_key(sp, pool) : std::string();   // O(n): only when needed
    if (trace) trace->line("P " + key);

    // weights as in Java: 1 for real taxa, Eq. 1 for taxa under a dummy
    std::vector<double> weight(n_, 0.0);
    std::vector<int> real_index(n_, -1), in_dummy(n_, -1);
    for (int i = 0; i < R; ++i) { weight[sp.reals[i]] = 1; real_index[sp.reals[i]] = i; }
    for (int j = 0; j < D; ++j) {
        pool.coeffs(sp.dummies[j], 1.0, weight);
        for (int y : pool[sp.dummies[j]].flat) { weight[y] = 1 / weight[y]; in_dummy[y] = j; }
    }

    const int N = static_cast<int>(childs_.size());
    std::vector<int> real_cnt(N, 0);
    std::vector<double> dw(static_cast<size_t>(N) * D, 0.0);

    std::vector<int8_t> pr(R), pd(D), best_r, best_d;
    std::unordered_map<std::string, int> cache;   // bipartition -> its index in the batch
    std::vector<int> stack;
    std::vector<std::pair<int, int>> cands;  // (subtree node, batch index) in Java's order
    ScoreBatch batch;                        // the distinct bipartitions, scored together below
    std::vector<int8_t> cur_r, cur_d;        // the batch's last bipartition
    bool fresh = true;                       // batch empty: the scorer holds no partition yet
    const SubForest& sf = scorer.forest();
    const int max_real_moves = std::max(1, sf.k ? sf.nodes() / sf.k / 8 : 1);   // ~ cost of one rebuild

    // the bipartition of candidate node c: its subtree's units on side 1 (a dummy where it has >= half
    // its weight)
    auto candidate = [&](int c, std::vector<int8_t>& part_r, std::vector<int8_t>& part_d) {
        part_r.assign(R, 0);
        stack.assign(1, c);
        while (!stack.empty()) {
            const int u = stack.back();
            stack.pop_back();
            if (childs_[u].empty()) { if (real_index[taxon_[u]] >= 0) part_r[real_index[taxon_[u]]] = 1; }
            else stack.insert(stack.end(), childs_[u].begin(), childs_[u].end());
        }
        part_d.resize(D);
        const double* dc = &dw[static_cast<size_t>(c) * D];
        for (int j = 0; j < D; ++j) part_d[j] = dc[j] >= .5 ? 1 : 0;
    };

    std::vector<int> order;                  // the candidate nodes, in Java's order
    std::vector<char> is_cand(N, 0);
    for (int v : topo_) {
        double* dv = &dw[static_cast<size_t>(v) * D];
        if (childs_[v].empty()) {
            const int t = taxon_[v];
            if (real_index[t] >= 0) real_cnt[v] = 1;
            else if (weight[t] != 0) dv[in_dummy[t]] = weight[t];
            continue;
        }
        for (int c : childs_[v]) {
            const double* dc = &dw[static_cast<size_t>(c) * D];
            int pa = real_cnt[c], pb = R - pa;
            for (int j = 0; j < D; ++j) {
                dv[j] += dc[j];
                if (dc[j] >= .5) ++pa; else ++pb;
            }
            real_cnt[v] += real_cnt[c];
            if (!((pa > 1 && pb > 1) || (allow_singleton && pa >= 1 && pb >= 1))) continue;
            order.push_back(c);
            is_cand[c] = 1;
        }
    }

    // Score them through one sequence of moves (Scorer: each step costs about its moved units' paths in the
    // gene trees) when that is estimated cheaper than a batch of bipartitions (about one pass over the trees
    // each); both give the same values up to rounding.
    MoveSeq seq;
    std::vector<int> step_of;
    bool by_moves = false;
    const double move_cost = candidates || tqmc || power_ != 0 || moves_ < 0 ? -1.0 : scorer.move_cost();
    if (move_cost >= 0 && !order.empty()) {
        step_of.assign(N, -1);
        moves_small_to_large(is_cand, real_index, dw, R, D, seq, step_of);
        long real_moves = 0, dummy_moves = 0;
        for (int u : seq.units) ++(u < R ? real_moves : dummy_moves);
        // a dummy move touches the paths of all its taxa's clusters: counted as kDummyMove real moves
        constexpr double kDummyMove = 8;
        by_moves = moves_ > 0 || 1 + move_cost * (static_cast<double>(real_moves) + kDummyMove * dummy_moves) < static_cast<double>(order.size());
    }
    for (int c : order) {
        if (by_moves) {
            cands.emplace_back(c, step_of[c]);
            continue;
        }
        candidate(c, pr, pd);

        const std::string bits = part_bits(pr, pd);
        auto it = cache.find(bits);
        if (it == cache.end()) {
            // reach this candidate from the previous one: consecutive candidates usually differ in a
            // few real taxa, and moving those is cheaper than rebuilding (a dummy move costs a full
            // pass anyway)
            int diff_r = 0, diff_d = 0;
            if (!fresh) {
                for (int i = 0; i < R; ++i) diff_r += pr[i] != cur_r[i];
                for (int j = 0; j < D; ++j) diff_d += pd[j] != cur_d[j];
            }
            const bool reset = fresh || diff_d > 0 || diff_r > max_real_moves;
            batch.reset.push_back(reset);
            if (!reset)
                for (int i = 0; i < R; ++i) if (pr[i] != cur_r[i]) batch.moved.push_back(i);
            batch.off.push_back(static_cast<int>(batch.moved.size()));
            batch.sides.insert(batch.sides.end(), pr.begin(), pr.end());
            batch.sides.insert(batch.sides.end(), pd.begin(), pd.end());
            cur_r = pr;
            cur_d = pd;
            fresh = false;
            it = cache.emplace(bits, batch.size() - 1).first;
        }
        cands.emplace_back(c, it->second);
    }
    if (candidates) {
        *candidates = batch.sides;
        return;
    }
    std::vector<double> score;
    if (by_moves) {
        const double k = scorer.kappa();
        if (init_kappa_ >= 0) scorer.set_kappa(init_kappa_);
        scorer.score_moves(seq, score);
        scorer.set_kappa(k);
    } else if (tqmc) {                       // 2F (kappa 0) and 2F - T (kappa 1), the unit counts from the sides
        std::vector<double> s1;
        scorer.set_kappa(0);
        scorer.scores(batch, score);
        scorer.set_kappa(1);
        scorer.scores(batch, s1);
        const size_t n = static_cast<size_t>(R + D);
        for (size_t q = 0; q < score.size(); ++q) {
            double a = 0;
            for (size_t u = 0; u < n; ++u) a += batch.sides[q * n + u] == 0;
            score[q] = tqmc_objective(score[q], score[q] - s1[q], a, static_cast<double>(n) - a, tqmc_k_, alpha, tqmc_dscale_);
        }
    } else if (power_ == 0) {
        const double k = scorer.kappa();
        if (init_kappa_ >= 0) scorer.set_kappa(init_kappa_);
        scorer.scores(batch, score);
        scorer.set_kappa(k);
    } else {                                 // 2F (kappa 0) and 2F - T (kappa 1), then the objective
        std::vector<double> s1;
        scorer.set_kappa(0);
        scorer.scores(batch, score);
        scorer.set_kappa(1);
        scorer.scores(batch, s1);
        for (size_t q = 0; q < score.size(); ++q) {
            const double T = score[q] - s1[q];
            score[q] = T > 0 ? (score[q] - kappa_ * T) / std::pow(T, power_) : 0.0;
        }
    }
    if (trace) for (const auto& [c, q] : cands) trace->line("C " + Trace::num(score[q]));

    // Java keeps the first candidate with the largest score (strict >). Its tied scores are bit-identical
    // (the same quartet weights summed), ours carry rounding noise that would pick an arbitrary one of
    // them, so scores within a tolerance of the largest count as tied and the first of them wins. Noise
    // is below ~1e-13 of the largest |score| (or of the weight scale when all scores are ~0); distinct
    // scores of the best candidates differ by more than 1e-4 of it on the ASTRAL-II and simulated data.
    if (!cands.empty()) {
        double max_s = score[cands[0].second], mag = 0;
        for (const auto& [c, q] : cands) {
            max_s = std::max(max_s, score[q]);
            mag = std::max(mag, std::fabs(score[q]));
        }
        const double tol = 1e-9 * mag + (power_ == 0 && !tqmc ? 1e-16 * scorer.scale() : 0.0);
        for (const auto& [c, q] : cands) {
            if (score[q] >= max_s - tol) {
                candidate(c, best_r, best_d);
                break;
            }
        }
    } else {                // Java falls back to RandPartition: first half of the units on side 0
        int pa = (R + D) / 2;
        best_r.assign(R, 1);
        best_d.assign(D, 1);
        for (int i = 0; i < R && pa > 0; ++i, --pa) best_r[i] = 0;
        for (int j = 0; j < D && pa > 0; ++j, --pa) best_d[j] = 0;
    }
    if (replay) {
        auto it = replay->parts.find(key);
        if (it != replay->parts.end() && !it->second.result.empty()) {
            auto [r, d] = parse_bits(it->second.result);
            if (static_cast<int>(r.size()) != R || static_cast<int>(d.size()) != D)
                throw std::runtime_error("replay: partition size mismatch for " + key);
            best_r = std::move(r);
            best_d = std::move(d);
        }
    }
    sp.part_r = best_r;
    sp.part_d = best_d;
    if (trace) trace->line("R " + part_bits(sp.part_r, sp.part_d));
}

// The candidates as one sequence of moves, from all units on side 0, visiting the consensus tree small to large: at
// a node, the subtrees of its children other than the one with the most real units (the heavy child) are each
// placed on side 1, scored and cleared, then the heavy child's, and the node's subtree is completed by adding the
// others again. A real unit is thus moved twice per light edge above it, O(log n) times. A candidate's step holds
// the net moves since the step before, and sets every dummy to the side with at least half its weight there (as
// candidate() does), so each step is exactly that candidate's bipartition.
void ConsensusPartitioner::moves_small_to_large(const std::vector<char>& is_cand, const std::vector<int>& real_index,
                                                const std::vector<double>& dw, int R, int D, MoveSeq& seq,
                                                std::vector<int>& step_of) const {
    const int N = static_cast<int>(childs_.size());
    // the real units in depth-first order, and each node's range of them
    std::vector<int> lo(N, 0), hi(N, 0), heavy(N, -1), units;
    {
        std::vector<std::pair<int, size_t>> st{{root_, 0}};
        lo[root_] = 0;
        while (!st.empty()) {
            auto& [v, k] = st.back();
            if (k < childs_[v].size()) {
                const int c = childs_[v][k++];
                lo[c] = static_cast<int>(units.size());
                st.emplace_back(c, 0);
                continue;
            }
            if (childs_[v].empty() && real_index[taxon_[v]] >= 0) units.push_back(real_index[taxon_[v]]);
            hi[v] = static_cast<int>(units.size());
            st.pop_back();
        }
    }
    for (int v = 0; v < N; ++v) {
        int best = -1;
        for (int c : childs_[v])
            if (hi[c] - lo[c] > best) { best = hi[c] - lo[c]; heavy[v] = c; }
    }
    std::vector<char> want(R, 0), cur(R, 0), touched(R, 0), curd(D, 0);
    std::vector<int> pending;
    auto place = [&](int c, char side) {
        for (int x = lo[c]; x < hi[c]; ++x) {
            const int i = units[x];
            want[i] = side;
            if (!touched[i]) { touched[i] = 1; pending.push_back(i); }
        }
    };
    auto emit = [&](int c) {
        for (int i : pending) {
            touched[i] = 0;
            if (want[i] != cur[i]) { cur[i] = want[i]; seq.units.push_back(i); }
        }
        pending.clear();
        const double* dc = &dw[static_cast<size_t>(c) * D];
        for (int j = 0; j < D; ++j) {
            const char s = dc[j] >= .5 ? 1 : 0;
            if (s != curd[j]) { curd[j] = s; seq.units.push_back(R + j); }
        }
        seq.off.push_back(static_cast<int>(seq.units.size()));
        step_of[c] = seq.steps() - 1;
    };
    // frames (node, next child); child index nc: the heavy child is next; nc + 1: all children done
    std::vector<std::pair<int, int>> st{{root_, 0}};
    while (!st.empty()) {
        const int v = st.back().first, i = st.back().second, nc = static_cast<int>(childs_[v].size());
        if (i < nc) {
            st.back().second = i + 1;
            if (childs_[v][i] != heavy[v]) st.emplace_back(childs_[v][i], 0);
            continue;
        }
        if (i == nc) {
            st.back().second = nc + 1;
            if (heavy[v] >= 0) { st.emplace_back(heavy[v], 0); continue; }
        }
        if (nc == 0) place(v, 1);               // a leaf (a real unit, or none)
        for (int c : childs_[v]) if (c != heavy[v]) place(c, 1);
        if (is_cand[v]) emit(v);
        st.pop_back();
        if (!st.empty() && heavy[st.back().first] != v) place(v, 0);   // a light child: clear it again
    }
}

ConsensusPartitioner::Extension ConsensusPartitioner::extend(const SplitCounts& counts, double collapse, int groupings, int pool_max) {
    Extension ex;
    const int N = static_cast<int>(childs_.size()), k = counts.trees();
    std::vector<int> size(N, 0), leaf(n_, -1);
    std::vector<std::vector<char>> in(N);          // the taxa below each node
    for (int v : topo_) {
        in[v].assign(n_, 0);
        if (childs_[v].empty()) {
            in[v][taxon_[v]] = 1;
            size[v] = 1;
            leaf[taxon_[v]] = v;
            continue;
        }
        for (int c : childs_[v]) {
            for (int t = 0; t < n_; ++t) in[v][t] |= in[c][t];
            size[v] += size[c];
        }
    }
    auto norm = [&](const std::vector<char>& x) {   // the side without taxon 0
        std::string s(n_, '0');
        for (int t = 0; t < n_; ++t) s[t] = static_cast<char>('0' + ((x[t] != 0) != (x[0] != 0)));
        return s;
    };

    // kept: leaves, the root and the splits in at least `collapse` of the gene trees
    std::vector<char> kept(N, 0);
    std::unordered_map<std::string, char> in_tree;   // the consensus splits: kept or not
    for (int v = 0; v < N; ++v) {
        if (childs_[v].empty() || v == root_) { kept[v] = 1; continue; }
        if (size[v] < 2 || size[v] > n_ - 2) continue;   // trivial (next to the root)
        auto [it, fresh] = in_tree.try_emplace(norm(in[v]), 0);   // the root's two branches are one split
        if (fresh) {
            ++ex.splits;
            it->second = counts.count(in[v]) >= collapse * k;
            ex.kept += it->second;
        }
        kept[v] = it->second;
    }
    // the tree of the kept nodes
    std::vector<int> cpar(N, -1);
    std::vector<std::vector<int>> ckids(N);
    for (auto it = topo_.rbegin(); it != topo_.rend(); ++it) {   // parents first
        const int v = *it;
        if (v == root_) continue;
        const int p = parent_[v];
        cpar[v] = kept[p] ? p : cpar[p];
        if (kept[v]) ckids[cpar[v]].push_back(v);
    }

    std::vector<std::pair<int, std::vector<char>>> list;   // (gene trees, taxa of one side)
    std::unordered_set<std::string> seen;
    std::vector<char> x(n_);
    for (int u = 0; u < N; ++u) {
        if (!kept[u] || childs_[u].empty()) continue;
        const int c = static_cast<int>(ckids[u].size()), degree = c + (u == root_ ? 0 : 1);
        if (degree < 4) continue;
        ++ex.polytomies;
        ex.max_degree = std::max(ex.max_degree, degree);
        if (degree > groupings) continue;
        // every union of 2+ children whose complement holds 2+ neighbours (the parent side counts as one)
        for (uint32_t mask = 1; mask + 1 < (1u << c); ++mask) {
            const int s = __builtin_popcount(mask);
            if (s < 2 || degree - s < 2) continue;
            std::fill(x.begin(), x.end(), 0);
            for (int b = 0; b < c; ++b)
                if (mask >> b & 1) for (int t = 0; t < n_; ++t) x[t] |= in[ckids[u][b]][t];
            const std::string key = norm(x);
            if (in_tree.count(key) || !seen.insert(key).second) continue;
            ++ex.groupings;
            list.emplace_back(counts.count(x), x);
        }
    }

    // gene-tree splits in which one side is a union of 2+ children of one kept node (with the root placed as here)
    std::vector<int> cnt(N);
    auto refines = [&](const std::vector<char>& y) {
        for (int flip = 0; flip < 2; ++flip) {
            int s = 0, any = -1;
            for (int t = 0; t < n_; ++t) if ((y[t] != 0) != (flip == 1)) { ++s; any = t; }
            for (int v : topo_) {
                if (childs_[v].empty()) { cnt[v] = ((y[taxon_[v]] != 0) != (flip == 1)) ? 1 : 0; continue; }
                cnt[v] = 0;
                for (int c : childs_[v]) cnt[v] += cnt[c];
            }
            int u = leaf[any];
            while (cnt[u] < s) u = cpar[u];
            bool ok = true;
            int full = 0;
            for (int c : ckids[u]) {
                if (cnt[c] == size[c]) ++full;
                else if (cnt[c] != 0) { ok = false; break; }
            }
            if (ok && full >= 2) return true;
        }
        return false;
    };
    counts.for_each([&](const std::vector<char>& y, int count) {
        if (ex.alternatives >= pool_max) return false;
        const std::string key = norm(y);
        if (in_tree.count(key) || seen.count(key) || !refines(y)) return true;
        seen.insert(key);
        list.emplace_back(count, y);
        ++ex.alternatives;
        return true;
    });
    std::stable_sort(list.begin(), list.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
    alts_.clear();
    for (auto& [c, y] : list) alts_.push_back(std::move(y));
    return ex;
}

void ConsensusPartitioner::alternatives(const Subproblem& sp, IScorer& scorer, const DummyPool& pool, const AltOptions& opt,
                                        std::vector<int8_t>& sides, std::vector<double>& scores, std::vector<int>& kinds) const {
    const int R = static_cast<int>(sp.reals.size()), D = static_cast<int>(sp.dummies.size()), m = R + D;
    std::vector<double> weight(n_, 0.0), total(D, 0.0);
    std::vector<int> real_index(n_, -1), in_dummy(n_, -1);
    for (int i = 0; i < R; ++i) { weight[sp.reals[i]] = 1; real_index[sp.reals[i]] = i; }
    for (int j = 0; j < D; ++j) {
        pool.coeffs(sp.dummies[j], 1.0, weight);
        for (int y : pool[sp.dummies[j]].flat) { weight[y] = 1 / weight[y]; in_dummy[y] = j; total[j] += weight[y]; }
    }

    ScoreBatch batch;
    std::vector<int8_t> cur_r, cur_d;
    bool fresh = true;
    const SubForest& sf = scorer.forest();
    const int max_real_moves = std::max(1, sf.k ? sf.nodes() / sf.k / 8 : 1);
    std::unordered_set<std::string> seen;           // a bipartition with unit 0 on side 0
    kinds.clear();
    auto add = [&](const std::vector<int8_t>& pr, const std::vector<int8_t>& pd, int kind) {
        int a = 0;
        for (int8_t s : pr) a += s;
        for (int8_t s : pd) a += s;
        if (a < 1 || a > m - 1) return false;
        const int8_t f0 = R ? pr[0] : pd[0];
        std::string key(m, '0');
        for (int i = 0; i < R; ++i) key[i] = static_cast<char>('0' + (pr[i] ^ f0));
        for (int j = 0; j < D; ++j) key[R + j] = static_cast<char>('0' + (pd[j] ^ f0));
        if (!seen.insert(key).second) return false;
        int diff_r = 0, diff_d = 0;
        if (!fresh) {
            for (int i = 0; i < R; ++i) diff_r += pr[i] != cur_r[i];
            for (int j = 0; j < D; ++j) diff_d += pd[j] != cur_d[j];
        }
        const bool reset = fresh || diff_d > 0 || diff_r > max_real_moves;
        batch.reset.push_back(reset);
        if (!reset)
            for (int i = 0; i < R; ++i) if (pr[i] != cur_r[i]) batch.moved.push_back(i);
        batch.off.push_back(static_cast<int>(batch.moved.size()));
        batch.sides.insert(batch.sides.end(), pr.begin(), pr.end());
        batch.sides.insert(batch.sides.end(), pd.begin(), pd.end());
        cur_r = pr;
        cur_d = pd;
        fresh = false;
        kinds.push_back(kind);
        return true;
    };
    // w: each dummy's weight on side 1; the dummy goes there with at least half of it (as make()), and the
    // ambiguous ones (lo <= share <= hi) to either side
    std::vector<int8_t> pd(D), vd(D);
    std::vector<int> amb;
    auto add_variants = [&](const std::vector<int8_t>& pr, const std::vector<double>& w, int kind) {
        amb.clear();
        for (int j = 0; j < D; ++j) {
            pd[j] = w[j] >= .5 ? 1 : 0;
            const double share = total[j] > 0 ? w[j] / total[j] : 0;
            if (share >= opt.lo && share <= opt.hi) amb.push_back(j);
        }
        std::stable_sort(amb.begin(), amb.end(), [&](int a, int b) {
            return std::fabs(w[a] / total[a] - .5) < std::fabs(w[b] / total[b] - .5);
        });
        if (static_cast<int>(amb.size()) > opt.dummy_max) amb.resize(opt.dummy_max);
        bool any = false;
        for (uint32_t mask = 0; mask < (1u << amb.size()); ++mask) {
            vd = pd;
            for (size_t b = 0; b < amb.size(); ++b) if (mask >> b & 1) vd[amb[b]] ^= 1;
            any |= add(pr, vd, kind + (mask ? 2 : 0));
        }
        return any;
    };

    // the consensus edges, as make() with allow_singleton
    const int N = static_cast<int>(childs_.size());
    std::vector<int> real_cnt(N, 0), stack;
    std::vector<double> dw(static_cast<size_t>(N) * D, 0.0), w(D);
    std::vector<int8_t> pr(R);
    for (int v : topo_) {
        double* dv = &dw[static_cast<size_t>(v) * D];
        if (childs_[v].empty()) {
            const int t = taxon_[v];
            if (real_index[t] >= 0) real_cnt[v] = 1;
            else if (weight[t] != 0) dv[in_dummy[t]] = weight[t];
            continue;
        }
        for (int c : childs_[v]) {
            const double* dc = &dw[static_cast<size_t>(c) * D];
            int pa = real_cnt[c], pb = R - pa;
            for (int j = 0; j < D; ++j) {
                dv[j] += dc[j];
                if (dc[j] >= .5) ++pa; else ++pb;
            }
            real_cnt[v] += real_cnt[c];
            if (pa < 1 || pb < 1) continue;
            std::fill(pr.begin(), pr.end(), 0);
            stack.assign(1, c);
            while (!stack.empty()) {
                const int u = stack.back();
                stack.pop_back();
                if (childs_[u].empty()) { if (real_index[taxon_[u]] >= 0) pr[real_index[taxon_[u]]] = 1; }
                else stack.insert(stack.end(), childs_[u].begin(), childs_[u].end());
            }
            for (int j = 0; j < D; ++j) w[j] = dc[j];
            add_variants(pr, w, 0);
        }
    }
    // the extension's alternatives, the most frequent first
    int added = 0;
    for (const auto& x : alts_) {
        if (added >= opt.alternatives) break;
        int pa = 0;
        for (int i = 0; i < R; ++i) {
            pr[i] = x[sp.reals[i]] ? 1 : 0;
            pa += pr[i];
        }
        for (int j = 0; j < D; ++j) {
            w[j] = 0;
            for (int y : pool[sp.dummies[j]].flat) if (x[y]) w[j] += weight[y];
            pa += w[j] >= .5;
        }
        if (pa < 1 || pa > m - 1) continue;
        if (add_variants(pr, w, 1)) ++added;
    }
    sides = batch.sides;
    scores.clear();
    if (batch.size()) scorer.scores(batch, scores);
}

}  // namespace wqfm
