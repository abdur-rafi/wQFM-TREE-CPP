#include "exact.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <random>
#include <stdexcept>

#include "thread_pool.hpp"

namespace wqfm {

namespace {

inline uint64_t c2(uint64_t x) { return x < 2 ? 0 : x * (x - 1) / 2; }
inline uint64_t c3(uint64_t x) { return x < 3 ? 0 : x * (x - 1) * (x - 2) / 6; }
inline uint64_t c4(uint64_t x) { return x < 4 ? 0 : x * (x - 1) * (x - 2) * (x - 3) / 24; }
inline uint64_t rank4(int p, int q, int r, int s) { return c4(s) + c3(r) + c2(q) + static_cast<uint64_t>(p); }

// sorted units u[0] < u[1] < u[2] < u[3]: the pairing (0 pq|rs, 1 pr|qs, 2 ps|qr) that puts x and y together
inline int pairing(const int* u, int x, int y) {
    const int p = u[0];
    int partner;
    if (x == p) partner = y;
    else if (y == p) partner = x;
    else {                                    // p pairs with the unit that is neither x nor y
        partner = -1;
        for (int i = 1; i < 4; ++i) if (u[i] != x && u[i] != y) partner = u[i];
    }
    return partner == u[1] ? 0 : partner == u[2] ? 1 : 2;
}

}  // namespace

UnitQuartets::UnitQuartets(const std::vector<uint32_t>& counts, int n, const std::vector<int>& unit,
                           const std::vector<double>& weight, int m)
    : m_(m), w_(3 * c4(static_cast<uint64_t>(m)), 0.0) {
    for (int d = 3; d < n; ++d) {
        const int ud = unit[d];
        for (int c = 2; c < d; ++c) {
            const int uc = unit[c];
            if (uc == ud) continue;
            for (int b = 1; b < c; ++b) {
                const int ub = unit[b];
                if (ub == uc || ub == ud) continue;
                const double wbcd = weight[b] * weight[c] * weight[d];
                const uint64_t base = 3 * (c4(d) + c3(c) + c2(b));
                for (int a = 0; a < b; ++a) {
                    const int ua = unit[a];
                    if (ua == ub || ua == uc || ua == ud) continue;
                    const uint32_t* k = &counts[base + 3 * static_cast<uint64_t>(a)];
                    if ((k[0] | k[1] | k[2]) == 0) continue;
                    int u[4] = {ua, ub, uc, ud};
                    std::sort(u, u + 4);
                    double* W = &w_[3 * rank4(u[0], u[1], u[2], u[3])];
                    const double x = weight[a] * wbcd;
                    W[pairing(u, ua, ub)] += x * k[0];   // ab|cd
                    W[pairing(u, ua, uc)] += x * k[1];   // ac|bd
                    W[pairing(u, ua, ud)] += x * k[2];   // ad|bc
                }
            }
        }
    }
}

double UnitQuartets::score_mask(uint32_t mask) const {
    double total = 0;
    size_t r = 0;
    for (int s = 3; s < m_; ++s)
        for (int q3 = 2; q3 < s; ++q3)
            for (int q = 1; q < q3; ++q)
                for (int p = 0; p < q; ++p, ++r) {
                    const int sp = mask >> p & 1, sq = mask >> q & 1, sr = mask >> q3 & 1, ss = mask >> s & 1;
                    if (sp + sq + sr + ss != 2) continue;
                    const double* W = &w_[3 * r];
                    const int t = sp == sq ? 0 : sp == sr ? 1 : 2;
                    total += 2 * W[t] - (W[0] + W[1] + W[2]);
                }
    return total;
}

double UnitQuartets::score(const std::vector<int8_t>& side) const {
    if (static_cast<int>(side.size()) != m_) throw std::logic_error("UnitQuartets::score: bad bipartition");
    double total = 0;
    size_t r = 0;
    for (int s4 = 3; s4 < m_; ++s4)
        for (int q3 = 2; q3 < s4; ++q3)
            for (int q = 1; q < q3; ++q)
                for (int p = 0; p < q; ++p, ++r) {
                    const int sp = side[p], sq = side[q], sr = side[q3], ss = side[s4];
                    if (sp + sq + sr + ss != 2) continue;
                    const double* W = &w_[3 * r];
                    const int t = sp == sq ? 0 : sp == sr ? 1 : 2;
                    total += 2 * W[t] - (W[0] + W[1] + W[2]);
                }
    return total;
}

namespace {

// FM on the table. With spins s_i = +1 (side 0) or -1 (side 1), four units p, q, r, s with weights W_t and total
// T contribute -T/8 + sum over their 6 pairs of (4 W_t(pair) - T)/8 s_i s_j - T/8 s_p s_q s_r s_s (W_t(pair): the
// topology that pairs them), which is 2 W_t - T when they split two and two and 0 otherwise. So the score is
// c0 + sum_{i<j} J_ij s_i s_j + sum_Q K_Q prod_Q s, and moving v changes it by -2 s_v (h_v + g_v), h_v = sum_j J_vj s_j,
// g_v = sum_{Q with v} K_Q prod_{Q - v} s. Moving u changes h_v by -2 J_vu s_u and g_v by (s_u / 4) sum_{b<c} T_uvbc
// s_b s_c (old s_u): O(n^3 / 2) per move, from T stored per pair of units.
class TableFM {
public:
    TableFM(const std::vector<double>& w, int n) : n_(n), J_(static_cast<size_t>(n) * n, 0.0), h_(n), g_(n), s_(n), tmp_(n) {
        per_ = static_cast<size_t>(c2(static_cast<uint64_t>(n - 2)));
        Tp_.assign(static_cast<size_t>(c2(static_cast<uint64_t>(n))) * per_, 0.0);
        size_t r = 0;
        for (int d = 3; d < n; ++d)
            for (int c = 2; c < d; ++c)
                for (int b = 1; b < c; ++b)
                    for (int a = 0; a < b; ++a, ++r) {
                        const double* W = &w[3 * r];
                        const double T = W[0] + W[1] + W[2];
                        if (T == 0) continue;
                        c0_ -= T / 8;
                        add_pair(a, b, (4 * W[0] - T) / 8); add_pair(c, d, (4 * W[0] - T) / 8);
                        add_pair(a, c, (4 * W[1] - T) / 8); add_pair(b, d, (4 * W[1] - T) / 8);
                        add_pair(a, d, (4 * W[2] - T) / 8); add_pair(b, c, (4 * W[2] - T) / 8);
                        const int u[4] = {a, b, c, d};
                        for (int i = 0; i < 4; ++i)
                            for (int j = i + 1; j < 4; ++j) {
                                int o[2], k = 0;
                                for (int l = 0; l < 4; ++l) if (l != i && l != j) o[k++] = u[l];
                                Tp_[pair_off(u[i], u[j]) + cindex(o[0], o[1], u[i], u[j])] = T;
                            }
                        quads_.push_back({a, b, c, d, -T / 8});
                    }
    }
    int n() const { return n_; }
    void set(const std::vector<int8_t>& side) {
        for (int i = 0; i < n_; ++i) s_[i] = side[i] ? -1.0 : 1.0;
        score_ = c0_;
        for (int v = 0; v < n_; ++v) {
            double h = 0;
            for (int j = 0; j < n_; ++j) h += J_[static_cast<size_t>(v) * n_ + j] * s_[j];
            h_[v] = h;
            score_ += h * s_[v] / 2;            // each pair twice
            g_[v] = 0;
        }
        for (const Quad& q : quads_) {
            const double prod = s_[q.a] * s_[q.b] * s_[q.c] * s_[q.d];
            score_ += q.k * prod;
            g_[q.a] += q.k * prod * s_[q.a];
            g_[q.b] += q.k * prod * s_[q.b];
            g_[q.c] += q.k * prod * s_[q.c];
            g_[q.d] += q.k * prod * s_[q.d];
        }
    }
    double score() const { return score_; }
    double gain(int v) const { return -2 * s_[v] * (h_[v] + g_[v]); }
    int side(int v) const { return s_[v] < 0; }
    std::vector<int8_t> sides() const {
        std::vector<int8_t> out(n_);
        for (int i = 0; i < n_; ++i) out[i] = static_cast<int8_t>(s_[i] < 0);
        return out;
    }
    void flip(int u) {
        const double su = s_[u];
        score_ += gain(u);
        for (int v = 0; v < n_; ++v) {
            if (v == u) continue;
            h_[v] -= 2 * J_[static_cast<size_t>(v) * n_ + u] * su;
            // sum over pairs b < c outside {u, v} of T s_b s_c, the pairs in co-lexicographic order of the
            // units without u and v
            int k = 0;
            for (int x = 0; x < n_; ++x) if (x != u && x != v) tmp_[k++] = s_[x];
            const double* T = &Tp_[pair_off(u, v)];
            double tot = 0;
            size_t at = 0;
            for (int c = 1; c < k; ++c) {
                double acc = 0;
                for (int b = 0; b < c; ++b) acc += T[at + b] * tmp_[b];
                at += c;
                tot += acc * tmp_[c];
            }
            g_[v] += su / 4 * tot;
        }
        s_[u] = -su;
    }
    // One FM pass as Search::fm_pass: returns the gain kept (0: none; the state is then unchanged)
    double pass(int patience) {
        int cnt[2] = {0, 0};
        for (int i = 0; i < n_; ++i) ++cnt[side(i)];
        locked_.assign(n_, 0);
        moves_.clear();
        double cg = 0, best = 0;
        int best_idx = -1;
        const double eps = 1e-6 + 1e-12 * std::fabs(score_);
        for (;;) {
            int pick = -1;
            double bg = 0;
            for (int v = 0; v < n_; ++v) {
                if (locked_[v] || cnt[side(v)] <= 2) continue;
                const double gv = gain(v);
                if (pick < 0 || bg < gv) { pick = v; bg = gv; }
            }
            if (pick < 0) break;
            --cnt[side(pick)];
            flip(pick);
            ++cnt[side(pick)];
            locked_[pick] = 1;
            moves_.push_back(pick);
            cg += bg;
            if (cg > best + eps) { best = cg; best_idx = static_cast<int>(moves_.size()) - 1; }
            if (patience > 0 && static_cast<int>(moves_.size()) - 1 - best_idx >= patience) break;
        }
        if (best_idx == n_ - 1) best_idx = -1;   // every unit moved: the same bipartition
        for (int i = static_cast<int>(moves_.size()) - 1; i > best_idx; --i) flip(moves_[i]);
        return best_idx < 0 ? 0.0 : best;
    }
    void run(int patience) {
        for (int p = 0; p < 1000 && pass(patience) > 0; ++p) {}
    }
    struct State { std::vector<double> s, h, g; double score; };
    State save() const { return {s_, h_, g_, score_}; }
    void load(const State& st) { s_ = st.s; h_ = st.h; g_ = st.g; score_ = st.score; }

private:
    struct Quad { int a, b, c, d; double k; };
    int n_;
    size_t per_ = 0;
    std::vector<double> J_, Tp_, h_, g_, s_, tmp_;
    std::vector<Quad> quads_;
    std::vector<char> locked_;
    std::vector<int> moves_;
    double c0_ = 0, score_ = 0;
    size_t pair_off(int u, int v) const {
        if (u > v) std::swap(u, v);
        return static_cast<size_t>(c2(static_cast<uint64_t>(v)) + static_cast<uint64_t>(u)) * per_;
    }
    // index of the pair b < c among the pairs of units other than u and v (co-lexicographic, units renumbered)
    static size_t cindex(int b, int c, int u, int v) {
        if (b > c) std::swap(b, c);
        const int bb = b - (b > u) - (b > v), cc = c - (c > u) - (c > v);
        return static_cast<size_t>(c2(static_cast<uint64_t>(cc)) + static_cast<uint64_t>(bb));
    }
    void add_pair(int i, int j, double x) {
        J_[static_cast<size_t>(i) * n_ + j] += x;
        J_[static_cast<size_t>(j) * n_ + i] += x;
    }
};

}  // namespace

double UnitQuartets::local_best(std::vector<int8_t>& side, const std::vector<std::vector<int8_t>>& starts,
                                const LocalOptions& opt, int* from) const {
    const int m = m_;
    if (m < 4) throw std::logic_error("UnitQuartets::local_best: needs 4+ units");
    TableFM t(w_, m);
    std::mt19937_64 rng(opt.seed);
    bool have = false;
    TableFM::State best;
    int best_from = 0;
    auto ok = [&](const std::vector<int8_t>& x) {
        int ones = 0;
        for (int8_t v : x) ones += v;
        return ones >= 2 && m - ones >= 2;
    };
    auto consider = [&](int kind) {
        t.run(0);
        if (!have || t.score() > best.score + 1e-6 + 1e-12 * std::fabs(best.score)) {
            best = t.save();
            best_from = kind;
            have = true;
        }
    };
    for (const auto& x : starts) {
        if (static_cast<int>(x.size()) != m || !ok(x)) continue;
        t.set(x);
        consider(0);
    }

    // splits with a two- or three-unit side, scored exactly: P[pair] = score of the pair alone on one side
    if (opt.small > 0) {
        std::vector<double> P(c2(static_cast<uint64_t>(m)), 0.0);
        auto pid = [](int x, int y) { if (x > y) std::swap(x, y); return static_cast<size_t>(c2(static_cast<uint64_t>(y)) + x); };
        auto v4 = [&](int a, int b, int c, int d) {   // 2 W - T of the topology ab|cd
            int u[4] = {a, b, c, d};
            std::sort(u, u + 4);
            const double* W = &w_[3 * rank4(u[0], u[1], u[2], u[3])];
            return 2 * W[pairing(u, a, b)] - (W[0] + W[1] + W[2]);
        };
        size_t r = 0;
        for (int d = 3; d < m; ++d)
            for (int c = 2; c < d; ++c)
                for (int b = 1; b < c; ++b)
                    for (int a = 0; a < b; ++a, ++r) {
                        const double* W = &w_[3 * r];
                        const double T = W[0] + W[1] + W[2];
                        P[pid(a, b)] += 2 * W[0] - T; P[pid(c, d)] += 2 * W[0] - T;
                        P[pid(a, c)] += 2 * W[1] - T; P[pid(b, d)] += 2 * W[1] - T;
                        P[pid(a, d)] += 2 * W[2] - T; P[pid(b, c)] += 2 * W[2] - T;
                    }
        std::vector<std::pair<double, std::vector<int>>> cand;
        for (int b = 1; b < m; ++b)
            for (int a = 0; a < b; ++a) cand.push_back({P[pid(a, b)], {a, b}});
        if (m >= 6)
            for (int c = 2; c < m; ++c)
                for (int b = 1; b < c; ++b)
                    for (int a = 0; a < b; ++a) {
                        const int S[3] = {a, b, c};
                        double sc = 0;
                        for (int i = 0; i < 3; ++i) {      // the pair without S[i], minus its quartets with S[i]
                            const int x = S[(i + 1) % 3], y = S[(i + 2) % 3], z = S[i];
                            sc += P[pid(x, y)];
                            for (int e = 0; e < m; ++e) if (e != a && e != b && e != c) sc -= v4(x, y, z, e);
                        }
                        cand.push_back({sc, {a, b, c}});
                    }
        const size_t K = std::min(cand.size(), static_cast<size_t>(opt.small));
        std::partial_sort(cand.begin(), cand.begin() + K, cand.end(),
                          [](const auto& x, const auto& y) { return x.first > y.first; });
        for (size_t i = 0; i < K; ++i) {
            std::vector<int8_t> x(m, 0);
            for (int u : cand[i].second) x[u] = 1;
            t.set(x);
            consider(1);
        }
    }
    for (int i = 0; i < opt.randoms; ++i) {
        std::vector<int8_t> x(m);
        do { for (auto& v : x) v = static_cast<int8_t>(rng() >> 63); } while (!ok(x));
        t.set(x);
        consider(2);
    }
    if (!have) {                                   // no start given: one random bipartition
        std::vector<int8_t> x(m);
        do { for (auto& v : x) v = static_cast<int8_t>(rng() >> 63); } while (!ok(x));
        t.set(x);
        consider(2);
    }
    const int kmax = std::max(2, m / 10);
    for (int i = 0; i < opt.kicks; ++i) {          // move 2..kmax random units of the best so far
        t.load(best);
        const int k = 2 + static_cast<int>(rng() % static_cast<uint64_t>(kmax - 1));
        int cnt[2] = {0, 0};
        for (int v = 0; v < m; ++v) ++cnt[t.side(v)];
        for (int j = 0; j < k; ++j) {
            const int v = static_cast<int>(rng() % static_cast<uint64_t>(m));
            if (cnt[t.side(v)] <= 2) continue;
            --cnt[t.side(v)];
            t.flip(v);
            ++cnt[t.side(v)];
        }
        consider(3);
    }
    t.load(best);
    side = t.sides();
    if (from) *from = best_from;
    const double exact = score(side);   // the incremental score must agree (it checks every gain used on the way)
    if (std::fabs(exact - best.score) > 1e-6 * std::max(1.0, std::fabs(exact)))
        throw std::logic_error("UnitQuartets::local_best: incremental score " + std::to_string(best.score) + " != " + std::to_string(exact));
    return exact;
}

double UnitQuartets::best(std::vector<int8_t>& side, ThreadPool* pool) const {
    const int m = m_;
    if (m < 4 || m > 31) throw std::logic_error("UnitQuartets::best: needs 4 to 31 units");

    // per free unit v (all but unit m - 1, which stays on side 0): every triple of other units with the
    // score of v paired with each of them (2 W - T); flipping v changes the score by sum over triples of
    // [one other unit opposite v] V_that - [two opposite] V_the_one_with_v
    const int F = m - 1;
    const size_t per = c3(static_cast<uint64_t>(m - 1));
    std::vector<uint32_t> tm(static_cast<size_t>(F) * per * 3);
    std::vector<double> tv(static_cast<size_t>(F) * per * 4);
    for (int v = 0; v < F; ++v) {
        size_t k = 0;
        int o[31];
        int no = 0;
        for (int x = 0; x < m; ++x) if (x != v) o[no++] = x;
        for (int i = 0; i < no; ++i)
            for (int j = i + 1; j < no; ++j)
                for (int l = j + 1; l < no; ++l, ++k) {
                    const int a = o[i], b = o[j], c = o[l];
                    int u[4] = {v, a, b, c};
                    std::sort(u, u + 4);
                    const double* W = &w_[3 * rank4(u[0], u[1], u[2], u[3])];
                    const double T = W[0] + W[1] + W[2];
                    const size_t at = static_cast<size_t>(v) * per + k;
                    tm[3 * at] = uint32_t(1) << a;
                    tm[3 * at + 1] = uint32_t(1) << b;
                    tm[3 * at + 2] = uint32_t(1) << c;
                    const double va = 2 * W[pairing(u, v, a)] - T, vb = 2 * W[pairing(u, v, b)] - T,
                                 vc = 2 * W[pairing(u, v, c)] - T;
                    tv[4 * at] = va;
                    tv[4 * at + 1] = vb;
                    tv[4 * at + 2] = vc;
                    tv[4 * at + 3] = va + vb + vc;
                }
    }
    auto delta = [&](uint32_t mask, int v) {
        const uint32_t opp = (mask >> v & 1) ? ~mask : mask;   // bit x set: x is on the other side from v
        const uint32_t* M = &tm[3 * static_cast<size_t>(v) * per];
        const double* V = &tv[4 * static_cast<size_t>(v) * per];
        double d = 0;
        for (size_t k = 0; k < per; ++k) {
            const double ya = (opp & M[3 * k]) != 0, yb = (opp & M[3 * k + 1]) != 0, yc = (opp & M[3 * k + 2]) != 0;
            const double n = ya + yb + yc;
            const double s1 = ya * V[4 * k] + yb * V[4 * k + 1] + yc * V[4 * k + 2];
            d += (n == 1) * s1 - (n == 2) * (V[4 * k + 3] - s1);
        }
        return d;
    };

    // chunks: the high H free units fixed per chunk, the low L = F - H enumerated in Gray-code order
    const int H = std::min(F - 1, 6), L = F - H;
    const int chunks = 1 << H;
    struct Best { double s; uint32_t mask; bool any; };
    std::vector<Best> res(chunks, Best{0, 0, false});
    auto run = [&](int ch, int) {
        uint32_t mask = static_cast<uint32_t>(ch) << L;
        double s = score_mask(mask);
        Best b{0, 0, false};
        auto consider = [&] {
            const int ones = std::popcount(mask);
            if (ones >= 2 && m - ones >= 2 && (!b.any || s > b.s)) b = Best{s, mask, true};
        };
        consider();
        const uint64_t steps = uint64_t(1) << L;
        for (uint64_t i = 1; i < steps; ++i) {
            const int v = std::countr_zero(i);
            s += delta(mask, v);
            mask ^= uint32_t(1) << v;
            consider();
        }
        res[ch] = b;
    };
    if (pool && chunks > 1) pool->parallel_for(chunks, run);
    else for (int ch = 0; ch < chunks; ++ch) run(ch, 0);

    Best b{0, 0, false};
    for (const Best& r : res) if (r.any && (!b.any || r.s > b.s)) b = r;
    side.assign(m, 0);
    for (int i = 0; i < m; ++i) side[i] = static_cast<int8_t>(b.mask >> i & 1);
    return score_mask(b.mask);   // from scratch: no drift from the incremental sums
}

}  // namespace wqfm
