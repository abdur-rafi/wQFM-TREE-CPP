#include "similarity.hpp"

#include "scorer.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <unordered_map>
#include <utility>

namespace wqfm {
namespace {

double c2(double s) { return s * (s - 1) / 2; }

std::uint64_t mix(std::uint64_t x) {   // splitmix64
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Neighbour joining on an m x m dissimilarity matrix; the taxa (units) below each node it creates, which are
// the splits of the tree's internal branches (m - 3 of them for m >= 4).
std::vector<std::vector<int>> nj_clusters(std::vector<double> d, int m) {
    std::vector<std::vector<int>> members(m), out;
    for (int i = 0; i < m; ++i) members[i] = {i};
    std::vector<int> act(m);
    std::iota(act.begin(), act.end(), 0);
    std::vector<double> r(m, 0.0);
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j) r[i] += d[static_cast<size_t>(i) * m + j];
    while (act.size() > 3) {
        const double a = static_cast<double>(act.size());
        int bi = -1, bj = -1;
        double bq = 0;
        for (size_t x = 0; x < act.size(); ++x)
            for (size_t y = x + 1; y < act.size(); ++y) {
                const int i = act[x], j = act[y];
                const double q = (a - 2) * d[static_cast<size_t>(i) * m + j] - r[i] - r[j];
                if (bi < 0 || q < bq) { bq = q; bi = i; bj = j; }
            }
        const double dij = d[static_cast<size_t>(bi) * m + bj];
        double ri = 0;
        for (int k : act) {
            if (k == bi || k == bj) continue;
            const double dik = d[static_cast<size_t>(bi) * m + k], djk = d[static_cast<size_t>(bj) * m + k];
            const double nd = (dik + djk - dij) / 2;
            r[k] += nd - dik - djk;
            ri += nd;
            d[static_cast<size_t>(bi) * m + k] = d[static_cast<size_t>(k) * m + bi] = nd;
        }
        r[bi] = ri;
        members[bi].insert(members[bi].end(), members[bj].begin(), members[bj].end());
        act.erase(std::find(act.begin(), act.end(), bj));
        const int s = static_cast<int>(members[bi].size());
        if (s >= 2 && s <= m - 2) out.push_back(members[bi]);
    }
    return out;
}

// The units in the order of their first principal coordinate: the eigenvector of the largest eigenvalue of
// B = -1/2 J (d o d) J, by power iteration (shifted when the dominant eigenvalue is negative).
std::vector<int> mds_order(const std::vector<double>& d, int m) {
    std::vector<double> b(static_cast<size_t>(m) * m), row(m, 0.0);
    double all = 0;
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < m; ++j) {
            const double x = d[static_cast<size_t>(i) * m + j];
            row[i] += x * x;
        }
        all += row[i];
        row[i] /= m;
    }
    all /= static_cast<double>(m) * m;
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j) {
            const double x = d[static_cast<size_t>(i) * m + j];
            b[static_cast<size_t>(i) * m + j] = -0.5 * (x * x - row[i] - row[j] + all);
        }
    // start: the column of B with the largest norm (B 1 = 0, so it lies in the span of the other eigenvectors)
    std::vector<double> start(m, 0.0);
    double best = -1;
    for (int j = 0; j < m; ++j) {
        double s = 0;
        for (int i = 0; i < m; ++i) s += b[static_cast<size_t>(i) * m + j] * b[static_cast<size_t>(i) * m + j];
        if (s > best) {
            best = s;
            for (int i = 0; i < m; ++i) start[i] = b[static_cast<size_t>(i) * m + j];
        }
    }
    auto normalise = [](std::vector<double>& x) {
        double s = 0;
        for (double v : x) s += v * v;
        s = std::sqrt(s);
        if (s > 0) for (double& v : x) v /= s;
        return s;
    };
    std::vector<double> x;
    auto run = [&](double shift) {
        x = start;
        if (normalise(x) == 0) return 0.0;
        std::vector<double> y(m);
        double lambda = 0;
        for (int it = 0; it < 1000; ++it) {
            for (int i = 0; i < m; ++i) {
                double s = shift * x[i];
                const double* bi = &b[static_cast<size_t>(i) * m];
                for (int j = 0; j < m; ++j) s += bi[j] * x[j];
                y[i] = s;
            }
            lambda = 0;
            for (int i = 0; i < m; ++i) lambda += x[i] * y[i];
            if (normalise(y) == 0) return 0.0;
            const double sgn = lambda < 0 ? -1.0 : 1.0;
            double diff = 0;
            for (int i = 0; i < m; ++i) diff = std::max(diff, std::fabs(y[i] - sgn * x[i]));
            x.swap(y);
            if (diff < 1e-9) break;
        }
        return lambda;
    };
    const double lambda = run(0);
    if (lambda < 0) run(-lambda);   // B - lambda I: eigenvalues >= 0, the largest is B's largest
    std::vector<int> order(m);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int p, int q) { return x[p] < x[q]; });
    return order;
}


using Members = std::vector<std::vector<std::pair<int, double>>>;

// the units' taxa and weights (summing to 1 per unit)
Members unit_members(const Subproblem& sp, const DummyPool& pool, int n) {
    const int R = static_cast<int>(sp.reals.size()), D = static_cast<int>(sp.dummies.size()), m = R + D;
    Members mem(m);
    std::vector<double> coeff(n, 0.0);
    for (int i = 0; i < R; ++i) mem[i] = {{sp.reals[i], 1.0}};
    for (int j = 0; j < D; ++j) {
        pool.coeffs(sp.dummies[j], 1.0, coeff);
        double tot = 0;
        for (int t : pool[sp.dummies[j]].flat) { mem[R + j].emplace_back(t, 1.0 / coeff[t]); tot += 1.0 / coeff[t]; }
        for (auto& [t, w] : mem[R + j]) w /= tot;
    }
    return mem;
}

// the unit matrix: the taxon entries of M (n x n) averaged with the units' weights
std::vector<double> unit_avg(const Members& mem, const std::vector<double>& M, int n) {
    const int m = static_cast<int>(mem.size());
    std::vector<double> T(static_cast<size_t>(m) * n, 0.0), U(static_cast<size_t>(m) * m, 0.0);
    for (int p = 0; p < m; ++p) {
        double* tp = &T[static_cast<size_t>(p) * n];
        for (const auto& [a, w] : mem[p]) {
            const double* row = &M[static_cast<size_t>(a) * n];
            for (int b = 0; b < n; ++b) tp[b] += w * row[b];
        }
    }
    for (int p = 0; p < m; ++p)
        for (int q = p + 1; q < m; ++q) {
            double s = 0;
            const double* tp = &T[static_cast<size_t>(p) * n];
            for (const auto& [b, w] : mem[q]) s += w * tp[b];
            U[static_cast<size_t>(p) * m + q] = U[static_cast<size_t>(q) * m + p] = s;
        }
    return U;
}

}  // namespace

int SimilarityStarts::parse(const std::string& list) {
    int s = 0;
    std::stringstream ss(list);
    std::string item;
    while (std::getline(ss, item, ',')) {
        if (item == "all") s |= kMatrixSources;
        else if (item == "nj-dist") s |= NJ_DIST;
        else if (item == "nj-quartet") s |= NJ_QUARTET;
        else if (item == "mds-dist") s |= MDS_DIST;
        else if (item == "mds-quartet") s |= MDS_QUARTET;
        else if (item == "gene") s |= GENE;
        else throw std::runtime_error("--sim-starts: unknown source '" + item + "' (nj-dist, nj-quartet, mds-dist, mds-quartet, all, gene)");
    }
    if (!s) throw std::runtime_error("--sim-starts: no source given");
    return s;
}

const char* SimilarityStarts::name(int bit) {
    switch (bit) {
        case NJ_DIST: return "nj-dist";
        case NJ_QUARTET: return "nj-quartet";
        case MDS_DIST: return "mds-dist";
        case MDS_QUARTET: return "mds-quartet";
        case GENE: return "gene";
        default: return "?";
    }
}

SimilarityStarts::SimilarityStarts(const Forest& f, int sources, double gene_max)
    : n_(f.n), sources_(sources), gene_max_(gene_max) {
    if (!(sources & kMatrixSources)) return;
    const int n = n_;
    const size_t nn = static_cast<size_t>(n) * n;
    std::vector<double> dsum(nn, 0.0), qsum(nn, 0.0), qden(nn, 0.0);
    std::vector<int> cnt(nn, 0);
    std::vector<int> size, depth, lo, hi, order, stack, kids;
    std::vector<double> P, S2;
    std::vector<int> ltaxon, ldepth;     // per leaf in DFS order
    std::vector<double> lP;
    for (int g = 0; g < f.k; ++g) {
        const int off = f.tree_off[g], m = f.tree_off[g + 1] - off, root = m - 1;   // local indices
        size.assign(m, 0);
        depth.assign(m, 0);
        S2.assign(m, 0.0);
        P.assign(m, 0.0);
        lo.assign(m, 0);
        hi.assign(m, 0);
        auto child = [&](int e) { return f.children[e] - off; };
        for (int v = 0; v < m; ++v) {           // children precede their parent
            const int gv = v + off;
            if (f.taxon[gv] >= 0) { size[v] = 1; continue; }
            for (int e = f.child_off[gv]; e < f.child_off[gv + 1]; ++e) {
                const int c = child(e);
                size[v] += size[c];
                S2[v] += c2(size[c]);
            }
        }
        for (int v = m - 1; v >= 0; --v) {      // parents first
            const int gv = v + off;
            for (int e = f.child_off[gv]; e < f.child_off[gv + 1]; ++e) {
                const int c = child(e);
                depth[c] = depth[v] + 1;
                P[c] = P[v] + S2[v] - c2(size[c]);   // the off-path subtrees at v when the path comes up from c
            }
        }
        // leaves in DFS order: a node's leaves are lo..hi
        ltaxon.clear();
        ldepth.clear();
        lP.clear();
        stack.assign(1, root);
        order.clear();
        while (!stack.empty()) {               // pre-order, children reversed, to number leaves
            const int v = stack.back();
            stack.pop_back();
            order.push_back(v);
            const int gv = v + off;
            for (int e = f.child_off[gv + 1] - 1; e >= f.child_off[gv]; --e) stack.push_back(child(e));
        }
        for (int v : order) {
            if (f.taxon[v + off] >= 0) {
                lo[v] = static_cast<int>(ltaxon.size());
                hi[v] = lo[v] + 1;
                ltaxon.push_back(f.taxon[v + off]);
                ldepth.push_back(depth[v]);
                lP.push_back(P[v]);
            }
        }
        for (auto it = order.rbegin(); it != order.rend(); ++it) {   // children before parents
            const int v = *it, gv = v + off;
            if (f.taxon[gv] >= 0) continue;
            lo[v] = static_cast<int>(ltaxon.size());
            hi[v] = 0;
            for (int e = f.child_off[gv]; e < f.child_off[gv + 1]; ++e) {
                const int c = child(e);
                lo[v] = std::min(lo[v], lo[c]);
                hi[v] = std::max(hi[v], hi[c]);
            }
        }
        const double N = size[root], den = c2(N - 2);
        for (int v = 0; v < m; ++v) {
            const int gv = v + off;
            if (f.taxon[gv] >= 0) continue;
            kids.clear();
            for (int e = f.child_off[gv]; e < f.child_off[gv + 1]; ++e) kids.push_back(child(e));
            const bool root2 = v == root && kids.size() == 2;
            const double top = v == root ? 0.0 : c2(N - size[v]);
            for (size_t x = 0; x < kids.size(); ++x)
                for (size_t y = x + 1; y < kids.size(); ++y) {
                    const int ca = kids[x], cb = kids[y];
                    const double at_v = S2[v] - c2(size[ca]) - c2(size[cb]) + top - P[ca] - P[cb];
                    const int dv = 2 * depth[v] + (root2 ? 1 : 0);
                    for (int i = lo[ca]; i < hi[ca]; ++i)
                        for (int j = lo[cb]; j < hi[cb]; ++j) {
                            int a = ltaxon[i], b = ltaxon[j];
                            if (a > b) std::swap(a, b);
                            const size_t ab = static_cast<size_t>(a) * n + b;
                            dsum[ab] += ldepth[i] + ldepth[j] - dv;
                            qsum[ab] += lP[i] + lP[j] + at_v;
                            qden[ab] += den;
                            ++cnt[ab];
                        }
                }
        }
    }
    // means; pairs in no gene tree together get the mean over the others
    double dmean = 0, qmean = 0;
    long pairs = 0;
    for (int a = 0; a < n; ++a)
        for (int b = a + 1; b < n; ++b) {
            const size_t ab = static_cast<size_t>(a) * n + b;
            if (!cnt[ab]) continue;
            dmean += dsum[ab] / cnt[ab];
            qmean += qden[ab] > 0 ? 1 - qsum[ab] / qden[ab] : 0;
            ++pairs;
        }
    if (pairs) { dmean /= pairs; qmean /= pairs; }
    dist_.assign(nn, 0.0);
    qdis_.assign(nn, 0.0);
    for (int a = 0; a < n; ++a)
        for (int b = a + 1; b < n; ++b) {
            const size_t ab = static_cast<size_t>(a) * n + b, ba = static_cast<size_t>(b) * n + a;
            const double dd = cnt[ab] ? dsum[ab] / cnt[ab] : dmean;
            const double qq = cnt[ab] && qden[ab] > 0 ? 1 - qsum[ab] / qden[ab] : qmean;
            dist_[ab] = dist_[ba] = dd;
            qdis_[ab] = qdis_[ba] = qq;
        }
}

void SimilarityStarts::candidates(const Subproblem& sp, const DummyPool& pool, const SubForest* sf,
                                  std::vector<int8_t>& sides, std::vector<int>& kinds) const {
    const int R = static_cast<int>(sp.reals.size()), D = static_cast<int>(sp.dummies.size()), m = R + D, n = n_;
    sides.clear();
    kinds.clear();
    if (m < 4) return;
    const auto mem = unit_members(sp, pool, n);
    auto unit_matrix = [&](const std::vector<double>& M) { return unit_avg(mem, M, n); };

    std::unordered_map<std::string, int> index;   // normalised bipartition -> candidate
    std::vector<int8_t> side(m);
    auto add = [&](int kind) {
        const int8_t f0 = side[0];
        std::string key(m, '0');
        for (int u = 0; u < m; ++u) { side[u] = static_cast<int8_t>(side[u] ^ f0); key[u] = static_cast<char>('0' + side[u]); }
        auto [it, fresh] = index.try_emplace(key, static_cast<int>(kinds.size()));
        if (!fresh) { kinds[it->second] |= kind; return; }
        sides.insert(sides.end(), side.begin(), side.end());
        kinds.push_back(kind);
    };
    const std::pair<int, const std::vector<double>*> mats[2] = {{NJ_DIST | MDS_DIST, &dist_}, {NJ_QUARTET | MDS_QUARTET, &qdis_}};
    for (const auto& [bits, M] : mats) {
        if (!(sources_ & bits)) continue;
        const std::vector<double> U = unit_matrix(*M);
        const int nj = bits & (NJ_DIST | NJ_QUARTET), mds = bits & (MDS_DIST | MDS_QUARTET);
        if (sources_ & nj) {
            for (const auto& c : nj_clusters(U, m)) {
                std::fill(side.begin(), side.end(), 0);
                for (int u : c) side[u] = 1;
                add(nj);
            }
        }
        if (sources_ & mds) {
            const std::vector<int> order = mds_order(U, m);
            for (int k = 2; k <= m - 2; ++k) {
                std::fill(side.begin(), side.end(), 0);
                for (int x = 0; x < k; ++x) side[order[x]] = 1;
                add(mds);
            }
        }
    }
    if ((sources_ & GENE) && sf) {
        std::vector<int8_t> gs;
        std::vector<int> gc;
        gene_splits(*sf, R, D, static_cast<size_t>(std::ceil(gene_max_ * m)), gs, gc);
        for (size_t q = 0; q < gc.size(); ++q) {
            std::copy(gs.begin() + static_cast<std::ptrdiff_t>(q * m), gs.begin() + static_cast<std::ptrdiff_t>((q + 1) * m),
                      side.begin());
            add(GENE);
        }
    }
}

bool SimilarityStarts::nj_longest(std::vector<double> d, int m, std::vector<int8_t>& side, double* length) {
    if (m < 4) return false;
    std::vector<std::vector<int>> members(m);
    for (int i = 0; i < m; ++i) members[i] = {i};
    std::vector<int> act(m);
    std::iota(act.begin(), act.end(), 0);
    std::vector<double> r(m, 0.0);
    for (int i = 0; i < m; ++i)
        for (int j = 0; j < m; ++j) r[i] += d[static_cast<size_t>(i) * m + j];
    double best = -std::numeric_limits<double>::infinity();
    std::vector<int> best_c;
    auto consider = [&](const std::vector<int>& c, double len) {   // the branch above cluster c
        const int s = static_cast<int>(c.size());
        if (s >= 2 && s <= m - 2 && len > best) { best = len; best_c = c; }
    };
    while (act.size() > 3) {
        const double a = static_cast<double>(act.size());
        int bi = -1, bj = -1;
        double bq = 0;
        for (size_t x = 0; x < act.size(); ++x)
            for (size_t y = x + 1; y < act.size(); ++y) {
                const int i = act[x], j = act[y];
                const double q = (a - 2) * d[static_cast<size_t>(i) * m + j] - r[i] - r[j];
                if (bi < 0 || q < bq) { bq = q; bi = i; bj = j; }
            }
        const double dij = d[static_cast<size_t>(bi) * m + bj];
        const double li = dij / 2 + (r[bi] - r[bj]) / (2 * (a - 2));   // from bi and bj to the new node
        consider(members[bi], li);
        consider(members[bj], dij - li);
        double ri = 0;
        for (int k : act) {
            if (k == bi || k == bj) continue;
            const double dik = d[static_cast<size_t>(bi) * m + k], djk = d[static_cast<size_t>(bj) * m + k];
            const double nd = (dik + djk - dij) / 2;
            r[k] += nd - dik - djk;
            ri += nd;
            d[static_cast<size_t>(bi) * m + k] = d[static_cast<size_t>(k) * m + bi] = nd;
        }
        r[bi] = ri;
        members[bi].insert(members[bi].end(), members[bj].begin(), members[bj].end());
        act.erase(std::find(act.begin(), act.end(), bj));
    }
    const int x = act[0], y = act[1], z = act[2];
    const double dxy = d[static_cast<size_t>(x) * m + y], dxz = d[static_cast<size_t>(x) * m + z], dyz = d[static_cast<size_t>(y) * m + z];
    consider(members[x], (dxy + dxz - dyz) / 2);
    consider(members[y], (dxy + dyz - dxz) / 2);
    consider(members[z], (dxz + dyz - dxy) / 2);
    if (best_c.empty()) return false;
    side.assign(m, 0);
    for (int u : best_c) side[u] = 1;
    if (side[0]) for (int8_t& v : side) v = static_cast<int8_t>(v ^ 1);
    if (length) *length = best;
    return true;
}

bool SimilarityStarts::single(const Subproblem& sp, const DummyPool& pool, std::vector<int8_t>& side) const {
    const int m = static_cast<int>(sp.reals.size() + sp.dummies.size());
    if (m < 4 || dist_.empty()) return false;
    return nj_longest(unit_avg(unit_members(sp, pool, n_), dist_, n_), m, side);
}

void SimilarityStarts::gene_splits(const SubForest& sf, int R, int D, size_t max, std::vector<int8_t>& sides,
                                   std::vector<int>& counts) {
    const int m = R + D;
    sides.clear();
    counts.clear();
    if (m < 4 || max == 0) return;
    // a bipartition is keyed by the sum of one side's random unit keys (the other side's: all minus that); the
    // smaller of the two identifies it
    std::vector<std::uint64_t> key(m);
    std::uint64_t all = 0;
    for (int u = 0; u < m; ++u) all += key[u] = mix(static_cast<std::uint64_t>(u));
    // One tree at a time, below each node: the sum of the real units' keys, their number, each dummy's weight, and
    // whether the reference unit is there: the real unit of lowest index in the tree, whose side takes the units
    // missing from the tree and the dummies with half of their weight on each side (to rounding), so that a branch
    // gives one bipartition from either end. A tree with no real unit of the subproblem gives no candidates.
    std::vector<std::uint64_t> h;
    std::vector<int> nr;
    std::vector<char> ref;
    std::vector<double> dw;
    bool has_ref = false;
    auto walk = [&](int g) {
        const int off = sf.tree_off[g], cnt = sf.tree_off[g + 1] - off;
        h.assign(cnt, 0);
        nr.assign(cnt, 0);
        ref.assign(cnt, 0);
        dw.assign(static_cast<size_t>(cnt) * D, 0.0);
        int r0 = R;
        for (int v = off; v < off + cnt; ++v) if (sf.leaf_real[v] >= 0) r0 = std::min(r0, sf.leaf_real[v]);
        has_ref = r0 < R;
        for (int v = 0; v < cnt; ++v) {            // children precede their parent
            const int gv = off + v;
            if (sf.leaf_real[gv] >= 0) { h[v] = key[sf.leaf_real[gv]]; nr[v] = 1; ref[v] = sf.leaf_real[gv] == r0; continue; }
            double* w = dw.data() + static_cast<size_t>(v) * D;
            if (sf.leaf_dummy[gv] >= 0) { w[sf.leaf_dummy[gv]] += sf.leaf_w[gv]; continue; }
            for (int e = sf.child_off[gv]; e < sf.child_off[gv + 1]; ++e) {
                const int c = sf.children[e] - off;
                h[v] += h[c];
                nr[v] += nr[c];
                ref[v] |= ref[c];
                const double* wc = dw.data() + static_cast<size_t>(c) * D;
                for (int j = 0; j < D; ++j) w[j] += wc[j];
            }
        }
        return cnt;
    };
    // The side of node v's branch away from the reference unit (below v unless the reference is below v), as a
    // dummy's membership: more than half of its weight in the tree there.
    auto dummy_away = [&](int v, int cnt, int j) {
        const double w = dw[static_cast<size_t>(v) * D + j], tot = dw[static_cast<size_t>(cnt - 1) * D + j];
        if (!(tot > 0)) return false;
        const double x = 2 * w - tot, eps = 1e-9 * tot;
        return ref[v] ? x < -eps : x > eps;
    };
    // that side's key and number of units
    auto away = [&](int v, int cnt, std::uint64_t& k) {
        int c = ref[v] ? nr[cnt - 1] - nr[v] : nr[v];
        k = ref[v] ? h[cnt - 1] - h[v] : h[v];
        for (int j = 0; j < D; ++j)
            if (dummy_away(v, cnt, j)) { ++c; k += key[R + j]; }
        return c;
    };
    struct Seen { int count, g, v; };
    std::unordered_map<std::uint64_t, int> index;   // bipartition key -> entry
    std::vector<Seen> seen;                         // in the order first seen
    std::vector<std::pair<std::uint64_t, int>> tk;
    for (int g = 0; g < sf.k; ++g) {
        const int cnt = walk(g);
        if (!has_ref) continue;
        tk.clear();
        for (int v = 0; v + 1 < cnt; ++v) {
            std::uint64_t k;
            const int c = away(v, cnt, k);
            if (c >= 2 && c <= m - 2) tk.emplace_back(std::min(k, all - k), v);
        }
        std::sort(tk.begin(), tk.end());           // once per tree (a chain, or the two sides of the root)
        for (size_t i = 0; i < tk.size(); ++i) {
            if (i && tk[i].first == tk[i - 1].first) continue;
            const auto [it, fresh] = index.try_emplace(tk[i].first, static_cast<int>(seen.size()));
            if (fresh) seen.push_back({1, g, tk[i].second});
            else ++seen[it->second].count;
        }
    }
    std::vector<int> order(seen.size());
    std::iota(order.begin(), order.end(), 0);
    const size_t take = std::min(max, order.size());
    std::partial_sort(order.begin(), order.begin() + static_cast<std::ptrdiff_t>(take), order.end(), [&](int a, int b) {
        return seen[a].count != seen[b].count ? seen[a].count > seen[b].count : a < b;
    });
    order.resize(take);
    // the sides, walking each tree that holds a chosen split once
    sides.assign(take * m, 0);
    counts.resize(take);
    std::vector<int> byg(take);
    std::iota(byg.begin(), byg.end(), 0);
    std::stable_sort(byg.begin(), byg.end(), [&](int a, int b) { return seen[order[a]].g < seen[order[b]].g; });
    std::vector<int> stack;
    std::vector<int8_t> below(R), present(R);
    int cur = -1, cnt = 0;
    for (int p : byg) {
        const Seen& s = seen[order[p]];
        const int off = sf.tree_off[s.g];
        if (s.g != cur) {
            cnt = walk(s.g);
            cur = s.g;
            std::fill(present.begin(), present.end(), 0);
            for (int v = off; v < off + cnt; ++v) if (sf.leaf_real[v] >= 0) present[sf.leaf_real[v]] = 1;
        }
        std::fill(below.begin(), below.end(), 0);
        stack.assign(1, s.v);
        while (!stack.empty()) {
            const int v = stack.back();
            stack.pop_back();
            const int gv = off + v;
            if (sf.leaf_real[gv] >= 0) below[sf.leaf_real[gv]] = 1;
            for (int e = sf.child_off[gv]; e < sf.child_off[gv + 1]; ++e) stack.push_back(sf.children[e] - off);
        }
        int8_t* out = &sides[static_cast<size_t>(p) * m];
        for (int i = 0; i < R; ++i) out[i] = ref[s.v] ? present[i] && !below[i] : below[i];
        for (int j = 0; j < D; ++j) out[R + j] = dummy_away(s.v, cnt, j);
        if (out[0])
            for (int u = 0; u < m; ++u) out[u] = static_cast<int8_t>(out[u] ^ 1);
        counts[p] = s.count;
    }
}

void score_sides(IScorer& scorer, int R, int D, const std::vector<int8_t>& sides, std::vector<double>& out) {
    const int m = R + D;
    out.clear();
    if (m == 0 || sides.empty()) return;
    const size_t count = sides.size() / static_cast<size_t>(m);
    const SubForest& sf = scorer.forest();
    const int max_real_moves = std::max(1, sf.k ? sf.nodes() / sf.k / 8 : 1);   // ~ cost of one rebuild
    ScoreBatch batch;
    for (size_t q = 0; q < count; ++q) {
        const int8_t* s = &sides[q * m];
        bool reset = q == 0;
        if (!reset) {
            const int8_t* p = s - m;
            int diff_r = 0;
            for (int j = 0; j < D && !reset; ++j) reset = s[R + j] != p[R + j];   // a dummy move costs a full pass anyway
            for (int i = 0; i < R && !reset; ++i) diff_r += s[i] != p[i];
            reset = reset || diff_r > max_real_moves;
            if (!reset)
                for (int i = 0; i < R; ++i) if (s[i] != p[i]) batch.moved.push_back(i);
        }
        batch.reset.push_back(reset);
        batch.off.push_back(static_cast<int>(batch.moved.size()));
    }
    batch.sides = sides;
    scorer.scores(batch, out);
}

}  // namespace wqfm
