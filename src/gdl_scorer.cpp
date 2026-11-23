#include "gdl_scorer.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include "thread_pool.hpp"

namespace wqfm {
namespace {

struct Key {
    uint64_t a = 0, b = 0;
    bool operator==(const Key& o) const { return a == o.a && b == o.b; }
    Key operator^(const Key& o) const { return {a ^ o.a, b ^ o.b}; }
};
struct KeyHash {
    size_t operator()(const Key& k) const { return static_cast<size_t>(k.a ^ (k.b * 0x9E3779B97F4A7C15ULL)); }
};

uint64_t splitmix(uint64_t& x) {
    uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

struct AnchorKey {
    int c0, c1, k;
    bool operator==(const AnchorKey& o) const { return c0 == o.c0 && c1 == o.c1 && k == o.k; }
};
struct AnchorHash {
    size_t operator()(const AnchorKey& a) const {
        uint64_t h = static_cast<uint32_t>(a.c0);
        h = h * 0x9E3779B97F4A7C15ULL ^ static_cast<uint32_t>(a.c1);
        h = h * 0x9E3779B97F4A7C15ULL ^ static_cast<uint32_t>(a.k);
        return static_cast<size_t>(h ^ (h >> 29));
    }
};

// per side p of an anchor: the sums its sat and vio are polynomials of (c0, c1: child parts, 2: parent side)
struct Sums {
    double T[3][2];     // weight of the units on side p in the part (a real unit 1, a dummy its locus-aware weight)
    double R[2][2];     // real units on side p in c0, c1 (a real taxon paired with itself is excluded)
    double Q[2][2];     // sum over dummies on side p of weight^2 in c0, c1 (pairs within a dummy are excluded)
    double P0K[2], P1K[2], P01[2];   // sums of products of a dummy's weights in two parts
};

// NumSatSQBin2's pair weights per side p: pairsFromBranch F0, F1, pairsWithParent W0, W1, pairsLR L
struct Pairs { double F0[2], F1[2], W0[2], W1[2], L[2]; };

inline Pairs pairs(const Sums& s) {
    Pairs x;
    for (int p = 0; p < 2; ++p) {
        x.F0[p] = (s.T[0][p] * s.T[0][p] - s.R[0][p] - s.Q[0][p]) / 2;
        x.F1[p] = (s.T[1][p] * s.T[1][p] - s.R[1][p] - s.Q[1][p]) / 2;
        x.W0[p] = s.T[0][p] * s.T[2][p] - s.P0K[p];
        x.W1[p] = s.T[1][p] * s.T[2][p] - s.P1K[p];
        x.L[p] = s.T[0][p] * s.T[1][p] - s.P01[p];
    }
    return x;
}

// sat and vio of one anchor (multiplicity 1)
inline void sat_vio(const Pairs& x, double& sat, double& vio) {
    sat = x.F0[0] * x.F1[1] + x.F0[1] * x.F1[0] + x.F0[0] * x.W1[1] + x.F0[1] * x.W1[0] + x.F1[0] * x.W0[1] + x.F1[1] * x.W0[0];
    vio = x.L[0] * x.L[1] + x.L[0] * (x.W0[1] + x.W1[1]) + x.L[1] * (x.W0[0] + x.W1[0]);
}

// ... by class type (GdlData::wt): 0 a pair on both child sides, 1 the pair in c0, 2 the pair in c1. A violated
// quartet pairs a c0-c1 pair (L) with a c0-c1 pair (type 0), a c0-k pair (type 1) or a c1-k pair (type 2).
inline void sat_vio3(const Pairs& x, double sat[3], double vio[3]) {
    sat[0] = x.F0[0] * x.F1[1] + x.F0[1] * x.F1[0];
    sat[1] = x.F0[0] * x.W1[1] + x.F0[1] * x.W1[0];
    sat[2] = x.F1[0] * x.W0[1] + x.F1[1] * x.W0[0];
    vio[0] = x.L[0] * x.L[1];
    vio[1] = x.L[0] * x.W0[1] + x.L[1] * x.W0[0];
    vio[2] = x.L[0] * x.W1[1] + x.L[1] * x.W1[0];
}

// ks sat - kv vio with the type weights w, and its change to (sat2, vio2)
inline double typed(const double* w, const double* sat, const double* vio, double ks, double kv) {
    return w[0] * (ks * sat[0] - kv * vio[0]) + w[1] * (ks * sat[1] - kv * vio[1]) + w[2] * (ks * sat[2] - kv * vio[2]);
}
inline double typed_delta(const double* w, const double* sat, const double* vio, const double* sat2, const double* vio2,
                          double ks, double kv) {
    return w[0] * (ks * (sat2[0] - sat[0]) - kv * (vio2[0] - vio[0])) + w[1] * (ks * (sat2[1] - sat[1]) - kv * (vio2[1] - vio[1])) +
           w[2] * (ks * (sat2[2] - sat[2]) - kv * (vio2[2] - vio[2]));
}

// The pair weights after moving one real unit of part q (0, 1: child parts; 2: parent side) from side p to the
// other (NumSatSQBin2.transferRealTaxon)
inline Pairs move_real(Pairs x, const Sums& s, int q, int p) {
    const int o = 1 - p;
    if (q == 2) {
        x.W0[p] -= s.T[0][p]; x.W0[o] += s.T[0][o];
        x.W1[p] -= s.T[1][p]; x.W1[o] += s.T[1][o];
    } else if (q == 0) {
        x.F0[p] -= s.T[0][p] - 1; x.F0[o] += s.T[0][o];
        x.W0[p] -= s.T[2][p]; x.W0[o] += s.T[2][o];
        x.L[p] -= s.T[1][p]; x.L[o] += s.T[1][o];
    } else {
        x.F1[p] -= s.T[1][p] - 1; x.F1[o] += s.T[1][o];
        x.W1[p] -= s.T[2][p]; x.W1[o] += s.T[2][o];
        x.L[p] -= s.T[0][p]; x.L[o] += s.T[0][o];
    }
    return x;
}

// ... and after moving a dummy with weights w (in c0, c1, k) from side p to the other (transferDummyTaxon)
inline Pairs move_dummy(Pairs x, const Sums& s, const double* w, int p) {
    const int o = 1 - p;
    x.F0[p] -= w[0] * (s.T[0][p] - w[0]); x.F0[o] += w[0] * s.T[0][o];
    x.F1[p] -= w[1] * (s.T[1][p] - w[1]); x.F1[o] += w[1] * s.T[1][o];
    x.W0[p] -= w[0] * (s.T[2][p] - w[2]) + w[2] * (s.T[0][p] - w[0]); x.W0[o] += w[0] * s.T[2][o] + w[2] * s.T[0][o];
    x.W1[p] -= w[1] * (s.T[2][p] - w[2]) + w[2] * (s.T[1][p] - w[1]); x.W1[o] += w[1] * s.T[2][o] + w[2] * s.T[1][o];
    x.L[p] -= w[0] * (s.T[1][p] - w[1]) + w[1] * (s.T[0][p] - w[0]); x.L[o] += w[0] * s.T[1][o] + w[1] * s.T[0][o];
    return x;
}

}  // namespace

GdlData build_gdl_data(const std::vector<FamilyTree>& trees, const std::vector<std::vector<char>>& spec, int n,
                       bool support_weights) {
    GdlData d;
    d.n = n;
    d.k = static_cast<int>(trees.size());
    std::vector<Key> ckey(n);
    uint64_t seed = 0x6d6c;
    std::unordered_map<Key, int, KeyHash> comp_of;
    comp_of.reserve(static_cast<size_t>(n) * 4);
    for (int s = 0; s < n; ++s) {
        ckey[s] = {splitmix(seed), splitmix(seed)};
        comp_of.emplace(ckey[s], s);
        d.comp_size.push_back(1);
    }
    std::vector<std::vector<int>> kids;   // children of components n.. while building
    auto intern = [&](const Key& key, const std::vector<int>& children, int size) {
        auto [it, inserted] = comp_of.try_emplace(key, static_cast<int>(ckey.size()));
        if (inserted) {
            ckey.push_back(key);
            d.comp_size.push_back(size);
            kids.push_back(children);
        }
        return it->second;
    };
    std::unordered_map<AnchorKey, int, AnchorHash> anchor_of;
    const int W = (n + 63) / 64;
    std::vector<uint64_t> bits, cover;
    std::vector<int> comp, kpart, pieces, stack, order;
    std::vector<int> children_buf;
    for (size_t g = 0; g < trees.size(); ++g) {
        const FamilyTree& t = trees[g];
        const std::vector<char>& sp = spec[g];
        const int m = static_cast<int>(t.parent.size());
        bits.assign(static_cast<size_t>(m) * W, 0);
        comp.assign(m, -1);
        kpart.assign(m, -1);
        order = t.postorder();
        auto B = [&](int v) { return bits.data() + static_cast<size_t>(v) * W; };
        for (int v : order) {
            uint64_t* bv = B(v);
            if (t.leaf(v)) {
                bv[t.species[v] >> 6] |= uint64_t{1} << (t.species[v] & 63);
                comp[v] = t.species[v];
                continue;
            }
            if (t.children[v].size() != 2) throw std::runtime_error("GDL: gene-family trees must be binary");
            const int a = t.children[v][0], b = t.children[v][1];
            const uint64_t *ba = B(a), *bb = B(b);
            for (int i = 0; i < W; ++i) bv[i] = ba[i] | bb[i];
            if (sp[v]) {                                   // speciation: disjoint children
                ++d.speciation_nodes;
                children_buf = {comp[a], comp[b]};
                comp[v] = intern(ckey[comp[a]] ^ ckey[comp[b]], children_buf, d.comp_size[comp[a]] + d.comp_size[comp[b]]);
                continue;
            }
            ++d.duplication_nodes;
            // duplication: species(a) plus pieces partitioning species(b) \ species(a): subtrees of b whose
            // species avoid everything covered so far (b may hold several copies of a species itself)
            pieces.clear();
            cover.assign(ba, ba + W);
            stack.assign(1, b);
            while (!stack.empty()) {
                const int w = stack.back();
                stack.pop_back();
                const uint64_t* bw = B(w);
                bool meets = false, inside = true;
                for (int i = 0; i < W; ++i) {
                    meets |= (bw[i] & cover[i]) != 0;
                    inside &= (bw[i] & ~cover[i]) == 0;
                }
                if (inside) continue;
                if (!meets) {
                    pieces.push_back(w);
                    for (int i = 0; i < W; ++i) cover[i] |= bw[i];
                } else {
                    for (auto c = t.children[w].rbegin(); c != t.children[w].rend(); ++c) stack.push_back(*c);
                }
            }
            if (pieces.empty()) {
                comp[v] = comp[a];
                continue;
            }
            Key key = ckey[comp[a]];
            int size = d.comp_size[comp[a]];
            children_buf.assign(1, comp[a]);
            for (int w : pieces) {
                key = key ^ ckey[comp[w]];
                size += d.comp_size[comp[w]];
                children_buf.push_back(comp[w]);
            }
            comp[v] = intern(key, children_buf, size);
        }
        // parent-side components, top down: a speciation node's child gets k(v) plus its sibling's species
        for (auto it = order.rbegin(); it != order.rend(); ++it) {
            const int v = *it;
            if (t.leaf(v)) continue;
            const int a = t.children[v][0], b = t.children[v][1];
            if (!sp[v]) {
                kpart[a] = kpart[b] = kpart[v];
                continue;
            }
            const int k = kpart[v];
            auto with = [&](int sib) {
                if (k < 0) return comp[sib];
                children_buf = {k, comp[sib]};
                return intern(ckey[k] ^ ckey[comp[sib]], children_buf, d.comp_size[k] + d.comp_size[comp[sib]]);
            };
            kpart[a] = with(b);
            kpart[b] = with(a);
            const AnchorKey ak{std::min(comp[a], comp[b]), std::max(comp[a], comp[b]), k};
            auto [ai, inserted] = anchor_of.try_emplace(ak, d.anchors());
            if (inserted) {
                d.a0.push_back(ak.c0);
                d.a1.push_back(ak.c1);
                d.ak.push_back(ak.k);
                d.mult.push_back(0);
                if (support_weights) d.wt.insert(d.wt.end(), 3, 0.0);
            }
            d.mult[ai->second] += 1;
            if (support_weights) {
                auto sup = [&](int x) { const double s = t.support[x]; return std::isnan(s) ? 0.0 : std::min(1.0, std::max(0.0, s)); };
                double sa, sb, both;
                if (v == t.root) {                         // the root's two branches are one branch
                    const double s = same_branch_support(t.support[a], t.support[b]);
                    sa = sb = both = std::isnan(s) ? 0.0 : std::min(1.0, std::max(0.0, s));
                } else {
                    sa = sup(a);
                    sb = sup(b);
                    both = 1.0 - (1.0 - sa) * (1.0 - sb);
                }
                double* w = d.wt.data() + static_cast<size_t>(ai->second) * 3;
                w[0] += both;
                w[1] += comp[a] <= comp[b] ? sa : sb;     // c0 is the child with the smaller component id
                w[2] += comp[a] <= comp[b] ? sb : sa;
            }
        }
    }
    for (const auto& ch : kids) {
        d.comp_child.insert(d.comp_child.end(), ch.begin(), ch.end());
        d.comp_off.push_back(static_cast<int>(d.comp_child.size()));
    }
    return d;
}

GdlScorer::GdlScorer(const GdlData& d) : d_(d) {}

void GdlScorer::set_dummy_gamma(double gamma) {
    if (gamma != 0) throw std::runtime_error("GDL mode: --dummy-gamma is not supported");
}

void GdlScorer::setup_child(const Subproblem& child, const IScorer& parent, int) {
    const auto* p = dynamic_cast<const GdlScorer*>(&parent);
    if (!p || !p->pool_) throw std::logic_error("GdlScorer::setup_child: parent is not a set-up GdlScorer");
    tp_ = tp_ ? tp_ : p->tp_;
    setup_from(child, *p->pool_, &p->an_);
}

void GdlScorer::setup(const Subproblem& sp, const DummyPool& pool) { setup_from(sp, pool, nullptr); }

namespace {

// per-thread scratch indexed by component id, reset lazily by a generation stamp
struct CompScratch {
    std::vector<unsigned> stamp;
    std::vector<int> idx;
    unsigned gen = 0;
    void begin(int C) {
        if (static_cast<int>(stamp.size()) < C) {
            stamp.assign(C, 0);
            idx.assign(C, -1);
            gen = 0;
        }
        if (++gen == 0) {                  // wrapped: clear
            std::fill(stamp.begin(), stamp.end(), 0);
            gen = 1;
        }
    }
    bool has(int c) const { return stamp[c] == gen; }
    int& at(int c) { return idx[c]; }
    void put(int c, int v) { stamp[c] = gen; idx[c] = v; }
};

}  // namespace

void GdlScorer::setup_from(const Subproblem& sp, const DummyPool& pool, const std::vector<int>* candidates) {
    pool_ = &pool;
    const int n = d_.n, C = d_.components(), Dm = static_cast<int>(sp.dummies.size());
    reals_ = sp.reals;
    std::vector<int> real_of(n, -1);
    for (size_t i = 0; i < reals_.size(); ++i) real_of[reals_[i]] = static_cast<int>(i);
    pr_.assign(reals_.size(), 0);
    pd_.assign(Dm, 0);

    // nesting nodes: every dummy inside the subproblem's dummies, with its parent and top-level dummy; each
    // species of a dummy is a direct real of exactly one nesting node
    std::vector<int> nest_of(n, -1), nest_parent, nest_top;
    {
        struct Item { int id, parent, top; };
        std::vector<Item> st;
        for (int j = Dm - 1; j >= 0; --j) st.push_back({sp.dummies[j], -1, j});
        while (!st.empty()) {
            const Item it = st.back();
            st.pop_back();
            const int x = static_cast<int>(nest_parent.size());
            nest_parent.push_back(it.parent);
            nest_top.push_back(it.top);
            const Dummy& dm = pool[it.id];
            for (int r : dm.reals) nest_of[r] = x;
            for (auto s = dm.subs.rbegin(); s != dm.subs.rend(); ++s) st.push_back({*s, x, it.top});
        }
    }
    const int NN = static_cast<int>(nest_parent.size());
    const int A = candidates ? static_cast<int>(candidates->size()) : d_.anchors();
    auto cand = [&](int i) { return candidates ? (*candidates)[i] : i; };

    // 1. the components below the candidate anchors, in increasing id order (children first)
    thread_local CompScratch scratch;          // one per thread that sets up a subproblem
    CompScratch& cs = scratch;                 // the parallel loop below must read this thread's copy
    cs.begin(C);
    std::vector<int> comps, stack;
    for (int i = 0; i < A; ++i) {
        const int u = cand(i);
        for (int c : {d_.a0[u], d_.a1[u], d_.ak[u]}) {
            if (c < 0 || cs.has(c)) continue;
            cs.put(c, 0);
            stack.assign(1, c);
            while (!stack.empty()) {
                const int x = stack.back();
                stack.pop_back();
                comps.push_back(x);
                if (x < n) continue;
                const int* ch = d_.children(x);
                for (int e = 0, ne = d_.nchildren(x); e < ne; ++e)
                    if (!cs.has(ch[e])) { cs.put(ch[e], 0); stack.push_back(ch[e]); }
            }
        }
    }
    std::sort(comps.begin(), comps.end());
    const int M = static_cast<int>(comps.size());
    for (int i = 0; i < M; ++i) cs.at(comps[i]) = i;

    // 2. per such component: its real units, and how many direct reals of each nesting node it holds (sparse,
    //    by nesting node): summed from its children, whose species partition its own
    std::vector<int> rtot(M, 0), voff(M + 1, 0);
    std::vector<std::pair<int, int>> vent;
    {
        std::vector<int> dense(NN, 0), touched;
        for (int i = 0; i < M; ++i) {
            const int c = comps[i];
            if (c < n) {
                if (real_of[c] >= 0) rtot[i] = 1;
                else if (nest_of[c] >= 0) vent.push_back({nest_of[c], 1});
                else throw std::logic_error("GdlScorer: species in neither a real unit nor a dummy");
                voff[i + 1] = static_cast<int>(vent.size());
                continue;
            }
            const int* ch = d_.children(c);
            int r = 0;
            for (int e = 0, ne = d_.nchildren(c); e < ne; ++e) {
                const int k = cs.at(ch[e]);
                r += rtot[k];
                for (int x = voff[k]; x < voff[k + 1]; ++x) {
                    if (dense[vent[x].first] == 0) touched.push_back(vent[x].first);
                    dense[vent[x].first] += vent[x].second;
                }
            }
            rtot[i] = r;
            std::sort(touched.begin(), touched.end());
            for (int v : touched) {
                vent.push_back({v, dense[v]});
                dense[v] = 0;
            }
            touched.clear();
            voff[i + 1] = static_cast<int>(vent.size());
        }
    }

    // 3. which candidates hold a quartet of four distinct units, and the dummies' locus-aware weights there
    const int chunks = std::max(1, std::min(64, A / 2048 + 1));
    std::vector<std::vector<int>> c_an(chunks), c_woff(chunks);
    std::vector<std::vector<Weights>> c_wts(chunks);
    std::vector<double> c_scale(chunks, 0.0);
    auto work = [&](int c, int) {
        const int lo = static_cast<int>(static_cast<long>(A) * c / chunks), hi = static_cast<int>(static_cast<long>(A) * (c + 1) / chunks);
        std::vector<int>& an = c_an[c];
        std::vector<int>& woff = c_woff[c];
        std::vector<Weights>& wts = c_wts[c];
        std::vector<double> cnt(static_cast<size_t>(NN) * 3, 0.0), wsum(static_cast<size_t>(std::max(Dm, 1)) * 3, 0.0);
        std::vector<int> direct(NN, 0), kidp(NN, 0), touched, marked, tops, st;
        std::vector<char> present(NN, 0), topseen(std::max(Dm, 1), 0), wdone(NN, 0);
        std::vector<double> W(NN, 0.0);
        for (int i = lo; i < hi; ++i) {
            const int u = cand(i);
            const int parts[3] = {d_.a0[u], d_.a1[u], d_.ak[u]};
            int reals_in = 0;
            for (int q = 0; q < 3; ++q) {
                if (parts[q] < 0) continue;
                const int k = cs.at(parts[q]);
                reals_in += rtot[k];
                for (int x = voff[k]; x < voff[k + 1]; ++x) {
                    const int v = vent[x].first;
                    if (direct[v] == 0) touched.push_back(v);
                    direct[v] += vent[x].second;
                    cnt[static_cast<size_t>(v) * 3 + q] += vent[x].second;
                }
            }
            // presence up the nesting forest; sz = present direct reals + present child dummies
            for (int v : touched)
                for (int x = v; x >= 0 && !present[x]; x = nest_parent[x]) {
                    present[x] = 1;
                    marked.push_back(x);
                    if (nest_parent[x] >= 0) ++kidp[nest_parent[x]];
                }
            for (int x : marked) {
                const int t = nest_top[x];
                if (!topseen[t]) { topseen[t] = 1; tops.push_back(t); }
            }
            const int units = reals_in + static_cast<int>(tops.size());
            const double* aw = d_.wt.empty() ? nullptr : d_.wt.data() + static_cast<size_t>(u) * 3;
            if (units >= 4 && (!aw || aw[0] > 0 || aw[1] > 0 || aw[2] > 0)) {
                // weight of a present direct real of v: 1 / (product of sz from its top dummy down to v)
                auto weight = [&](int v) {
                    int x = v;
                    st.clear();
                    while (x >= 0 && !wdone[x]) { st.push_back(x); x = nest_parent[x]; }
                    double w = x >= 0 ? W[x] : 1.0;
                    for (auto it = st.rbegin(); it != st.rend(); ++it) {
                        w /= static_cast<double>(direct[*it] + kidp[*it]);
                        W[*it] = w;
                        wdone[*it] = 1;
                    }
                    return W[v];
                };
                for (int v : touched) {
                    const double w = weight(v);
                    const int t = nest_top[v];
                    for (int q = 0; q < 3; ++q) wsum[static_cast<size_t>(t) * 3 + q] += cnt[static_cast<size_t>(v) * 3 + q] * w;
                }
                an.push_back(u);
                woff.push_back(static_cast<int>(wts.size()));
                std::sort(tops.begin(), tops.end());
                for (int t : tops)
                    wts.push_back({t, {wsum[static_cast<size_t>(t) * 3], wsum[static_cast<size_t>(t) * 3 + 1], wsum[static_cast<size_t>(t) * 3 + 2]}});
                const double tu = units;
                c_scale[c] += (aw ? std::max({aw[0], aw[1], aw[2]}) : d_.mult[u]) * tu * tu * tu * tu / 24;
            }
            for (int v : touched) {
                direct[v] = 0;
                for (int q = 0; q < 3; ++q) cnt[static_cast<size_t>(v) * 3 + q] = 0;
            }
            for (int x : marked) { present[x] = 0; kidp[x] = 0; wdone[x] = 0; }
            for (int t : tops) {
                topseen[t] = 0;
                for (int q = 0; q < 3; ++q) wsum[static_cast<size_t>(t) * 3 + q] = 0;
            }
            touched.clear();
            marked.clear();
            tops.clear();
        }
    };
    if (tp_ && chunks > 1) tp_->parallel_for(chunks, work);
    else for (int c = 0; c < chunks; ++c) work(c, 0);
    an_.clear();
    woff_.clear();
    wts_.clear();
    scale_ = 0;
    for (int c = 0; c < chunks; ++c) {
        const int base = static_cast<int>(wts_.size());
        an_.insert(an_.end(), c_an[c].begin(), c_an[c].end());
        for (int o : c_woff[c]) woff_.push_back(base + o);
        wts_.insert(wts_.end(), c_wts[c].begin(), c_wts[c].end());
        scale_ += c_scale[c];
    }
    woff_.push_back(static_cast<int>(wts_.size()));
    scale_ = std::max(scale_, 1.0);

    // 4. the local DAG: components with real units below the active anchors, with their children that hold real
    //    units (the one path from a component to each of its species is kept)
    std::vector<int> lcomp;                  // indices into comps
    std::vector<int> lof(M, -1);
    for (int u : an_)
        for (int c : {d_.a0[u], d_.a1[u], d_.ak[u]}) {
            if (c < 0) continue;
            const int k = cs.at(c);
            if (rtot[k] == 0 || lof[k] >= 0) continue;
            lof[k] = 0;
            stack.assign(1, k);
            while (!stack.empty()) {
                const int x = stack.back();
                stack.pop_back();
                lcomp.push_back(x);
                const int cx = comps[x];
                if (cx < n) continue;
                const int* ch = d_.children(cx);
                for (int e = 0, ne = d_.nchildren(cx); e < ne; ++e) {
                    const int y = cs.at(ch[e]);
                    if (rtot[y] > 0 && lof[y] < 0) { lof[y] = 0; stack.push_back(y); }
                }
            }
        }
    std::sort(lcomp.begin(), lcomp.end());       // comps is sorted by id, so this is increasing id order
    L_ = static_cast<int>(lcomp.size());
    for (int i = 0; i < L_; ++i) lof[lcomp[i]] = i;
    lcoff_.assign(1, 0);
    lch_.clear();
    for (int i = 0; i < L_; ++i) {
        const int cx = comps[lcomp[i]];
        if (cx >= n) {
            const int* ch = d_.children(cx);
            for (int e = 0, ne = d_.nchildren(cx); e < ne; ++e) {
                const int y = cs.at(ch[e]);
                if (rtot[y] > 0) lch_.push_back(lof[y]);
            }
        }
        lcoff_.push_back(static_cast<int>(lch_.size()));
    }
    lp_.resize(an_.size() * 3);
    for (size_t a = 0; a < an_.size(); ++a) {
        const int u = an_[a];
        const int parts[3] = {d_.a0[u], d_.a1[u], d_.ak[u]};
        for (int q = 0; q < 3; ++q) {
            const int k = parts[q] < 0 ? -1 : cs.at(parts[q]);
            lp_[a * 3 + q] = k < 0 || rtot[k] == 0 ? -1 : lof[k];
        }
    }
    rleaf_.assign(reals_.size(), -1);
    for (size_t i = 0; i < reals_.size(); ++i)
        if (cs.has(reals_[i])) rleaf_[i] = lof[cs.at(reals_[i])];
}

int GdlScorer::distinct_anchors() const {
    // local components identified by the set of real units they hold (an XOR hash of random keys)
    std::vector<uint64_t> h(L_, 0);
    uint64_t seed = 99;
    std::vector<uint64_t> key(reals_.size());
    for (auto& x : key) x = splitmix(seed);
    for (size_t i = 0; i < reals_.size(); ++i) if (rleaf_[i] >= 0) h[rleaf_[i]] = key[i];
    for (int c = 0; c < L_; ++c)
        for (int e = lcoff_[c]; e < lcoff_[c + 1]; ++e) h[c] ^= h[lch_[e]];
    std::unordered_map<std::string, int> seen;
    for (size_t a = 0; a < an_.size(); ++a) {
        std::string k;
        for (int q = 0; q < 3; ++q) {
            const uint64_t x = lp_[a * 3 + q] < 0 ? 0 : h[lp_[a * 3 + q]];
            k.append(reinterpret_cast<const char*>(&x), sizeof x);
        }
        for (int e = woff_[a]; e < woff_[a + 1]; ++e) k.append(reinterpret_cast<const char*>(&wts_[e]), sizeof(Weights));
        seen.emplace(std::move(k), 0);
    }
    return static_cast<int>(seen.size());
}

void GdlScorer::set_partition(const std::vector<int8_t>& part_r, const std::vector<int8_t>& part_d) {
    pr_ = part_r;
    pd_ = part_d;
}

double GdlScorer::score() { return sweep(false, nullptr, nullptr); }

double GdlScorer::gains(std::vector<double>& real_gain, std::vector<double>& dummy_gain) {
    return sweep(true, &real_gain, &dummy_gain);
}

void GdlScorer::scores(const ScoreBatch& batch, std::vector<double>& out) {
    const int Q = batch.size(), R = reals(), W = R + dummies();
    out.assign(Q, 0.0);
    for (int q = 0; q < Q; ++q) {
        const int8_t* s = batch.sides.data() + static_cast<size_t>(q) * W;
        pr_.assign(s, s + R);
        pd_.assign(s + R, s + W);
        out[q] = sweep(false, nullptr, nullptr);
    }
}

double GdlScorer::sweep(bool want_gains, std::vector<double>* gr, std::vector<double>* gd) {
    const int Dm = dummies(), A = static_cast<int>(an_.size());
    // real units per local component and side, bottom up (children first)
    rc_.assign(static_cast<size_t>(L_) * 2, 0);
    for (size_t i = 0; i < reals_.size(); ++i)
        if (rleaf_[i] >= 0) rc_[static_cast<size_t>(rleaf_[i]) * 2 + pr_[i]] = 1;
    for (int c = 0; c < L_; ++c) {
        if (lcoff_[c] == lcoff_[c + 1]) continue;
        int x0 = 0, x1 = 0;
        for (int e = lcoff_[c]; e < lcoff_[c + 1]; ++e) {
            x0 += rc_[static_cast<size_t>(lch_[e]) * 2];
            x1 += rc_[static_cast<size_t>(lch_[e]) * 2 + 1];
        }
        rc_[static_cast<size_t>(c) * 2] = x0;
        rc_[static_cast<size_t>(c) * 2 + 1] = x1;
    }
    if (want_gains) delta_.assign(static_cast<size_t>(A) * 6, 0.0);
    const int chunks = std::max(1, std::min(64, A / 1024 + 1));
    std::vector<double> c_score(chunks, 0.0);
    std::vector<double> c_dg(want_gains ? static_cast<size_t>(chunks) * Dm : 0, 0.0);
    const double ks = 2 - kappa_, kv = kappa_;
    const bool weighted = !d_.wt.empty();
    auto work = [&](int c, int) {
        const int lo = static_cast<int>(static_cast<long>(A) * c / chunks), hi = static_cast<int>(static_cast<long>(A) * (c + 1) / chunks);
        double acc = 0;
        double* dg = want_gains ? c_dg.data() + static_cast<size_t>(c) * Dm : nullptr;
        for (int a = lo; a < hi; ++a) {
            const int u = an_[a];
            const int* lp = lp_.data() + static_cast<size_t>(a) * 3;
            Sums s{};
            for (int q = 0; q < 3; ++q) {
                if (lp[q] < 0) continue;
                for (int p = 0; p < 2; ++p) s.T[q][p] = rc_[static_cast<size_t>(lp[q]) * 2 + p];
            }
            for (int q = 0; q < 2; ++q)
                for (int p = 0; p < 2; ++p) s.R[q][p] = s.T[q][p];
            for (int e = woff_[a]; e < woff_[a + 1]; ++e) {
                const Weights& x = wts_[e];
                const int p = pd_[x.j];
                s.T[0][p] += x.w[0];
                s.T[1][p] += x.w[1];
                s.T[2][p] += x.w[2];
                s.Q[0][p] += x.w[0] * x.w[0];
                s.Q[1][p] += x.w[1] * x.w[1];
                s.P0K[p] += x.w[0] * x.w[2];
                s.P1K[p] += x.w[1] * x.w[2];
                s.P01[p] += x.w[0] * x.w[1];
            }
            const Pairs base = pairs(s);
            if (weighted) {                                // the same, with the class-type weights
                const double* w = d_.wt.data() + static_cast<size_t>(u) * 3;
                double sat[3], vio[3], s2[3], v2[3];
                sat_vio3(base, sat, vio);
                acc += typed(w, sat, vio, ks, kv);
                if (!want_gains) continue;
                double* del = delta_.data() + static_cast<size_t>(a) * 6;
                for (int q = 0; q < 3; ++q) {
                    if (lp[q] < 0) continue;
                    for (int p = 0; p < 2; ++p) {
                        if (rc_[static_cast<size_t>(lp[q]) * 2 + p] == 0) continue;
                        sat_vio3(move_real(base, s, q, p), s2, v2);
                        del[q * 2 + p] = typed_delta(w, sat, vio, s2, v2, ks, kv);
                    }
                }
                for (int e = woff_[a]; e < woff_[a + 1]; ++e) {
                    const Weights& x = wts_[e];
                    sat_vio3(move_dummy(base, s, x.w, pd_[x.j]), s2, v2);
                    dg[x.j] += typed_delta(w, sat, vio, s2, v2, ks, kv);
                }
                continue;
            }
            double sat, vio;
            sat_vio(base, sat, vio);
            const double f = d_.mult[u];
            acc += f * (ks * sat - kv * vio);
            if (!want_gains) continue;
            double* del = delta_.data() + static_cast<size_t>(a) * 6;
            for (int q = 0; q < 3; ++q) {
                if (lp[q] < 0) continue;
                for (int p = 0; p < 2; ++p) {
                    if (rc_[static_cast<size_t>(lp[q]) * 2 + p] == 0) continue;
                    double s2, v2;
                    sat_vio(move_real(base, s, q, p), s2, v2);
                    del[q * 2 + p] = f * (ks * (s2 - sat) - kv * (v2 - vio));
                }
            }
            for (int e = woff_[a]; e < woff_[a + 1]; ++e) {
                const Weights& x = wts_[e];
                double s2, v2;
                sat_vio(move_dummy(base, s, x.w, pd_[x.j]), s2, v2);
                dg[x.j] += f * (ks * (s2 - sat) - kv * (v2 - vio));
            }
        }
        c_score[c] = acc;
    };
    if (tp_ && chunks > 1) tp_->parallel_for(chunks, work);
    else for (int c = 0; c < chunks; ++c) work(c, 0);
    double total = 0;
    for (int c = 0; c < chunks; ++c) total += c_score[c];
    if (!want_gains) return total;

    // real-taxon gains: each part's delta applies to every real taxon in it, so push the deltas down the local
    // DAG to the single species (one path from a component to each of its species)
    acc_.assign(static_cast<size_t>(L_) * 2, 0.0);
    for (int a = 0; a < A; ++a) {
        const int* lp = lp_.data() + static_cast<size_t>(a) * 3;
        const double* del = delta_.data() + static_cast<size_t>(a) * 6;
        for (int q = 0; q < 3; ++q) {
            if (lp[q] < 0) continue;
            acc_[static_cast<size_t>(lp[q]) * 2] += del[q * 2];
            acc_[static_cast<size_t>(lp[q]) * 2 + 1] += del[q * 2 + 1];
        }
    }
    for (int c = L_ - 1; c >= 0; --c) {
        const double x0 = acc_[static_cast<size_t>(c) * 2], x1 = acc_[static_cast<size_t>(c) * 2 + 1];
        if (x0 == 0 && x1 == 0) continue;
        for (int e = lcoff_[c]; e < lcoff_[c + 1]; ++e) {
            acc_[static_cast<size_t>(lch_[e]) * 2] += x0;
            acc_[static_cast<size_t>(lch_[e]) * 2 + 1] += x1;
        }
    }
    gr->assign(reals_.size(), 0.0);
    for (size_t i = 0; i < reals_.size(); ++i)
        if (rleaf_[i] >= 0) (*gr)[i] = acc_[static_cast<size_t>(rleaf_[i]) * 2 + pr_[i]];
    gd->assign(Dm, 0.0);
    for (int c = 0; c < chunks; ++c)
        for (int j = 0; j < Dm; ++j) (*gd)[j] += c_dg[static_cast<size_t>(c) * Dm + j];
    return total;
}

}  // namespace wqfm
