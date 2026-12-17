#include "gdl_scorer.hpp"

#include <algorithm>
#include <atomic>
#include <thread>
#include <type_traits>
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
                       std::vector<std::vector<int>>* node_anchor, bool with_nodes) {
    GdlData d;
    GdlData::Nodes& T = d.nodes;
    std::vector<int> pos;                 // a tree's node -> its global index (postorder position + the tree's offset)
    std::vector<std::vector<int>> dup_pieces;
    if (with_nodes) T.off.assign(1, 0);
    if (node_anchor) node_anchor->assign(trees.size(), {});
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
        if (node_anchor) (*node_anchor)[g].assign(m, -1);
        const int base = with_nodes ? T.count() : 0;
        if (with_nodes) {
            // only the nodes reachable from the root (the decomposition can leave others behind)
            const int mo = static_cast<int>(order.size());
            pos.assign(m, -1);
            for (int i = 0; i < mo; ++i) pos[order[i]] = base + i;
            T.parent.resize(base + mo);
            T.child.resize(static_cast<size_t>(base + mo) * 2);
            T.anchor.resize(base + mo, -1);
            T.swapped.resize(base + mo, 0);
            T.species.resize(base + mo, -1);
            dup_pieces.resize(base + mo);
            for (int v : order) {
                const int x = pos[v];
                T.parent[x] = t.parent[v] < 0 ? -1 : pos[t.parent[v]];
                T.child[2 * x] = t.leaf(v) ? -1 : pos[t.children[v][0]];
                T.child[2 * x + 1] = t.leaf(v) ? -1 : pos[t.children[v][1]];
                if (t.leaf(v)) T.species[x] = t.species[v];
            }
        }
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
            if (with_nodes)
                for (int w : pieces) dup_pieces[pos[v]].push_back(pos[w]);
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
            }
            d.mult[ai->second] += 1;
            if (node_anchor) (*node_anchor)[g][v] = ai->second;
            if (with_nodes) {
                T.anchor[pos[v]] = ai->second;
                T.swapped[pos[v]] = comp[a] > comp[b];
            }
        }
        if (with_nodes) T.off.push_back(T.count());
    }
    if (with_nodes) {
        const int NV = T.count();
        T.piece_off.assign(1, 0);
        for (int x = 0; x < NV; ++x) {
            T.piece.insert(T.piece.end(), dup_pieces[x].begin(), dup_pieces[x].end());
            T.piece_off.push_back(static_cast<int>(T.piece.size()));
        }
        std::vector<int> depth(NV, 0);
        T.leaf_off.assign(n + 1, 0);
        T.depth.assign(n, 0.0);
        for (int x = NV - 1; x >= 0; --x) {          // parents after their children: top down from the end
            if (T.parent[x] >= 0) depth[x] = depth[T.parent[x]] + 1;
            if (T.species[x] >= 0) {
                ++T.leaf_off[T.species[x] + 1];
                T.depth[T.species[x]] += depth[x];
            }
        }
        for (int s = 0; s < n; ++s) T.leaf_off[s + 1] += T.leaf_off[s];
        T.leaf.resize(T.leaf_off[n]);
        std::vector<int> fill(T.leaf_off.begin(), T.leaf_off.end() - 1);
        for (int x = 0; x < NV; ++x)
            if (T.species[x] >= 0) T.leaf[fill[T.species[x]]++] = x;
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

std::unique_ptr<IScorer> GdlScorer::child_stub() const {   // what setup_child reads
    auto s = std::make_unique<GdlScorer>(d_);
    s->pool_ = pool_;
    s->tp_ = tp_;
    s->an_ = an_;
    return s;
}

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

// Whether an anchor has an SQ class of four distinct units: two units from each child part (type B), or two from one
// child part, one from the other and one from the parent side (types 0, 1). r: the real units in c0, c1 and k (a real
// taxon lies in one part: the three are disjoint species sets); cnt[m]: the top-level dummies present in exactly the
// parts of bit mask m. Reals fill their own part's demand first, the dummies the rest, each in one part where it is
// present (Hall's condition over the sets of parts). Without such a class the anchor adds nothing to any score or gain,
// and it has none in any later subproblem either (a child's units are unions of its parent's units), so it is dropped
// for good: deep subproblems are mostly dummies, and most anchors that hold four units there hold no class.
bool gdl_can_score(const int r[3], const int cnt[8]) {
    if ((r[0] >= 2 && r[1] >= 2) || (r[2] >= 1 && ((r[0] >= 2 && r[1] >= 1) || (r[0] >= 1 && r[1] >= 2)))) return true;
    int supply[8] = {0};
    for (int S = 1; S < 8; ++S)
        for (int m = 1; m < 8; ++m)
            if (m & S) supply[S] += cnt[m];
    static constexpr int pattern[3][3] = {{2, 2, 0}, {2, 1, 1}, {1, 2, 1}};
    for (const auto& want : pattern) {
        int need[3];
        for (int q = 0; q < 3; ++q) need[q] = std::max(0, want[q] - r[q]);
        bool ok = true;
        for (int S = 1; S < 8 && ok; ++S) {
            int demand = 0;
            for (int q = 0; q < 3; ++q)
                if (S >> q & 1) demand += need[q];
            ok = demand <= supply[S];
        }
        if (ok) return true;
    }
    return false;
}

void GdlScorer::setup_from(const Subproblem& sp, const DummyPool& pool, const std::vector<int>* candidates) {
    pool_ = &pool;
    const int n = d_.n, C = d_.components(), Dm = static_cast<int>(sp.dummies.size());
    reals_ = sp.reals;
    dummy_ids_ = sp.dummies;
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

    // 3. which candidates have an SQ class of four distinct units (gdl_can_score), and the dummies' locus-aware
    //    weights there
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
        std::vector<char> present(NN, 0), topseen(std::max(Dm, 1), 0), wdone(NN, 0), tmask(std::max(Dm, 1), 0);
        std::vector<double> W(NN, 0.0);
        for (int i = lo; i < hi; ++i) {
            const int u = cand(i);
            const int parts[3] = {d_.a0[u], d_.a1[u], d_.ak[u]};
            int reals_in = 0, rq[3] = {0, 0, 0};
            for (int q = 0; q < 3; ++q) {
                if (parts[q] < 0) continue;
                const int k = cs.at(parts[q]);
                rq[q] = rtot[k];
                reals_in += rtot[k];
                for (int x = voff[k]; x < voff[k + 1]; ++x) {
                    const int v = vent[x].first;
                    if (direct[v] == 0) touched.push_back(v);
                    direct[v] += vent[x].second;
                    cnt[static_cast<size_t>(v) * 3 + q] += vent[x].second;
                    tmask[nest_top[v]] |= static_cast<char>(1 << q);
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
            int masks[8] = {0};
            for (int t : tops) ++masks[static_cast<int>(tmask[t])];
            if (units >= 4 && gdl_can_score(rq, masks)) {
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
                c_scale[c] += d_.mult[u] * tu * tu * tu * tu / 24;
            }
            for (int v : touched) {
                direct[v] = 0;
                for (int q = 0; q < 3; ++q) cnt[static_cast<size_t>(v) * 3 + q] = 0;
            }
            for (int x : marked) { present[x] = 0; kidp[x] = 0; wdone[x] = 0; }
            for (int t : tops) {
                topseen[t] = 0;
                tmask[t] = 0;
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
    levels_ = false;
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

namespace {
inline void cpu_relax() {
#if defined(__x86_64__) || defined(__i386__)
    __builtin_ia32_pause();
#elif defined(__aarch64__)
    asm volatile("yield");
#endif
}

// fn(items[i]) for every item, in parallel blocks claimed in increasing order. The items are in level order and
// fn waits (await) for the earlier items it reads: those are in blocks already claimed, by this thread or by
// threads that are running them (they never wait for later items), so every wait ends.
template <class F>
void blocks_for(ThreadPool* tp, const std::vector<int>& items, int block, F&& fn) {
    const int n = static_cast<int>(items.size()), B = (n + block - 1) / block;
    auto run = [&](int b, int) {
        for (int i = b * block, hi = std::min(n, i + block); i < hi; ++i) fn(items[i]);
    };
    if (B > 1) tp->parallel_for(B, run);
    else for (int b = 0; b < B; ++b) run(b, 0);
}

inline void await(const std::atomic<unsigned>& x, unsigned pass) {
    for (int spins = 0; x.load(std::memory_order_acquire) != pass; ++spins)
        if (spins < 256) cpu_relax();
        else std::this_thread::yield();
}

// stable counting sort of 0..L-1 by key: off (keys + 1 entries) and the items, increasing within a key
void group_by(const std::vector<int>& key, int keys, std::vector<int>& off, std::vector<int>& items) {
    off.assign(static_cast<size_t>(keys) + 1, 0);
    for (int k : key) ++off[k + 1];
    for (int k = 0; k < keys; ++k) off[k + 1] += off[k];
    items.resize(key.size());
    std::vector<int> pos(off.begin(), off.end() - 1);
    for (int c = 0; c < static_cast<int>(key.size()); ++c) items[pos[key[c]]++] = c;
}
}  // namespace

void GdlScorer::build_levels() {
    std::vector<int> h(L_, 0), d(L_, 0);
    int H = 0, Dp = 0;
    for (int c = 0; c < L_; ++c) {               // children have smaller indices
        for (int e = lcoff_[c]; e < lcoff_[c + 1]; ++e) h[c] = std::max(h[c], h[lch_[e]] + 1);
        H = std::max(H, h[c]);
    }
    for (int c = L_ - 1; c >= 0; --c)
        for (int e = lcoff_[c]; e < lcoff_[c + 1]; ++e) {
            d[lch_[e]] = std::max(d[lch_[e]], d[c] + 1);
            Dp = std::max(Dp, d[lch_[e]]);
        }
    group_by(h, H + 1, hoff_, hcomp_);
    group_by(d, Dp + 1, doff_, dcomp_);
    poff_.assign(static_cast<size_t>(L_) + 1, 0);   // parents, decreasing: the order the serial push reaches a child
    for (int e : lch_) ++poff_[e + 1];
    for (int c = 0; c < L_; ++c) poff_[c + 1] += poff_[c];
    pcomp_.resize(lch_.size());
    std::vector<int> pos(poff_.begin(), poff_.end() - 1);
    for (int c = L_ - 1; c >= 0; --c)
        for (int e = lcoff_[c]; e < lcoff_[c + 1]; ++e) pcomp_[pos[lch_[e]]++] = c;
    roff_.assign(static_cast<size_t>(L_) + 1, 0);   // anchor parts, increasing: the order of the serial scatter
    for (int x : lp_) if (x >= 0) ++roff_[x + 1];
    for (int c = 0; c < L_; ++c) roff_[c + 1] += roff_[c];
    ready_.reset(new std::atomic<unsigned>[L_]);
    for (int x = 0; x < L_; ++x) ready_[x].store(0, std::memory_order_relaxed);
    pass_ = 0;
    rslot_.assign(lp_.size(), -1);
    pos.assign(roff_.begin(), roff_.end() - 1);
    for (int r = 0; r < static_cast<int>(lp_.size()); ++r) if (lp_[r] >= 0) rslot_[r] = pos[lp_[r]]++;
    levels_ = true;
}

// The two DAG loops of a threaded sweep by levels (see build_levels); out of line, so that sweep keeps the code
// of the serial loops as it was.
void GdlScorer::counts_by_levels() {
    rc_.resize(static_cast<size_t>(L_) * 2);
    for (int i = hoff_[0]; i < hoff_[1]; ++i) {    // height 0: the leaves
        rc_[static_cast<size_t>(hcomp_[i]) * 2] = 0;
        rc_[static_cast<size_t>(hcomp_[i]) * 2 + 1] = 0;
    }
    for (size_t i = 0; i < reals_.size(); ++i)
        if (rleaf_[i] >= 0) rc_[static_cast<size_t>(rleaf_[i]) * 2 + pr_[i]] = 1;
    const unsigned pass = ++pass_;
    blocks_for(tp_, hcomp_, level_block, [&](int c) {   // by height: children first
        if (lcoff_[c] < lcoff_[c + 1]) {               // (a leaf keeps the counts above)
            int x0 = 0, x1 = 0;
            for (int e = lcoff_[c]; e < lcoff_[c + 1]; ++e) {
                await(ready_[lch_[e]], pass);
                x0 += rc_[static_cast<size_t>(lch_[e]) * 2];
                x1 += rc_[static_cast<size_t>(lch_[e]) * 2 + 1];
            }
            rc_[static_cast<size_t>(c) * 2] = x0;
            rc_[static_cast<size_t>(c) * 2 + 1] = x1;
        }
        ready_[c].store(pass, std::memory_order_release);
    });
}

void GdlScorer::push_by_levels() {
    // each component gathers its anchors' deltas in increasing anchor order, then (parents before children)
    // its parents' totals in decreasing parent order: the additions of the serial loops below, in their order
    acc_.resize(static_cast<size_t>(L_) * 2);
    const unsigned pass = ++pass_;
    blocks_for(tp_, dcomp_, level_block, [&](int c) {   // by depth: parents first
        double x0 = 0, x1 = 0;
        for (int i = roff_[c]; i < roff_[c + 1]; ++i) {
            x0 += dslot_[static_cast<size_t>(i) * 2];
            x1 += dslot_[static_cast<size_t>(i) * 2 + 1];
        }
        for (int i = poff_[c]; i < poff_[c + 1]; ++i) {
            await(ready_[pcomp_[i]], pass);
            const double y0 = acc_[static_cast<size_t>(pcomp_[i]) * 2], y1 = acc_[static_cast<size_t>(pcomp_[i]) * 2 + 1];
            if (y0 == 0 && y1 == 0) continue;
            x0 += y0;
            x1 += y1;
        }
        acc_[static_cast<size_t>(c) * 2] = x0;
        acc_[static_cast<size_t>(c) * 2 + 1] = x1;
        ready_[c].store(pass, std::memory_order_release);
    });
}

double GdlScorer::sweep(bool want_gains, std::vector<double>* gr, std::vector<double>* gd) {
    const int Dm = dummies(), A = static_cast<int>(an_.size());
    const bool lev = tp_ && tp_->threads() >= std::max(2, level_threads) && L_ >= level_min;   // DAG loops by levels
    if (lev && !levels_) build_levels();
    // real units per local component and side, bottom up (children first)
    if (lev) {
        counts_by_levels();
    } else {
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
    }
    if (want_gains && lev) dslot_.resize(static_cast<size_t>(roff_[L_]) * 2);   // each anchor writes its parts'
    else if (want_gains) delta_.assign(static_cast<size_t>(A) * 6, 0.0);         // (or its six) in the chunks
    const int chunks = std::max(1, std::min(64, A / 1024 + 1));
    std::vector<double> c_score(chunks, 0.0);
    std::vector<double> c_dg(want_gains ? static_cast<size_t>(chunks) * Dm : 0, 0.0);
    const double ks = 2 - kappa_, kv = kappa_;
    // LEV is a compile-time copy of lev, so the serial-loop instantiation is the plain loop
    auto work_t = [&](auto levc, int c) {
        constexpr bool LEV = decltype(levc)::value;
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
            double sat, vio;
            sat_vio(base, sat, vio);
            const double f = d_.mult[u];
            acc += f * (ks * sat - kv * vio);
            if (!want_gains) continue;
            double dloc[6] = {0, 0, 0, 0, 0, 0};
            double* del = LEV ? dloc : delta_.data() + static_cast<size_t>(a) * 6;
            for (int q = 0; q < 3; ++q) {
                if (lp[q] < 0) continue;
                for (int p = 0; p < 2; ++p) {
                    if (rc_[static_cast<size_t>(lp[q]) * 2 + p] == 0) continue;
                    double s2, v2;
                    sat_vio(move_real(base, s, q, p), s2, v2);
                    del[q * 2 + p] = f * (ks * (s2 - sat) - kv * (v2 - vio));
                }
            }
            if constexpr (LEV) {
                for (int q = 0; q < 3; ++q) {
                    if (lp[q] < 0) continue;
                    const size_t at = static_cast<size_t>(rslot_[static_cast<size_t>(a) * 3 + q]) * 2;
                    dslot_[at] = dloc[q * 2];
                    dslot_[at + 1] = dloc[q * 2 + 1];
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
    auto work = [&](int c, int) {
        if (lev) work_t(std::true_type{}, c);
        else work_t(std::false_type{}, c);
    };
    if (tp_ && chunks > 1) tp_->parallel_for(chunks, work);
    else for (int c = 0; c < chunks; ++c) work(c, 0);
    double total = 0;
    for (int c = 0; c < chunks; ++c) total += c_score[c];
    if (!want_gains) return total;

    // real-taxon gains: each part's delta applies to every real taxon in it, so push the deltas down the local
    // DAG to the single species (one path from a component to each of its species)
    if (lev) {
        push_by_levels();
    } else {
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
    }
    gr->assign(reals_.size(), 0.0);
    for (size_t i = 0; i < reals_.size(); ++i)
        if (rleaf_[i] >= 0) (*gr)[i] = acc_[static_cast<size_t>(rleaf_[i]) * 2 + pr_[i]];
    gd->assign(Dm, 0.0);
    for (int c = 0; c < chunks; ++c)
        for (int j = 0; j < Dm; ++j) (*gd)[j] += c_dg[static_cast<size_t>(c) * Dm + j];
    return total;
}

// ---------------------------------------------------------------- incremental scores (score_moves)

namespace {
// compensated (Neumaier) summation: the sums see many removals and re-additions of the same terms
inline void nadd(double& s, double& c, double x) {
    const double t = s + x;
    c += std::fabs(s) >= std::fabs(x) ? (s - t) + x : (x - t) + s;
    s = t;
}
}  // namespace

bool GdlScorer::move_costs(double& setup, std::vector<double>& per_unit) const {
    const GdlData::Nodes& T = d_.nodes;
    if (!T.built() || an_.empty()) return false;
    // A batch bipartition costs one sweep (local components, active anchors, their dummy entries). Scoring moves
    // first visits every tree node and active anchor, then per move the nodes above the moved species' leaves (a
    // dummy: of all its species), recomputing their anchors, and a dummy also every anchor that lists it. A batch
    // sweep runs over components shared by many trees and a move over tree nodes, hence the large kNode (fitted on
    // 500 and 1,000 simulated species, 1KP and SIM500: one move costs about 8 batch nodes per node above it).
    constexpr double kSetup = 1.0, kNode = 8.0, kEntry = 4.0;
    const double pass = static_cast<double>(L_) + static_cast<double>(an_.size()) + static_cast<double>(wts_.size());
    const int R = reals(), Dm = dummies();
    setup = kSetup * (static_cast<double>(T.count()) + static_cast<double>(an_.size())) / pass;
    per_unit.assign(static_cast<size_t>(R) + Dm, 0.0);
    for (int i = 0; i < R; ++i) per_unit[i] = kNode * T.depth[reals_[i]] / pass;
    for (const Weights& x : wts_) per_unit[R + x.j] += kEntry / pass;
    for (int j = 0; j < Dm; ++j) {
        double dep = 0;
        for (int s : (*pool_)[dummy_ids_[j]].flat) dep += T.depth[s];
        per_unit[R + j] += kNode * dep / pass;
    }
    return true;
}

// The score as  sum over active anchors of mult f0  +  sum over speciation nodes q of X(q),
//   X(q) = sum over sides p of R_p(c0) H_p(c1) + R_p(c1) H_p(c0)   (c0, c1: q's children),
// with f0, h_p an anchor's score without the real units of its parent-side part k and the coefficients of their
// counts rk_p (the score is affine in them: k enters only through the pairs with one taxon there), R_p(v) the
// real units (species) on side p in v's subtree and H_p(v) the sum of h_p over the speciation nodes with an active
// anchor in it. Each anchor node's rk_p is the sum of R_p over the sibling subtrees at the speciation nodes above
// it (their species sets are disjoint), so the X terms add up the anchors' h_p rk_p.
void GdlScorer::score_moves(const MoveSeq& seq, std::vector<double>& out) {
    const GdlData::Nodes& T = d_.nodes;
    if (!T.built()) throw std::logic_error("GdlScorer::score_moves: GdlData built without nodes");
    const int Q = seq.steps(), R = reals(), Dm = dummies(), A = static_cast<int>(an_.size()), NV = T.count(), n = d_.n;
    out.assign(Q, 0.0);
    std::vector<int8_t> pr(R, 0), pd(Dm, 0);
    auto finish = [&] {
        pr_.assign(R, 0);
        pd_.assign(Dm, 0);
        for (int u : seq.units) {
            if (u < R) pr_[u] ^= 1;
            else pd_[u - R] ^= 1;
        }
    };
    if (Q == 0) { finish(); return; }
    const double ks = 2 - kappa_, kv = kappa_;
    if (aidx_.size() != static_cast<size_t>(d_.anchors())) aidx_.assign(d_.anchors(), -1);
    for (int a = 0; a < A; ++a) aidx_[an_[a]] = a;

    // the trees with an active anchor, a node of each active anchor (its children's R are the anchor's), the
    // leaves of each species in those trees, each dummy's anchors
    std::vector<char> live(d_.k, 0);
    std::vector<int> rep(A, -1);
    for (int g = 0; g < d_.k; ++g)
        for (int x = T.off[g]; x < T.off[g + 1]; ++x) {
            const int a = T.anchor[x] >= 0 ? aidx_[T.anchor[x]] : -1;
            if (a < 0) continue;
            live[g] = 1;
            if (rep[a] < 0) rep[a] = x;
        }
    std::vector<int> real_of(n, -1);
    for (int i = 0; i < R; ++i) real_of[reals_[i]] = i;
    std::vector<int> loff(n + 1, 0), lv;
    for (int s = 0; s < n; ++s) {
        for (int e = T.leaf_off[s]; e < T.leaf_off[s + 1]; ++e) {
            const int x = T.leaf[e];
            const int g = static_cast<int>(std::upper_bound(T.off.begin(), T.off.end(), x) - T.off.begin()) - 1;
            if (live[g]) lv.push_back(x);
        }
        loff[s + 1] = static_cast<int>(lv.size());
    }
    std::vector<int> doff(Dm + 1, 0), da(wts_.size());
    for (const Weights& x : wts_) ++doff[x.j + 1];
    for (int j = 0; j < Dm; ++j) doff[j + 1] += doff[j];
    {
        std::vector<int> fill(doff.begin(), doff.end() - 1);
        for (int a = 0; a < A; ++a)
            for (int e = woff_[a]; e < woff_[a + 1]; ++e) da[fill[wts_[e].j]++] = a;
    }

    mv_r_.resize(static_cast<size_t>(NV) * 2);
    mv_h_.resize(static_cast<size_t>(NV) * 2);
    mv_x_.resize(NV);
    mv_mark_.assign(NV, 0);
    std::vector<double> f0(A), ha(static_cast<size_t>(A) * 2);
    int* RR = mv_r_.data();
    double* HH = mv_h_.data();
    double* XX = mv_x_.data();
    auto set_r = [&](int x) {
        int* r = RR + 2 * static_cast<size_t>(x);
        if (T.species[x] >= 0) {
            const int i = real_of[T.species[x]];
            r[0] = i >= 0 && pr[i] == 0;
            r[1] = i >= 0 && pr[i] == 1;
            return;
        }
        const int* r0 = RR + 2 * static_cast<size_t>(T.child[2 * x]);
        r[0] = r0[0];
        r[1] = r0[1];
        if (T.anchor[x] >= 0) {
            const int* r1 = RR + 2 * static_cast<size_t>(T.child[2 * x + 1]);
            r[0] += r1[0];
            r[1] += r1[1];
        } else {
            for (int e = T.piece_off[x]; e < T.piece_off[x + 1]; ++e) {
                const int* rp = RR + 2 * static_cast<size_t>(T.piece[e]);
                r[0] += rp[0];
                r[1] += rp[1];
            }
        }
    };
    auto set_anchor = [&](int a) {           // the parts in the anchor's order (a0, a1), as its dummy weights
        const int x = rep[a], sw = T.swapped[x];
        const int* r0 = RR + 2 * static_cast<size_t>(T.child[2 * x + sw]);
        const int* r1 = RR + 2 * static_cast<size_t>(T.child[2 * x + 1 - sw]);
        Sums s{};
        for (int p = 0; p < 2; ++p) {
            s.T[0][p] = s.R[0][p] = r0[p];
            s.T[1][p] = s.R[1][p] = r1[p];
        }
        for (int e = woff_[a]; e < woff_[a + 1]; ++e) {
            const Weights& w = wts_[e];
            const int p = pd[w.j];
            s.T[0][p] += w.w[0];
            s.T[1][p] += w.w[1];
            s.T[2][p] += w.w[2];
            s.Q[0][p] += w.w[0] * w.w[0];
            s.Q[1][p] += w.w[1] * w.w[1];
            s.P0K[p] += w.w[0] * w.w[2];
            s.P1K[p] += w.w[1] * w.w[2];
            s.P01[p] += w.w[0] * w.w[1];
        }
        const Pairs y = pairs(s);
        double sat, vio;
        sat_vio(y, sat, vio);
        f0[a] = ks * sat - kv * vio;
        // d sat / d T2[p] and d vio / d T2[p] (W0[p] = T0p T2p - P0K[p], W1[p] likewise)
        for (int p = 0; p < 2; ++p) {
            const int o = 1 - p;
            const double ds = y.F0[o] * s.T[1][p] + y.F1[o] * s.T[0][p];
            const double dv = y.L[o] * (s.T[0][p] + s.T[1][p]);
            ha[2 * static_cast<size_t>(a) + p] = ks * ds - kv * dv;
        }
    };
    auto set_hx = [&](int x) {
        double* h = HH + 2 * static_cast<size_t>(x);
        if (T.species[x] >= 0) {
            h[0] = h[1] = 0;
            XX[x] = 0;
            return;
        }
        const int c0 = T.child[2 * x], c1 = T.child[2 * x + 1];
        const double* h0 = HH + 2 * static_cast<size_t>(c0);
        const double* h1 = HH + 2 * static_cast<size_t>(c1);
        h[0] = h0[0] + h1[0];
        h[1] = h0[1] + h1[1];
        if (T.anchor[x] < 0) {
            XX[x] = 0;
            return;
        }
        const int a = aidx_[T.anchor[x]];
        if (a >= 0) {
            h[0] += ha[2 * static_cast<size_t>(a)];
            h[1] += ha[2 * static_cast<size_t>(a) + 1];
        }
        const int* r0 = RR + 2 * static_cast<size_t>(c0);
        const int* r1 = RR + 2 * static_cast<size_t>(c1);
        XX[x] = r0[0] * h1[0] + r1[0] * h0[0] + r0[1] * h1[1] + r1[1] * h0[1];
    };

    double fs = 0, fc = 0, xs = 0, xc = 0;
    for (int g = 0; g < d_.k; ++g)
        if (live[g])
            for (int x = T.off[g]; x < T.off[g + 1]; ++x) set_r(x);
    for (int a = 0; a < A; ++a) {
        set_anchor(a);
        nadd(fs, fc, d_.mult[an_[a]] * f0[a]);
    }
    for (int g = 0; g < d_.k; ++g)
        if (live[g])
            for (int x = T.off[g]; x < T.off[g + 1]; ++x) {
                set_hx(x);
                if (T.anchor[x] >= 0) nadd(xs, xc, XX[x]);
            }

    std::vector<int> U, dirty;
    std::vector<unsigned> astamp(A, 0);
    unsigned stamp = 0;
    for (int q = 0; q < Q; ++q) {
        ++stamp;
        U.clear();
        dirty.clear();
        auto climb = [&](int s) {
            for (int e = loff[s]; e < loff[s + 1]; ++e)
                for (int x = lv[e]; x >= 0 && mv_mark_[x] != stamp; x = T.parent[x]) {
                    mv_mark_[x] = stamp;
                    U.push_back(x);
                }
        };
        const int ub = seq.off[q], ue = seq.off[q + 1];
        for (int e = ub; e < ue; ++e) {
            const int u = seq.units[e];
            if (u < R) {
                climb(reals_[u]);
                continue;
            }
            const int j = u - R;
            for (int s : (*pool_)[dummy_ids_[j]].flat) climb(s);
            for (int t = doff[j]; t < doff[j + 1]; ++t)
                if (astamp[da[t]] != stamp) { astamp[da[t]] = stamp; dirty.push_back(da[t]); }
        }
        for (int x : U) {
            const int a = T.anchor[x] >= 0 ? aidx_[T.anchor[x]] : -1;
            if (a >= 0 && astamp[a] != stamp) { astamp[a] = stamp; dirty.push_back(a); }
        }
        std::sort(U.begin(), U.end());
        for (int x : U)
            if (T.anchor[x] >= 0) nadd(xs, xc, -XX[x]);
        for (int a : dirty) nadd(fs, fc, -d_.mult[an_[a]] * f0[a]);
        for (int e = ub; e < ue; ++e) {
            const int u = seq.units[e];
            if (u < R) pr[u] ^= 1;
            else pd[u - R] ^= 1;
        }
        for (int x : U) set_r(x);
        for (int a : dirty) {
            set_anchor(a);
            nadd(fs, fc, d_.mult[an_[a]] * f0[a]);
        }
        for (int x : U) {
            set_hx(x);
            if (T.anchor[x] >= 0) nadd(xs, xc, XX[x]);
        }
        out[q] = (fs + fc) + (xs + xc);
    }
    for (int a = 0; a < A; ++a) aidx_[an_[a]] = -1;
    finish();
    // the per-node arrays are as large as the trees and a scorer lives on through its children's subproblems
    std::vector<int>().swap(mv_r_);
    std::vector<double>().swap(mv_h_);
    std::vector<double>().swap(mv_x_);
    std::vector<unsigned>().swap(mv_mark_);
}

}  // namespace wqfm
