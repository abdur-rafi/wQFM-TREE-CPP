#include "wgdl.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <stdexcept>

#include "thread_pool.hpp"

namespace wqfm {

// ---------------------------------------------------------------------------------------------------------------
// Geometry

WGdlGeometry build_wgdl_geometry(const std::vector<FamilyTree>& trees, const std::vector<std::vector<char>>& spec,
                                 const std::vector<std::vector<int>>& node_anchor, int n, const WGdlOptions& o) {
    WGdlGeometry G;
    G.n = n;
    const int K = static_cast<int>(trees.size());
    std::vector<std::vector<int>> orders(K);
    size_t total = 0;
    for (int g = 0; g < K; ++g) {
        orders[g] = trees[g].postorder();
        total += orders[g].size();
    }
    for (auto* v : {&G.c0, &G.c1, &G.parent, &G.size, &G.species, &G.anchor, &G.cluster}) v->assign(total, -1);
    G.spec.assign(total, 0);
    G.e.assign(total, 1.0);
    G.d.assign(total, 0.0);
    auto clamp01 = [&](double s) { return std::min(1.0, std::max(0.0, std::isnan(s) ? o.support_missing : s)); };
    auto dfac = [&](double s) { return o.support ? std::pow(1.0 - clamp01(s), o.support_power) : 0.0; };
    std::vector<int> map;
    for (int g = 0; g < K; ++g) {
        const FamilyTree& t = trees[g];
        const std::vector<int>& ord = orders[g];
        const int off = G.tree_off.back();
        map.assign(t.parent.size(), -1);
        for (size_t i = 0; i < ord.size(); ++i) map[ord[i]] = off + static_cast<int>(i);
        for (size_t i = 0; i < ord.size(); ++i) {
            const int v = ord[i], x = off + static_cast<int>(i);
            if (t.leaf(v)) {
                G.species[x] = t.species[v];
                G.size[x] = 1;
            } else {
                if (t.children[v].size() != 2) throw std::runtime_error("weighted GDL: gene-family trees must be binary");
                G.c0[x] = map[t.children[v][0]];
                G.c1[x] = map[t.children[v][1]];
                G.size[x] = 1 + G.size[G.c0[x]] + G.size[G.c1[x]];
                G.spec[x] = spec[g][v];
                G.anchor[x] = node_anchor[g][v];
            }
            if (v != t.root) {
                G.parent[x] = map[t.parent[v]];
                const double l = t.length[v];
                if (o.length) G.e[x] = std::exp(-o.length_scale * (std::isnan(l) ? 0.0 : std::max(0.0, l)));
                G.d[x] = dfac(t.support[v]);
            }
        }
        double dr = 0;
        if (!t.leaf(t.root)) dr = dfac(same_branch_support(t.support[t.children[t.root][0]], t.support[t.children[t.root][1]]));
        G.d_root.push_back(dr);
        G.tree_off.push_back(off + static_cast<int>(ord.size()));
    }
    // anchor -> its speciation nodes
    {
        int A = 0;
        for (int a : G.anchor) A = std::max(A, a + 1);
        std::vector<int> cnt2(A + 1, 0);
        for (int a : G.anchor) if (a >= 0) ++cnt2[a + 1];
        for (int a = 0; a < A; ++a) cnt2[a + 1] += cnt2[a];
        G.anode_off.assign(cnt2.begin(), cnt2.end());
        G.anode.assign(cnt2[A], 0);
        std::vector<int> pos(cnt2.begin(), cnt2.end() - 1);
        for (int v = 0; v < G.nodes(); ++v) if (G.anchor[v] >= 0) G.anode[pos[G.anchor[v]]++] = v;
    }
    // speciation clusters, top down
    for (int g = 0; g < K; ++g) {
        for (int v = G.root(g); v >= G.tree_off[g]; --v) {
            if (!G.spec[v]) continue;
            const int p = G.parent[v];
            if (p >= 0 && G.spec[p]) G.cluster[v] = G.cluster[p];
            else {
                G.cluster[v] = static_cast<int>(G.ctop.size());
                G.ctop.push_back(v);
            }
        }
        G.cfirst.push_back(static_cast<int>(G.ctop.size()));
    }
    // 1 / copies of the leaf's species in the lowest part of the cluster holding it
    std::vector<int> cnt(n, 0);
    for (int C = 0; C < G.clusters(); ++C) {
        const int top = G.ctop[C], f = G.first(top);
        G.lam_off.push_back(G.lam.size());
        const size_t base = G.lam.size();
        G.lam.resize(base + G.size[top], 0.0);
        for (int u = f; u <= top; ++u) {
            if (G.cluster[u] != C) continue;
            for (int b : {G.c0[u], G.c1[u]}) {
                if (G.cluster[b] == C) continue;            // a leaf or a duplication node: a part of its own
                for (int l = G.first(b); l <= b; ++l) if (G.leaf(l)) ++cnt[G.species[l]];
                for (int l = G.first(b); l <= b; ++l) if (G.leaf(l)) G.lam[base + (l - f)] = 1.0 / cnt[G.species[l]];
                for (int l = G.first(b); l <= b; ++l) if (G.leaf(l)) cnt[G.species[l]] = 0;
            }
        }
    }
    // copies of one species split at a duplication node
    std::vector<double> E0(n, 0.0), E1(n, 0.0), fac;
    std::vector<int> rep(n, -1), touched;
    for (int v = 0; v < G.nodes(); ++v) {
        if (!G.leaf(v) && !G.spec[v]) {
            touched.clear();
            for (int i = 0; i < 2; ++i) {
                const int c = i == 0 ? G.c0[v] : G.c1[v], f = G.first(c);
                std::vector<double>& E = i == 0 ? E0 : E1;
                fac.assign(G.size[c], 0.0);
                for (int u = c; u >= f; --u) {              // parents before children
                    fac[u - f] = u == c ? G.e[c] : fac[G.parent[u] - f] * G.e[u];
                    if (!G.leaf(u)) continue;
                    const int s = G.species[u];
                    if (rep[s] < 0) { rep[s] = u; touched.push_back(s); }
                    E[s] += fac[u - f];
                }
            }
            std::sort(touched.begin(), touched.end());
            for (int s : touched) {
                if (E0[s] > 0 && E1[s] > 0) {
                    G.ss_leaf.push_back(rep[s]);
                    G.ss_w.push_back(E0[s] * E1[s]);
                }
                E0[s] = E1[s] = 0;
                rep[s] = -1;
            }
        }
        G.ss_off.push_back(static_cast<int>(G.ss_leaf.size()));
    }
    return G;
}

// ---------------------------------------------------------------------------------------------------------------
// Kept anchors and locus-aware weights (GdlScorer::setup_from, steps 1-3)

namespace {

struct Stamp {
    std::vector<unsigned> stamp;
    std::vector<int> idx;
    unsigned gen = 0;
    void begin(int C) {
        if (static_cast<int>(stamp.size()) < C) {
            stamp.assign(C, 0);
            idx.assign(C, -1);
            gen = 0;
        }
        if (++gen == 0) {
            std::fill(stamp.begin(), stamp.end(), 0);
            gen = 1;
        }
    }
    bool has(int c) const { return stamp[c] == gen; }
    int& at(int c) { return idx[c]; }
    void put(int c, int v) { stamp[c] = gen; idx[c] = v; }
};

}  // namespace

GdlActivation gdl_activate(const GdlData& d, const Subproblem& sp, const DummyPool& pool, const std::vector<int>* candidates,
                           ThreadPool* tp) {
    GdlActivation out;
    const int n = d.n, C = d.components(), Dm = static_cast<int>(sp.dummies.size());
    std::vector<int> real_of(n, -1);
    for (size_t i = 0; i < sp.reals.size(); ++i) real_of[sp.reals[i]] = static_cast<int>(i);
    std::vector<int>& nest_of = out.nest_of;
    nest_of.assign(n, -1);
    std::vector<int> nest_parent, &nest_top = out.nest_top;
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
    const int A = candidates ? static_cast<int>(candidates->size()) : d.anchors();
    auto cand = [&](int i) { return candidates ? (*candidates)[i] : i; };

    Stamp cs;
    cs.begin(C);
    std::vector<int> comps, stack;
    for (int i = 0; i < A; ++i) {
        const int u = cand(i);
        for (int c : {d.a0[u], d.a1[u], d.ak[u]}) {
            if (c < 0 || cs.has(c)) continue;
            cs.put(c, 0);
            stack.assign(1, c);
            while (!stack.empty()) {
                const int x = stack.back();
                stack.pop_back();
                comps.push_back(x);
                if (x < n) continue;
                const int* ch = d.children(x);
                for (int e = 0, ne = d.nchildren(x); e < ne; ++e)
                    if (!cs.has(ch[e])) { cs.put(ch[e], 0); stack.push_back(ch[e]); }
            }
        }
    }
    std::sort(comps.begin(), comps.end());
    const int M = static_cast<int>(comps.size());
    for (int i = 0; i < M; ++i) cs.at(comps[i]) = i;
    std::vector<int> rtot(M, 0), voff(M + 1, 0);
    std::vector<std::pair<int, int>> vent;
    {
        std::vector<int> dense(NN, 0), touched;
        for (int i = 0; i < M; ++i) {
            const int c = comps[i];
            if (c < n) {
                if (real_of[c] >= 0) rtot[i] = 1;
                else if (nest_of[c] >= 0) vent.push_back({nest_of[c], 1});
                else throw std::logic_error("gdl_activate: species in neither a real unit nor a dummy");
                voff[i + 1] = static_cast<int>(vent.size());
                continue;
            }
            const int* ch = d.children(c);
            int r = 0;
            for (int e = 0, ne = d.nchildren(c); e < ne; ++e) {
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
    const int chunks = std::max(1, std::min(64, A / 2048 + 1));
    std::vector<std::vector<int>> c_an(chunks), c_units(chunks), c_woff(chunks);
    std::vector<std::vector<std::pair<int, double>>> c_w(chunks);
    auto work = [&](int c, int) {
        const int lo = static_cast<int>(static_cast<long>(A) * c / chunks), hi = static_cast<int>(static_cast<long>(A) * (c + 1) / chunks);
        std::vector<int> direct(NN, 0), kidp(NN, 0), touched, marked, tops, st;
        std::vector<char> present(NN, 0), topseen(std::max(Dm, 1), 0), wdone(NN, 0), tmask(std::max(Dm, 1), 0);
        std::vector<double> W(NN, 0.0);
        for (int i = lo; i < hi; ++i) {
            const int u = cand(i);
            const int parts[3] = {d.a0[u], d.a1[u], d.ak[u]};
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
                    tmask[nest_top[v]] |= static_cast<char>(1 << q);
                }
            }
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
                c_an[c].push_back(u);
                c_units[c].push_back(units);
                c_woff[c].push_back(static_cast<int>(c_w[c].size()));
                std::sort(touched.begin(), touched.end());
                for (int v : touched) c_w[c].push_back({v, weight(v)});
            }
            for (int v : touched) direct[v] = 0;
            for (int x : marked) { present[x] = 0; kidp[x] = 0; wdone[x] = 0; }
            for (int t : tops) { topseen[t] = 0; tmask[t] = 0; }
            touched.clear();
            marked.clear();
            tops.clear();
        }
    };
    if (tp && chunks > 1) tp->parallel_for(chunks, work);
    else for (int c = 0; c < chunks; ++c) work(c, 0);
    out.woff.clear();                           // one start per kept anchor, then the end
    for (int c = 0; c < chunks; ++c) {
        const int base = static_cast<int>(out.w.size());
        out.anchors.insert(out.anchors.end(), c_an[c].begin(), c_an[c].end());
        out.units.insert(out.units.end(), c_units[c].begin(), c_units[c].end());
        for (int o : c_woff[c]) out.woff.push_back(base + o);
        out.w.insert(out.w.end(), c_w[c].begin(), c_w[c].end());
    }
    out.woff.push_back(static_cast<int>(out.w.size()));
    return out;
}

// ---------------------------------------------------------------------------------------------------------------
// The scorer

namespace {

// a dummy taxon's entry in a node's list (sorted by j): its single sum X and its pair sums with the leaves of other
// units on each side, plain (M) and support-discounted to the node (MQ); sa, sb: the entries of the children it came
// from (-1: absent there)
struct DEnt { int j, sa, sb; double X, M[2], MQ[2]; };

// One anchor's dummy taxa present (in x's list, y's list or on the parent side), by local index: top-level dummy j,
// its entries in x's and y's lists (-1: absent), its side, single sums X in x and y, parent-side single sum kap, and
// pair sums with other units' leaves per side in x and y, plain (M) and support-discounted (MQ).
struct DLoc { int j, exi, eyi, s; double Xx, Xy, kap, Mx[2], MQx[2], My[2], MQy[2]; };
struct PLoc { int k, l; double N, NQ; };       // pair sums between the leaves of dummies k < l in a child part

// The anchor's value from its sums and these sums over its dummies (o = the other side than the dummy's):
//   C1 = sum Mx[o] My[o], CQ1 = sum MQx[o] MQy[o]          (type B: one dummy in both pairs)
//   C2 = sum over pairs on different sides Nx Ny, CQ2       (type B: two dummies in both pairs)
//   Wx[p] = sum over dummies on p of Xy kap                 (pair in x, single in y, one dummy as single and in K)
//   Ux[p] = sum over dummies on p of MWx[o] Xy, Vx[p] = ... MWx[o] kap, MWx = Mx - dx MQx
//   Gx = sum over x's pairs on different sides of NWx (Xy_k kap_l + Xy_l kap_k), NWx = Nx - dx NQx
// and the same with x and y exchanged (Wy, Uy, Vy, Gy).
struct AggState {
    double Px[3], Qx[3], Sx[2], Py[3], Qy[3], Sy[2], SK[2];
    double C1, CQ1, C2, CQ2;
    double Wx[2], Ux[2], Vx[2], Gx;
    double Wy[2], Uy[2], Vy[2], Gy;
};
struct AggConst { double ex, ey, dx, dy, Delta, ks, kv; };
struct TGrad { double P[3], Q[3], S[2], SK[2], U[2], V[2]; };

// Classes with the pair in one child part (P, Q, discount d), one species in the other child part (S, branch factor
// e) and one on the parent side (SK): ks sat - kv vio, with the dummies' exclusions from W, U, V, G.
double agg_T(const double* P, const double* Q, double d, const double* S, double e, const double* SK, const double* W,
             const double* U, const double* V, double G, double ks, double kv, TGrad* g) {
    const double PW[3] = {P[0] - d * Q[0], P[1] - d * Q[1], P[2] - d * Q[2]};
    const double W1[2] = {e * (S[0] * SK[0] - W[0]), e * (S[1] * SK[1] - W[1])};
    const double sat = PW[0] * W1[1] + PW[1] * W1[0];
    const double cross = S[0] * SK[1] + S[1] * SK[0];
    const double vio = e * (PW[2] * cross - U[0] * SK[1] - V[0] * S[1] - S[0] * V[1] - U[1] * SK[0] + G);
    if (g) {
        const double gPW[3] = {ks * W1[1], ks * W1[0], -kv * e * cross};
        for (int k = 0; k < 3; ++k) { g->P[k] = gPW[k]; g->Q[k] = -d * gPW[k]; }
        const double gW1[2] = {ks * PW[1], ks * PW[0]};
        g->S[0] = gW1[0] * e * SK[0] - kv * e * (PW[2] * SK[1] - V[1]);
        g->S[1] = gW1[1] * e * SK[1] - kv * e * (PW[2] * SK[0] - V[0]);
        g->SK[0] = gW1[0] * e * S[0] - kv * e * (PW[2] * S[1] - U[1]);
        g->SK[1] = gW1[1] * e * S[1] - kv * e * (PW[2] * S[0] - U[0]);
        g->U[0] = kv * e * SK[1]; g->U[1] = kv * e * SK[0];
        g->V[0] = kv * e * S[1];  g->V[1] = kv * e * S[0];
    }
    return ks * sat - kv * vio;
}

// The anchor's ks sat - kv vio; gx, gy: the derivatives of its two agg_T terms (pair in x; pair in y).
double agg_F(const AggState& a, const AggConst& c, TGrad* gx, TGrad* gy) {
    const double satB = a.Px[0] * a.Py[1] + a.Px[1] * a.Py[0] - c.Delta * (a.Qx[0] * a.Qy[1] + a.Qx[1] * a.Qy[0]);
    const double vioB = (a.Px[2] * a.Py[2] - a.C1 + a.C2) - c.Delta * (a.Qx[2] * a.Qy[2] - a.CQ1 + a.CQ2);
    double total = c.ks * satB - c.kv * vioB;
    total += agg_T(a.Px, a.Qx, c.dx, a.Sy, c.ey, a.SK, a.Wx, a.Ux, a.Vx, a.Gx, c.ks, c.kv, gx);
    total += agg_T(a.Py, a.Qy, c.dy, a.Sx, c.ex, a.SK, a.Wy, a.Uy, a.Vy, a.Gy, c.ks, c.kv, gy);
    return total;
}

// Per dummy k, sums over the dummies l it pairs with, by l's side q, that give the anchor's sums after moving k:
// c1 = Nx[lk] My_l[o_l] + Ny[lk] Mx_l[o_l], cq1 likewise with NQ and MQ, nn = Nx Ny, nnq = NQx NQy,
// aXx = NWx Xy_l, aKx = NWx kap_l, gx = NWx (Xy_k kap_l + Xy_l kap_k), and aXy, aKy, gy with x and y exchanged.
struct FAcc { double c1[2], cq1[2], nn[2], nnq[2], aXx[2], aKx[2], gx[2], aXy[2], aKy[2], gy[2]; };

constexpr int kV = 10;   // per pass node: S0 S1 R0 R1 P0 P1 P2 Q0 Q1 Q2 (P/Q: pairs on side 0, side 1, across)

// score_moves: pass node i of a tree (P, and V, doff: the tree's) from its children, as step 1 of tree_pass computes
// it, with its dummy entries de[doff[i] .. doff[i + 1]) already laid out (j, sa, sb) and overwritten in place
void pass_node(const WGdlScorer::PNode* P, int i, double* V, const int* doff, DEnt* de,
               const std::pair<int, double>* ssr, const int8_t* pr, const int8_t* pd) {
    const WGdlScorer::PNode& nd = P[i];
    double* x = &V[static_cast<size_t>(kV) * i];
    if (nd.a < 0) {
        std::fill_n(x, kV, 0.0);
        if (nd.kind == 1) {
            const double z = pr[nd.unit] == 0 ? 1.0 : 0.0;
            x[0] = x[2] = nd.w * z;
            x[1] = x[3] = nd.w * (1 - z);
        } else if (nd.kind == 2) {
            x[pd[nd.unit]] = nd.w;
            DEnt& en = de[doff[i]];
            en.X = nd.w;
            en.M[0] = en.M[1] = en.MQ[0] = en.MQ[1] = 0;
        }
        return;
    }
    const int ia = nd.a, ib = nd.b;
    const double ea = P[ia].e, eb = P[ib].e, da = P[ia].d, db = P[ib].d;
    const double* xa = &V[static_cast<size_t>(kV) * ia];
    const double* xb = &V[static_cast<size_t>(kV) * ib];
    const double Aa[2] = {ea * xa[0], ea * xa[1]}, Ab[2] = {eb * xb[0], eb * xb[1]};
    double o[3] = {Aa[0] * Ab[0], Aa[1] * Ab[1], Aa[0] * Ab[1] + Aa[1] * Ab[0]};
    for (int e = doff[i]; e < doff[i + 1]; ++e) {
        DEnt& en = de[e];
        const int sa = en.sa, sb = en.sb;
        const double Xa = sa >= 0 ? ea * de[sa].X : 0.0, Xb = sb >= 0 ? eb * de[sb].X : 0.0;
        const int sd = pd[en.j];
        if (sa >= 0 && sb >= 0) o[sd] -= Xa * Xb;
        en.X = Xa + Xb;
        for (int q = 0; q < 2; ++q) {
            const double own = Xa * (Ab[q] - (sd == q ? Xb : 0.0)) + Xb * (Aa[q] - (sd == q ? Xa : 0.0));
            en.M[q] = (sa >= 0 ? de[sa].M[q] : 0.0) + (sb >= 0 ? de[sb].M[q] : 0.0) + own;
            en.MQ[q] = (sa >= 0 ? da * de[sa].MQ[q] : 0.0) + (sb >= 0 ? db * de[sb].MQ[q] : 0.0) + own;
        }
    }
    for (int k = nd.ss0; k < nd.ss1; ++k) {
        const double c = ssr[k].second, z = pr[ssr[k].first] == 0 ? 1.0 : 0.0;
        o[0] -= c * z * z;
        o[1] -= c * (1 - z) * (1 - z);
        o[2] -= 2 * c * z * (1 - z);
    }
    x[0] = Aa[0] + Ab[0];
    x[1] = Aa[1] + Ab[1];
    x[2] = ea * xa[2] + eb * xb[2];
    x[3] = ea * xa[3] + eb * xb[3];
    for (int k = 0; k < 3; ++k) {
        x[4 + k] = xa[4 + k] + xb[4 + k] + o[k];
        x[7 + k] = da * xa[7 + k] + db * xb[7 + k] + o[k];
    }
}

// compensated (Neumaier) summation: the sums see many removals and re-additions of the same terms
inline void nadd(double& s, double& c, double x) {
    const double t = s + x;
    c += std::fabs(s) >= std::fabs(x) ? (s - t) + x : (x - t) + s;
    s = t;
}

}  // namespace

struct WGdlScorer::Scratch {
    std::vector<int> pbase;                    // per cluster of the tree: first pass node
    std::vector<double> V, A;                  // values and adjoints per pass node (kV each)
    std::vector<int> doff;                     // per pass node: its dummy entries de[doff[i] .. doff[i+1])
    std::vector<DEnt> de;
    std::vector<double> dA;                    // adjoints per entry: M0 M1 MQ0 MQ1
    std::vector<double> tk, atk;               // parent-side real singles per tree node (2 each) and adjoints
    std::vector<double> Wn;                    // nesting-node weights of the current cluster
    std::vector<DLoc> dl;                      // the current anchor's dummies, pairs and per-dummy flip sums
    std::vector<PLoc> plx, ply;
    std::vector<FAcc> fa;
    std::vector<int> loc;                      // top-level dummy -> local index at the current anchor (-1)
    const DEnt* deb = nullptr;                 // anchor_state: the entries' base, and its results
    AggState st;
    AggConst c;
    // setup: per pass node, the nesting nodes' plain single sums (Y), the dummies' weighted single sums (X) and the
    // pair sums of two dummies (N); per tree node, the nesting nodes' parent-side single sums (Q, a range in qe)
    std::vector<int> yoff, xoff, noff, qse;
    std::vector<std::pair<int, double>> ye, xe, qe, tmp;
    std::vector<WGdlScorer::NPair> ne, ntmp;
    std::vector<double> dense;
    // plan_tree: per tree node, its unit code, its pass node in the current cluster's pass, its children's pass nodes
    // in its own cluster's pass (speciation nodes), its path entry, a mark, and per cluster pass node a weighted sum
    std::vector<int> code, pidx, chidx, kidx;
    std::vector<char> mark;
    std::vector<double> ws;
};

struct WGdlScorer::TreePlan {
    std::vector<PNode> pn;
    std::vector<std::pair<int, double>> ss;     // ss0, ss1 index this list
    std::vector<KEnt> ke;
    std::vector<AEnt> ae;                       // ai: index into kept
    std::vector<int> kept;                      // the scored anchors' nodes, ascending
};

WGdlScorer::WGdlScorer(const GdlData& d, const WGdlGeometry& g) : d_(d), g_(g) {}

WGdlScorer::~WGdlScorer() {
    for (Scratch* s : scratch_) delete s;
}

void WGdlScorer::set_dummy_gamma(double gamma) {
    if (gamma != 0) throw std::runtime_error("weighted GDL mode: --dummy-gamma is not supported");
}

void WGdlScorer::setup(const Subproblem& sp, const DummyPool& pool) { setup_from(sp, pool, nullptr); }

std::unique_ptr<IScorer> WGdlScorer::child_stub() const {   // what setup_child reads
    auto s = std::make_unique<WGdlScorer>(d_, g_);
    s->pool_ = pool_;
    s->tp_ = tp_;
    s->an_ = an_;
    return s;
}

void WGdlScorer::setup_child(const Subproblem& child, const IScorer& parent, int) {
    const auto* p = dynamic_cast<const WGdlScorer*>(&parent);
    if (!p || !p->pool_) throw std::logic_error("WGdlScorer::setup_child: parent is not a set-up WGdlScorer");
    tp_ = tp_ ? tp_ : p->tp_;
    setup_from(child, *p->pool_, &p->an_);
}

void WGdlScorer::set_partition(const std::vector<int8_t>& part_r, const std::vector<int8_t>& part_d) {
    pr_ = part_r;
    pd_ = part_d;
}

void WGdlScorer::setup_from(const Subproblem& sp, const DummyPool& pool, const std::vector<int>* candidates) {
    pool_ = &pool;
    const int n = d_.n, Dm = static_cast<int>(sp.dummies.size());
    reals_ = sp.reals;
    pr_.assign(reals_.size(), 0);
    pd_.assign(Dm, 0);
    GdlActivation act = gdl_activate(d_, sp, pool, candidates, tp_);
    an_ = act.anchors;
    woff_ = act.woff;
    w_ = std::move(act.w);
    nest_of_ = act.nest_of;
    nest_top_ = act.nest_top;
    NN_ = static_cast<int>(act.nest_top.size());
    runit_.assign(n, -1);
    dunit_.assign(n, -1);
    for (size_t i = 0; i < reals_.size(); ++i) runit_[reals_[i]] = static_cast<int>(i);
    for (int s = 0; s < n; ++s) if (nest_of_[s] >= 0) dunit_[s] = act.nest_top[nest_of_[s]];
    aslot_.assign(d_.anchors(), -1);
    scale_ = 0;
    for (size_t a = 0; a < an_.size(); ++a) {
        aslot_[an_[a]] = static_cast<int>(a);
        const double u = act.units[a];
        scale_ += d_.mult[an_[a]] * u * u * u * u / 24;
    }
    scale_ = std::max(scale_, 1.0);
    // the kept anchors' speciation nodes, by tree
    std::vector<int> nodes;
    for (int u : an_)
        for (int e = g_.anode_off[u]; e < g_.anode_off[u + 1]; ++e) nodes.push_back(g_.anode[e]);
    std::sort(nodes.begin(), nodes.end());
    trees_.clear();
    toff_.assign(1, 0);
    anodes_.clear();
    for (int v : nodes) {
        const int g = static_cast<int>(std::upper_bound(g_.tree_off.begin(), g_.tree_off.end(), v) - g_.tree_off.begin()) - 1;
        if (trees_.empty() || trees_.back() != g) {
            if (!trees_.empty()) toff_.push_back(static_cast<int>(anodes_.size()));
            trees_.push_back(g);
        }
        anodes_.push_back(v);
    }
    if (!trees_.empty()) toff_.push_back(static_cast<int>(anodes_.size()));
    ensure_scratch();
    // the contracted passes; keep the trees and anchors that are scored
    {
        const int T = static_cast<int>(trees_.size());
        std::vector<TreePlan> plans(T);
        auto work = [&](int t, int slot) { plan_tree(t, *scratch_[slot], plans[t]); };
        if (tp_ && T > 1) tp_->parallel_for(T, work);
        else for (int t = 0; t < T; ++t) work(t, 0);
        std::vector<int> trees2;
        std::vector<int> toff2{0}, anodes2;
        pn_.clear(); ke_.clear(); ae_.clear(); ssr_.clear();
        pn_off_.assign(1, 0); ke_off_.assign(1, 0); ae_off_.assign(1, 0);
        for (int t = 0; t < T; ++t) {
            TreePlan& P = plans[t];
            if (P.kept.empty()) continue;
            trees2.push_back(trees_[t]);
            const int a0 = static_cast<int>(anodes2.size()), s0 = static_cast<int>(ssr_.size());
            anodes2.insert(anodes2.end(), P.kept.begin(), P.kept.end());
            toff2.push_back(static_cast<int>(anodes2.size()));
            for (PNode& nd : P.pn) if (nd.a >= 0) { nd.ss0 += s0; nd.ss1 += s0; }
            for (AEnt& a : P.ae) a.ai += a0;
            pn_.insert(pn_.end(), P.pn.begin(), P.pn.end());
            ssr_.insert(ssr_.end(), P.ss.begin(), P.ss.end());
            ke_.insert(ke_.end(), P.ke.begin(), P.ke.end());
            ae_.insert(ae_.end(), P.ae.begin(), P.ae.end());
            pn_off_.push_back(static_cast<int>(pn_.size()));
            ke_off_.push_back(static_cast<int>(ke_.size()));
            ae_off_.push_back(static_cast<int>(ae_.size()));
        }
        trees_ = std::move(trees2);
        toff_ = std::move(toff2);
        anodes_ = std::move(anodes2);
    }
    // the dummies' constants per scored anchor
    koff_.assign(1, 0);
    nxoff_.assign(1, 0);
    nyoff_.assign(1, 0);
    kap_.clear();
    npx_.clear();
    npy_.clear();
    if (Dm > 0) {
        const int T = static_cast<int>(trees_.size());
        std::vector<std::vector<std::pair<int, double>>> c_kap(T);
        std::vector<std::vector<NPair>> c_nx(T), c_ny(T);
        std::vector<std::vector<int>> c_ko(T), c_xo(T), c_yo(T);
        auto work = [&](int t, int slot) {
            Scratch& S = *scratch_[slot];
            dummy_constants(t, S, c_kap[t], c_nx[t], c_ny[t], c_ko[t], c_xo[t], c_yo[t]);
        };
        if (tp_ && T > 1) tp_->parallel_for(T, work);
        else for (int t = 0; t < T; ++t) work(t, 0);
        for (int t = 0; t < T; ++t) {
            // c_ko etc. hold per active node the end offsets within the tree's lists
            const int kb = static_cast<int>(kap_.size()), xb = static_cast<int>(npx_.size()), yb = static_cast<int>(npy_.size());
            for (size_t i = 0; i < c_ko[t].size(); ++i) {
                koff_.push_back(kb + c_ko[t][i]);
                nxoff_.push_back(xb + c_xo[t][i]);
                nyoff_.push_back(yb + c_yo[t][i]);
            }
            kap_.insert(kap_.end(), c_kap[t].begin(), c_kap[t].end());
            npx_.insert(npx_.end(), c_nx[t].begin(), c_nx[t].end());
            npy_.insert(npy_.end(), c_ny[t].begin(), c_ny[t].end());
        }
    } else {
        koff_.assign(anodes_.size() + 1, 0);
        nxoff_.assign(anodes_.size() + 1, 0);
        nyoff_.assign(anodes_.size() + 1, 0);
    }
}

void WGdlScorer::ensure_scratch() {
    const int slots = tp_ ? tp_->threads() : 1;
    while (static_cast<int>(scratch_.size()) < slots) scratch_.push_back(new Scratch());
}

namespace {

// merge two lists sorted by key: out gets (key, fa * a + fb * b)
void merge_scaled(const std::pair<int, double>* a, const std::pair<int, double>* ae, double fa,
                  const std::pair<int, double>* b, const std::pair<int, double>* be, double fb,
                  std::vector<std::pair<int, double>>& out) {
    while (a < ae || b < be) {
        if (b == be || (a < ae && a->first < b->first)) { out.push_back({a->first, fa * a->second}); ++a; }
        else if (a == ae || b->first < a->first) { out.push_back({b->first, fb * b->second}); ++b; }
        else { out.push_back({a->first, fa * a->second + fb * b->second}); ++a; ++b; }
    }
}

}  // namespace

// The dummies' constants of tree trees_[t]: per active node v (in order), the parent-side single sums of each dummy
// (kappa: its species weighted by v's locus-aware weights, divided by their copies in their own sibling part,
// discounted by length to v) and, for its child parts, the pair sums between the leaves of two dummies.
void WGdlScorer::dummy_constants(int t, Scratch& S, std::vector<std::pair<int, double>>& kap, std::vector<NPair>& nx,
                                 std::vector<NPair>& ny, std::vector<int>& ko, std::vector<int>& xo, std::vector<int>& yo) const {
    const WGdlGeometry& G = g_;
    const int g = trees_[t], off = G.tree_off[g], end = G.tree_off[g + 1], nt = end - off;
    const int cf = G.cfirst[g], cl = G.cfirst[g + 1], Dm = dummies();
    // only the paths from the root to the scored anchors and the clusters of their speciation nodes are needed
    S.mark.assign(nt, 0);
    for (int ai = toff_[t]; ai < toff_[t + 1]; ++ai)
        for (int u = anodes_[ai]; u >= 0 && !S.mark[u - off]; u = G.parent[u]) S.mark[u - off] = 1;
    std::vector<char> need(cl - cf, 0);
    for (int v = off; v < end; ++v) if (S.mark[v - off] && G.spec[v]) need[G.cluster[v] - cf] = 1;
    std::vector<int> cslot(cl - cf, -1);
    for (int ai = toff_[t]; ai < toff_[t + 1]; ++ai) cslot[G.cluster[anodes_[ai]] - cf] = aslot_[G.anchor[anodes_[ai]]];
    S.pbase.resize(cl - cf + 1);
    int total = 0;
    for (int C = cf; C < cl; ++C) { S.pbase[C - cf] = total; if (need[C - cf]) total += G.size[G.ctop[C]]; }
    S.pbase[cl - cf] = total;
    S.yoff.assign(total + 1, 0);
    S.xoff.assign(total + 1, 0);
    S.noff.assign(total + 1, 0);
    S.ye.clear(); S.xe.clear(); S.ne.clear();
    if (static_cast<int>(S.Wn.size()) < NN_) S.Wn.assign(NN_, 0.0);
    if (static_cast<int>(S.dense.size()) < Dm) S.dense.assign(Dm, 0.0);
    auto pidx = [&](int C, int v) { return S.pbase[C - cf] + (v - G.first(G.ctop[C])); };
    for (int C = cf; C < cl; ++C) {
        if (!need[C - cf]) continue;
        const int top = G.ctop[C], f = G.first(top), pb = S.pbase[C - cf];
        const size_t lo = G.lam_off[C];
        const int slot = cslot[C - cf];         // the cluster's dummy weights (see plan_tree)
        const bool act = slot >= 0;
        if (act) for (int e = woff_[slot]; e < woff_[slot + 1]; ++e) S.Wn[w_[e].first] = w_[e].second;
        for (int v = f; v <= top; ++v) {
            const int i = pb + (v - f);
            S.yoff[i] = static_cast<int>(S.ye.size());
            S.xoff[i] = static_cast<int>(S.xe.size());
            S.noff[i] = static_cast<int>(S.ne.size());
            if (G.leaf(v)) {
                const int sp = G.species[v];
                if (dunit_[sp] < 0) continue;
                const double lam = G.lam[lo + (v - f)];
                S.ye.push_back({nest_of_[sp], lam});
                if (act) S.xe.push_back({dunit_[sp], lam * S.Wn[nest_of_[sp]]});
                continue;
            }
            const int a = G.c0[v], b = G.c1[v], ia = pb + (a - f), ib = pb + (b - f);
            const double ea = G.e[a], eb = G.e[b], da = G.d[a], db = G.d[b];
            S.tmp.clear();
            merge_scaled(S.ye.data() + S.yoff[ia], S.ye.data() + S.yoff[ia + 1], ea,
                         S.ye.data() + S.yoff[ib], S.ye.data() + S.yoff[ib + 1], eb, S.tmp);
            S.ye.insert(S.ye.end(), S.tmp.begin(), S.tmp.end());
            if (!act) continue;
            S.tmp.clear();
            merge_scaled(S.xe.data() + S.xoff[ia], S.xe.data() + S.xoff[ia + 1], ea,
                         S.xe.data() + S.xoff[ib], S.xe.data() + S.xoff[ib + 1], eb, S.tmp);
            // pairs of two dummies with their LCA here, then the children's pair sums
            S.ntmp.clear();
            for (int p = S.xoff[ia]; p < S.xoff[ia + 1]; ++p)
                for (int q = S.xoff[ib]; q < S.xoff[ib + 1]; ++q) {
                    const int j = S.xe[p].first, k = S.xe[q].first;
                    if (j == k) continue;
                    const double own = ea * S.xe[p].second * eb * S.xe[q].second;
                    S.ntmp.push_back({std::min(j, k), std::max(j, k), own, own});
                }
            auto less = [](const NPair& x, const NPair& y) { return x.j != y.j ? x.j < y.j : x.k < y.k; };
            std::sort(S.ntmp.begin(), S.ntmp.end(), less);
            S.xe.insert(S.xe.end(), S.tmp.begin(), S.tmp.end());
            // merge the new pairs with the children's (sorted) pair sums, adding equal pairs
            {
                size_t o = 0;
                int p = S.noff[ia], q = S.noff[ib];
                const int pe = S.noff[ia + 1], qe = S.noff[ib + 1];
                const size_t base = S.ne.size();
                auto add = [&](const NPair& x) {
                    if (S.ne.size() > base && S.ne.back().j == x.j && S.ne.back().k == x.k) {
                        S.ne.back().N += x.N;
                        S.ne.back().NQ += x.NQ;
                    } else {
                        S.ne.push_back(x);
                    }
                };
                while (o < S.ntmp.size() || p < pe || q < qe) {
                    // the smallest of the three heads (ties: the new pair, then a's, then b's)
                    int which = -1;
                    const NPair* best = nullptr;
                    if (o < S.ntmp.size()) { best = &S.ntmp[o]; which = 0; }
                    if (p < pe && (!best || less(S.ne[p], *best))) { best = &S.ne[p]; which = 1; }
                    if (q < qe && (!best || less(S.ne[q], *best))) { best = &S.ne[q]; which = 2; }
                    NPair x = *best;
                    if (which == 0) ++o;
                    else if (which == 1) { x.NQ *= da; ++p; }
                    else { x.NQ *= db; ++q; }
                    add(x);
                }
            }
        }
        if (act) for (int e = woff_[slot]; e < woff_[slot + 1]; ++e) S.Wn[w_[e].first] = 0;
    }
    S.yoff[total] = static_cast<int>(S.ye.size());
    S.xoff[total] = static_cast<int>(S.xe.size());
    S.noff[total] = static_cast<int>(S.ne.size());
    // the nesting nodes' parent-side single sums, top down along the paths
    S.qse.assign(2 * static_cast<size_t>(nt), 0);
    S.qe.clear();
    for (int v = end - 1; v >= off; --v) {
        if (G.leaf(v) || !S.mark[v - off]) continue;
        const int qs = S.qse[2 * (v - off)], qe = S.qse[2 * (v - off) + 1];
        for (int side = 0; side < 2; ++side) {
            const int c = side == 0 ? G.c0[v] : G.c1[v], sib = side == 0 ? G.c1[v] : G.c0[v];
            if (!S.mark[c - off]) continue;
            S.tmp.clear();
            if (G.spec[v]) {
                const int i = pidx(G.cluster[v], sib);
                merge_scaled(S.qe.data() + qs, S.qe.data() + qe, G.e[c], S.ye.data() + S.yoff[i], S.ye.data() + S.yoff[i + 1],
                             G.e[c] * G.e[sib], S.tmp);
            } else {
                for (int p = qs; p < qe; ++p) S.tmp.push_back({S.qe[p].first, G.e[c] * S.qe[p].second});
            }
            S.qse[2 * (c - off)] = static_cast<int>(S.qe.size());
            S.qe.insert(S.qe.end(), S.tmp.begin(), S.tmp.end());
            S.qse[2 * (c - off) + 1] = static_cast<int>(S.qe.size());
        }
    }
    // per active node
    ko.clear(); xo.clear(); yo.clear(); kap.clear(); nx.clear(); ny.clear();
    for (int ai = toff_[t]; ai < toff_[t + 1]; ++ai) {
        const int v = anodes_[ai], C = G.cluster[v], slot = aslot_[G.anchor[v]];
        for (int e = woff_[slot]; e < woff_[slot + 1]; ++e) S.Wn[w_[e].first] = w_[e].second;
        std::vector<int> used;
        for (int p = S.qse[2 * (v - off)]; p < S.qse[2 * (v - off) + 1]; ++p) {
            const int eta = S.qe[p].first, j = nest_top_[eta];
            if (S.dense[j] == 0) used.push_back(j);
            S.dense[j] += S.Wn[eta] * S.qe[p].second;
        }
        for (int e = woff_[slot]; e < woff_[slot + 1]; ++e) S.Wn[w_[e].first] = 0;
        std::sort(used.begin(), used.end());
        for (int j : used) {
            if (S.dense[j] != 0) kap.push_back({j, S.dense[j]});
            S.dense[j] = 0;
        }
        const int ix = pidx(C, G.c0[v]), iy = pidx(C, G.c1[v]);
        nx.insert(nx.end(), S.ne.begin() + S.noff[ix], S.ne.begin() + S.noff[ix + 1]);
        ny.insert(ny.end(), S.ne.begin() + S.noff[iy], S.ne.begin() + S.noff[iy + 1]);
        ko.push_back(static_cast<int>(kap.size()));
        xo.push_back(static_cast<int>(nx.size()));
        yo.push_back(static_cast<int>(ny.size()));
    }
}

// The contracted passes of tree trees_[t] (see the class comment). A node's unit code: a real unit r, R + j for dummy
// j, kEmpty for a subtree without a unit's leaf, kMixed for two or more units.
void WGdlScorer::plan_tree(int t, Scratch& S, TreePlan& out) const {
    constexpr int kMixed = -1, kEmpty = -2;
    const WGdlGeometry& G = g_;
    const int g = trees_[t], off = G.tree_off[g], end = G.tree_off[g + 1], nt = end - off, R = reals();
    const int root = end - 1;
    out = TreePlan();
    S.code.resize(nt);
    for (int v = off; v < end; ++v) {
        int c;
        if (G.leaf(v)) {
            const int sp = G.species[v];
            c = runit_[sp] >= 0 ? runit_[sp] : dunit_[sp] >= 0 ? R + dunit_[sp] : kEmpty;
        } else {
            const int a = S.code[G.c0[v] - off], b = S.code[G.c1[v] - off];
            c = a == b ? a : a == kEmpty ? b : b == kEmpty ? a : kMixed;
        }
        S.code[v - off] = c;
    }
    auto code = [&](int v) { return S.code[v - off]; };
    for (int ai = toff_[t]; ai < toff_[t + 1]; ++ai) {
        const int v = anodes_[ai];
        if (code(G.c0[v]) == kMixed || code(G.c1[v]) == kMixed) out.kept.push_back(v);
    }
    if (out.kept.empty()) return;
    // the paths from the root to the scored anchors; their speciation nodes' clusters get passes
    S.mark.assign(nt, 0);
    for (int v : out.kept)
        for (int u = v; u >= 0 && !S.mark[u - off]; u = G.parent[u]) S.mark[u - off] = 1;
    const int cf = G.cfirst[g], cl = G.cfirst[g + 1];
    std::vector<char> need(cl - cf, 0);
    for (int v = off; v < end; ++v) if (S.mark[v - off] && G.spec[v]) need[G.cluster[v] - cf] = 1;
    // A cluster's dummy weights: every anchor of a cluster sees the same species (a node's parts are disjoint, and its
    // child parts and parent side together are its parent's), so all have the same weights; they are taken from a
    // scored anchor of the cluster. A cluster without one is only on a path to a scored anchor below it: its pass
    // gives sibling parts' real single sums (KEnt), and its dummies count as having no weight (kind 3).
    std::vector<int> cslot(cl - cf, -1);
    for (int v : out.kept) cslot[G.cluster[v] - cf] = aslot_[G.anchor[v]];
    // the passes
    if (static_cast<int>(S.Wn.size()) < NN_) S.Wn.assign(NN_, 0.0);
    S.pidx.assign(nt, -1);
    S.chidx.assign(2 * static_cast<size_t>(nt), -1);
    for (int C = cf; C < cl; ++C) {
        if (!need[C - cf]) continue;
        const int top = G.ctop[C], f = G.first(top);
        const size_t lo = G.lam_off[C];
        const int slot = cslot[C - cf];
        const bool act = slot >= 0;
        if (act) for (int e = woff_[slot]; e < woff_[slot + 1]; ++e) S.Wn[w_[e].first] = w_[e].second;
        S.ws.resize(G.size[top]);
        for (int v = f; v <= top; ++v) {
            const int cv = code(v);
            double w = 0;
            if (G.leaf(v)) {
                const int sp = G.species[v];
                const double lam = G.lam[lo + (v - f)];
                if (runit_[sp] >= 0) w = lam;
                else if (act && dunit_[sp] >= 0) w = lam * S.Wn[nest_of_[sp]];
            } else if (cv != kMixed) {
                w = G.e[G.c0[v]] * S.ws[G.c0[v] - f] + G.e[G.c1[v]] * S.ws[G.c1[v] - f];
            }
            S.ws[v - f] = w;
            if (v != top && code(G.parent[v]) != kMixed) continue;    // inside a contracted subtree
            PNode nd{-1, -1, 3, -1, 0, 0, G.e[v], G.d[v], w};
            if (cv != kMixed) {
                if (cv >= R) { if (act) { nd.kind = 2; nd.unit = cv - R; } }
                else if (cv >= 0) { nd.kind = 1; nd.unit = cv; }
            } else {
                nd.kind = 0;
                nd.a = S.pidx[G.c0[v] - off];
                nd.b = S.pidx[G.c1[v] - off];
                nd.w = 0;
                nd.ss0 = static_cast<int>(out.ss.size());
                for (int k = G.ss_off[v]; k < G.ss_off[v + 1]; ++k) {
                    const int l = G.ss_leaf[k], r = runit_[G.species[l]];
                    if (r < 0) continue;
                    const double lam = G.lam[lo + (l - f)];
                    out.ss.push_back({r, lam * lam * G.ss_w[k]});
                }
                nd.ss1 = static_cast<int>(out.ss.size());
                if (G.cluster[v] == C) {
                    S.chidx[2 * (v - off)] = nd.a;
                    S.chidx[2 * (v - off) + 1] = nd.b;
                }
            }
            S.pidx[v - off] = static_cast<int>(out.pn.size());
            out.pn.push_back(nd);
        }
        if (act) for (int e = woff_[slot]; e < woff_[slot + 1]; ++e) S.Wn[w_[e].first] = 0;
    }
    // the path entries, top down
    S.kidx.assign(nt, -1);
    for (int v = root; v >= off; --v) {
        if (!S.mark[v - off]) continue;
        KEnt k{-1, -1, 0, 0};
        if (v != root) {
            const int p = G.parent[v], side = G.c0[p] == v ? 0 : 1, sib = side == 0 ? G.c1[p] : G.c0[p];
            k.parent = S.kidx[p - off];
            k.ec = G.e[v];
            if (G.spec[p]) {
                k.sib = S.chidx[2 * (p - off) + (1 - side)];
                k.es = G.e[sib];
                if (k.sib < 0) throw std::logic_error("WGdlScorer: a path's sibling has no pass node");
            }
        }
        S.kidx[v - off] = static_cast<int>(out.ke.size());
        out.ke.push_back(k);
    }
    for (size_t i = 0; i < out.kept.size(); ++i) {
        const int v = out.kept[i], x = G.c0[v], y = G.c1[v];
        AEnt a{S.chidx[2 * (v - off)], S.chidx[2 * (v - off) + 1], S.kidx[v - off], static_cast<int>(i),
               G.e[x], G.e[y], G.d[x], G.d[y], v == root ? G.d_root[g] : G.d[x] * G.d[y]};
        if (a.ix < 0 || a.iy < 0) throw std::logic_error("WGdlScorer: a scored anchor has no pass nodes");
        out.ae.push_back(a);
    }
}

// An anchor's state (S.st, S.c, the dummies present S.dl and their pairs S.plx, S.ply) from its children's pass values
// vx, vy and dummy entries S.deb[xr[0] .. xr[1]) and S.deb[yr[0] .. yr[1]), with parent-side real singles tkp and the
// dummies' sides pd. S.loc must hold -1 for every dummy (and does again on return).
void WGdlScorer::anchor_state(int e, const double* vx, const double* vy, const int* xr, const int* yr, const double* tkp,
                              const int8_t* pd, double ks, double kv, Scratch& S) const {
    const AEnt& an = ae_[e];
    const int ai = an.ai;
    const int big = std::numeric_limits<int>::max();
    const DEnt* de = S.deb;
    S.c = AggConst{an.ex, an.ey, an.dx, an.dy, an.Delta, ks, kv};
    const AggConst& c = S.c;
    AggState& st = S.st;
    for (int k = 0; k < 3; ++k) { st.Px[k] = vx[4 + k]; st.Qx[k] = vx[7 + k]; st.Py[k] = vy[4 + k]; st.Qy[k] = vy[7 + k]; }
    for (int p = 0; p < 2; ++p) {
        st.Sx[p] = vx[p]; st.Sy[p] = vy[p]; st.SK[p] = tkp[p];
        st.Wx[p] = st.Ux[p] = st.Vx[p] = st.Wy[p] = st.Uy[p] = st.Vy[p] = 0;
    }
    st.C1 = st.CQ1 = st.C2 = st.CQ2 = st.Gx = st.Gy = 0;
    // the dummies present: in x's list, y's list, or on the parent side
    std::vector<DLoc>& dl = S.dl;
    dl.clear();
    {
        int p = xr[0], q = yr[0], r = koff_[ai];
        const int pe = xr[1], qe = yr[1], re = koff_[ai + 1];
        while (p < pe || q < qe || r < re) {
            const int j = std::min({p < pe ? de[p].j : big, q < qe ? de[q].j : big, r < re ? kap_[r].first : big});
            DLoc d{j, -1, -1, pd[j], 0, 0, 0, {0, 0}, {0, 0}, {0, 0}, {0, 0}};
            if (p < pe && de[p].j == j) {
                const DEnt& en = de[p];
                d.exi = p;
                d.Xx = en.X;
                for (int s2 = 0; s2 < 2; ++s2) { d.Mx[s2] = en.M[s2]; d.MQx[s2] = en.MQ[s2]; }
                ++p;
            }
            if (q < qe && de[q].j == j) {
                const DEnt& en = de[q];
                d.eyi = q;
                d.Xy = en.X;
                for (int s2 = 0; s2 < 2; ++s2) { d.My[s2] = en.M[s2]; d.MQy[s2] = en.MQ[s2]; }
                ++q;
            }
            if (r < re && kap_[r].first == j) { d.kap = kap_[r].second; ++r; }
            S.loc[j] = static_cast<int>(dl.size());
            dl.push_back(d);
        }
    }
    S.plx.clear();
    S.ply.clear();
    for (int e2 = nxoff_[ai]; e2 < nxoff_[ai + 1]; ++e2) {
        const NPair& np2 = npx_[e2];
        const int k = S.loc[np2.j], l = S.loc[np2.k];
        if (k >= 0 && l >= 0) S.plx.push_back({k, l, np2.N, np2.NQ});
    }
    for (int e2 = nyoff_[ai]; e2 < nyoff_[ai + 1]; ++e2) {
        const NPair& np2 = npy_[e2];
        const int k = S.loc[np2.j], l = S.loc[np2.k];
        if (k >= 0 && l >= 0) S.ply.push_back({k, l, np2.N, np2.NQ});
    }
    for (const DLoc& d : dl) S.loc[d.j] = -1;
    // the sums over the dummies
    for (const DLoc& d : dl) {
        const int s = d.s, o = 1 - s;
        st.SK[s] += d.kap;
        st.C1 += d.Mx[o] * d.My[o];
        st.CQ1 += d.MQx[o] * d.MQy[o];
        st.Wx[s] += d.Xy * d.kap;
        st.Wy[s] += d.Xx * d.kap;
        const double mwx = d.Mx[o] - c.dx * d.MQx[o], mwy = d.My[o] - c.dy * d.MQy[o];
        st.Ux[s] += mwx * d.Xy; st.Vx[s] += mwx * d.kap;
        st.Uy[s] += mwy * d.Xx; st.Vy[s] += mwy * d.kap;
    }
    for (const PLoc& pp : S.plx) {
        const DLoc &a = dl[pp.k], &b = dl[pp.l];
        if (a.s != b.s) st.Gx += (pp.N - c.dx * pp.NQ) * (a.Xy * b.kap + b.Xy * a.kap);
    }
    for (const PLoc& pp : S.ply) {
        const DLoc &a = dl[pp.k], &b = dl[pp.l];
        if (a.s != b.s) st.Gy += (pp.N - c.dy * pp.NQ) * (a.Xx * b.kap + b.Xx * a.kap);
    }
    {
        size_t u = 0, w = 0;
        while (u < S.plx.size() && w < S.ply.size()) {
            const PLoc &px = S.plx[u], &py = S.ply[w];
            if (px.k != py.k ? px.k < py.k : px.l < py.l) { ++u; continue; }
            if (px.k != py.k ? py.k < px.k : py.l < px.l) { ++w; continue; }
            if (dl[px.k].s != dl[px.l].s) { st.C2 += px.N * py.N; st.CQ2 += px.NQ * py.NQ; }
            ++u; ++w;
        }
    }
}

// One tree's contribution to the score; with want_gains also the derivatives of the score by each real taxon's side
// indicator (dz, z = 1 on side 0) and the dummies' gains (gd).
double WGdlScorer::tree_pass(int t, bool want, double* dz, double* gd, Scratch& S) const {
    const PNode* P = pn_.data() + pn_off_[t];
    const int np = pn_off_[t + 1] - pn_off_[t];
    const KEnt* KE = ke_.data() + ke_off_[t];
    const int nk = ke_off_[t + 1] - ke_off_[t];
    const int Dm = dummies();
    const double ks = 2 - kappa_, kv = kappa_;
    S.V.resize(static_cast<size_t>(kV) * np);
    S.doff.resize(np + 1);
    S.de.clear();
    if (static_cast<int>(S.loc.size()) < Dm) S.loc.assign(Dm, -1);

    // 1. bottom-up passes, one per speciation cluster that has a scored anchor (each a contiguous range, in postorder)
    for (int i = 0; i < np; ++i) {
        const PNode& nd = P[i];
        double* x = &S.V[static_cast<size_t>(kV) * i];
        S.doff[i] = static_cast<int>(S.de.size());
        if (nd.a < 0) {
            std::fill_n(x, kV, 0.0);
            if (nd.kind == 1) {
                const double z = pr_[nd.unit] == 0 ? 1.0 : 0.0;
                x[0] = x[2] = nd.w * z;
                x[1] = x[3] = nd.w * (1 - z);
            } else if (nd.kind == 2) {
                x[pd_[nd.unit]] = nd.w;
                S.de.push_back({nd.unit, -1, -1, nd.w, {0, 0}, {0, 0}});
            }
            continue;
        }
        const int ia = nd.a, ib = nd.b;
        const double ea = P[ia].e, eb = P[ib].e, da = P[ia].d, db = P[ib].d;
        const double* xa = &S.V[static_cast<size_t>(kV) * ia];
        const double* xb = &S.V[static_cast<size_t>(kV) * ib];
        const double Aa[2] = {ea * xa[0], ea * xa[1]}, Ab[2] = {eb * xb[0], eb * xb[1]};
        double o[3] = {Aa[0] * Ab[0], Aa[1] * Ab[1], Aa[0] * Ab[1] + Aa[1] * Ab[0]};
        int pa = S.doff[ia];
        const int qa = S.doff[ia + 1];
        int pq = S.doff[ib];
        const int qb = S.doff[ib + 1];
        while (pa < qa || pq < qb) {
            const int ja = pa < qa ? S.de[pa].j : std::numeric_limits<int>::max();
            const int jb = pq < qb ? S.de[pq].j : std::numeric_limits<int>::max();
            const int j = std::min(ja, jb);
            const int sa = ja == j ? pa++ : -1, sb = jb == j ? pq++ : -1;
            const double Xa = sa >= 0 ? ea * S.de[sa].X : 0.0, Xb = sb >= 0 ? eb * S.de[sb].X : 0.0;
            const int sd = pd_[j];
            if (sa >= 0 && sb >= 0) o[sd] -= Xa * Xb;       // two leaves of one dummy
            DEnt en{j, sa, sb, Xa + Xb, {0, 0}, {0, 0}};
            for (int p = 0; p < 2; ++p) {
                const double own = Xa * (Ab[p] - (sd == p ? Xb : 0.0)) + Xb * (Aa[p] - (sd == p ? Xa : 0.0));
                en.M[p] = (sa >= 0 ? S.de[sa].M[p] : 0.0) + (sb >= 0 ? S.de[sb].M[p] : 0.0) + own;
                en.MQ[p] = (sa >= 0 ? da * S.de[sa].MQ[p] : 0.0) + (sb >= 0 ? db * S.de[sb].MQ[p] : 0.0) + own;
            }
            S.de.push_back(en);
        }
        for (int k = nd.ss0; k < nd.ss1; ++k) {              // two copies of one real taxon's species
            const double c = ssr_[k].second, z = pr_[ssr_[k].first] == 0 ? 1.0 : 0.0;
            o[0] -= c * z * z;
            o[1] -= c * (1 - z) * (1 - z);
            o[2] -= 2 * c * z * (1 - z);
        }
        x[0] = Aa[0] + Ab[0];
        x[1] = Aa[1] + Ab[1];
        x[2] = ea * xa[2] + eb * xb[2];
        x[3] = ea * xa[3] + eb * xb[3];
        for (int k = 0; k < 3; ++k) {
            x[4 + k] = xa[4 + k] + xb[4 + k] + o[k];
            x[7 + k] = da * xa[7 + k] + db * xb[7 + k] + o[k];
        }
    }
    S.doff[np] = static_cast<int>(S.de.size());

    // 2. the parent sides' real single sums, top down along the paths to the scored anchors
    S.tk.resize(2 * static_cast<size_t>(nk));
    for (int q = 0; q < nk; ++q) {
        const KEnt& k = KE[q];
        double* tq = &S.tk[2 * static_cast<size_t>(q)];
        if (k.parent < 0) { tq[0] = tq[1] = 0; continue; }
        const double* tp = &S.tk[2 * static_cast<size_t>(k.parent)];
        double add[2] = {0, 0};
        if (k.sib >= 0) {
            const double* xs = &S.V[static_cast<size_t>(kV) * k.sib];
            add[0] = k.es * xs[2];
            add[1] = k.es * xs[3];
        }
        for (int p = 0; p < 2; ++p) tq[p] = k.ec * (tp[p] + add[p]);
    }

    // 3. the anchors
    if (want) {
        S.A.assign(static_cast<size_t>(kV) * np, 0.0);
        S.dA.assign(4 * S.de.size(), 0.0);
        S.atk.assign(2 * static_cast<size_t>(nk), 0.0);
    }
    double score = 0;
    S.deb = S.de.data();
    for (int e = ae_off_[t]; e < ae_off_[t + 1]; ++e) {
        const AEnt& an = ae_[e];
        const int ix = an.ix, iy = an.iy;
        const double* vx = &S.V[static_cast<size_t>(kV) * ix];
        const double* vy = &S.V[static_cast<size_t>(kV) * iy];
        const int xr[2] = {S.doff[ix], S.doff[ix + 1]}, yr[2] = {S.doff[iy], S.doff[iy + 1]};
        anchor_state(e, vx, vy, xr, yr, &S.tk[2 * static_cast<size_t>(an.k)], pd_.data(), ks, kv, S);
        const AggConst& c = S.c;
        const AggState& st = S.st;
        std::vector<DLoc>& dl = S.dl;
        const int nd = static_cast<int>(dl.size());
        if (!want) {
            score += agg_F(st, c, nullptr, nullptr);
            continue;
        }
        TGrad tx, ty;
        const double F = agg_F(st, c, &tx, &ty);
        score += F;
        double* ax = &S.A[static_cast<size_t>(kV) * ix];
        double* ay = &S.A[static_cast<size_t>(kV) * iy];
        const double De = c.Delta;
        ax[4] += ks * st.Py[1]; ay[5] += ks * st.Px[0]; ax[5] += ks * st.Py[0]; ay[4] += ks * st.Px[1];
        ax[7] += -ks * De * st.Qy[1]; ay[8] += -ks * De * st.Qx[0]; ax[8] += -ks * De * st.Qy[0]; ay[7] += -ks * De * st.Qx[1];
        ax[6] += -kv * st.Py[2]; ay[6] += -kv * st.Px[2];
        ax[9] += kv * De * st.Qy[2]; ay[9] += kv * De * st.Qx[2];
        for (int k = 0; k < 3; ++k) { ax[4 + k] += tx.P[k]; ax[7 + k] += tx.Q[k]; ay[4 + k] += ty.P[k]; ay[7 + k] += ty.Q[k]; }
        for (int p = 0; p < 2; ++p) {
            ay[p] += tx.S[p];
            ax[p] += ty.S[p];
            S.atk[2 * static_cast<size_t>(an.k) + p] += tx.SK[p] + ty.SK[p];
        }
        for (const DLoc& d : dl) {
            const int s = d.s, o = 1 - s;
            const double ux = tx.U[s] * d.Xy + tx.V[s] * d.kap, uy = ty.U[s] * d.Xx + ty.V[s] * d.kap;
            if (d.exi >= 0) {
                double* ep = &S.dA[4 * static_cast<size_t>(d.exi)];
                ep[o] += kv * d.My[o] + ux;
                ep[2 + o] += -kv * De * d.MQy[o] - c.dx * ux;
            }
            if (d.eyi >= 0) {
                double* ep = &S.dA[4 * static_cast<size_t>(d.eyi)];
                ep[o] += kv * d.Mx[o] + uy;
                ep[2 + o] += -kv * De * d.MQx[o] - c.dy * uy;
            }
        }
        // dummy gains: the anchor's sums after moving each dummy
        std::vector<FAcc>& fa = S.fa;
        fa.assign(nd, FAcc{});
        for (const PLoc& pp : S.plx) {
            const double NW = pp.N - c.dx * pp.NQ;
            for (int r = 0; r < 2; ++r) {
                const DLoc &a = dl[r ? pp.l : pp.k], &b = dl[r ? pp.k : pp.l];
                FAcc& f = fa[r ? pp.l : pp.k];
                const int q = b.s, ob = 1 - b.s;
                f.c1[q] += pp.N * b.My[ob];
                f.cq1[q] += pp.NQ * b.MQy[ob];
                f.aXx[q] += NW * b.Xy;
                f.aKx[q] += NW * b.kap;
                f.gx[q] += NW * (a.Xy * b.kap + b.Xy * a.kap);
            }
        }
        for (const PLoc& pp : S.ply) {
            const double NW = pp.N - c.dy * pp.NQ;
            for (int r = 0; r < 2; ++r) {
                const DLoc &a = dl[r ? pp.l : pp.k], &b = dl[r ? pp.k : pp.l];
                FAcc& f = fa[r ? pp.l : pp.k];
                const int q = b.s, ob = 1 - b.s;
                f.c1[q] += pp.N * b.Mx[ob];
                f.cq1[q] += pp.NQ * b.MQx[ob];
                f.aXy[q] += NW * b.Xx;
                f.aKy[q] += NW * b.kap;
                f.gy[q] += NW * (a.Xx * b.kap + b.Xx * a.kap);
            }
        }
        {
            size_t u = 0, w = 0;
            while (u < S.plx.size() && w < S.ply.size()) {
                const PLoc &px = S.plx[u], &py = S.ply[w];
                if (px.k != py.k ? px.k < py.k : px.l < py.l) { ++u; continue; }
                if (px.k != py.k ? py.k < px.k : py.l < px.l) { ++w; continue; }
                fa[px.k].nn[dl[px.l].s] += px.N * py.N;
                fa[px.k].nnq[dl[px.l].s] += px.NQ * py.NQ;
                fa[px.l].nn[dl[px.k].s] += px.N * py.N;
                fa[px.l].nnq[dl[px.k].s] += px.NQ * py.NQ;
                ++u; ++w;
            }
        }
        for (int k = 0; k < nd; ++k) {
            const DLoc& d = dl[k];
            const FAcc& f = fa[k];
            const int s = d.s, o = 1 - s;
            AggState m = st;
            m.Sx[s] -= d.Xx; m.Sx[o] += d.Xx;
            m.Sy[s] -= d.Xy; m.Sy[o] += d.Xy;
            m.Px[s] -= d.Mx[s]; m.Px[o] += d.Mx[o]; m.Px[2] += d.Mx[s] - d.Mx[o];
            m.Qx[s] -= d.MQx[s]; m.Qx[o] += d.MQx[o]; m.Qx[2] += d.MQx[s] - d.MQx[o];
            m.Py[s] -= d.My[s]; m.Py[o] += d.My[o]; m.Py[2] += d.My[s] - d.My[o];
            m.Qy[s] -= d.MQy[s]; m.Qy[o] += d.MQy[o]; m.Qy[2] += d.MQy[s] - d.MQy[o];
            m.SK[s] -= d.kap; m.SK[o] += d.kap;
            m.C1 += f.c1[s] - f.c1[o] + f.nn[0] + f.nn[1] + d.Mx[s] * d.My[s] - d.Mx[o] * d.My[o];
            m.CQ1 += f.cq1[s] - f.cq1[o] + f.nnq[0] + f.nnq[1] + d.MQx[s] * d.MQy[s] - d.MQx[o] * d.MQy[o];
            m.C2 += f.nn[s] - f.nn[o];
            m.CQ2 += f.nnq[s] - f.nnq[o];
            m.Wx[s] -= d.Xy * d.kap; m.Wx[o] += d.Xy * d.kap;
            m.Wy[s] -= d.Xx * d.kap; m.Wy[o] += d.Xx * d.kap;
            const double mwx[2] = {d.Mx[0] - c.dx * d.MQx[0], d.Mx[1] - c.dx * d.MQx[1]};
            const double mwy[2] = {d.My[0] - c.dy * d.MQy[0], d.My[1] - c.dy * d.MQy[1]};
            m.Ux[s] += f.aXx[s] - mwx[o] * d.Xy; m.Vx[s] += f.aKx[s] - mwx[o] * d.kap;
            m.Ux[o] += mwx[s] * d.Xy - f.aXx[o]; m.Vx[o] += mwx[s] * d.kap - f.aKx[o];
            m.Uy[s] += f.aXy[s] - mwy[o] * d.Xx; m.Vy[s] += f.aKy[s] - mwy[o] * d.kap;
            m.Uy[o] += mwy[s] * d.Xx - f.aXy[o]; m.Vy[o] += mwy[s] * d.kap - f.aKy[o];
            m.Gx += f.gx[s] - f.gx[o];
            m.Gy += f.gy[s] - f.gy[o];
            gd[d.j] += agg_F(m, c, nullptr, nullptr) - F;
        }
    }
    if (!want) return score;

    // 4. adjoints of the parent sides' recursion, bottom up
    for (int q = nk - 1; q >= 0; --q) {
        const KEnt& k = KE[q];
        if (k.parent < 0) continue;
        const double* ac = &S.atk[2 * static_cast<size_t>(q)];
        double* ap = &S.atk[2 * static_cast<size_t>(k.parent)];
        for (int p = 0; p < 2; ++p) ap[p] += k.ec * ac[p];
        if (k.sib >= 0) {
            double* as = &S.A[static_cast<size_t>(kV) * k.sib];
            as[2] += k.ec * k.es * ac[0];
            as[3] += k.ec * k.es * ac[1];
        }
    }
    // 5. adjoints of the passes, top down, to the real taxa's (contracted) leaves
    for (int i = np - 1; i >= 0; --i) {
        const PNode& nd = P[i];
        const double* ax = &S.A[static_cast<size_t>(kV) * i];
        if (nd.a < 0) {
            if (nd.kind == 1) dz[nd.unit] += nd.w * (ax[0] - ax[1] + ax[2] - ax[3]);
            continue;
        }
        const int ia = nd.a, ib = nd.b;
        const double ea = P[ia].e, eb = P[ib].e, da = P[ia].d, db = P[ib].d;
        const double* xa = &S.V[static_cast<size_t>(kV) * ia];
        const double* xb = &S.V[static_cast<size_t>(kV) * ib];
        double* aa = &S.A[static_cast<size_t>(kV) * ia];
        double* ab = &S.A[static_cast<size_t>(kV) * ib];
        const double Aa[2] = {ea * xa[0], ea * xa[1]}, Ab[2] = {eb * xb[0], eb * xb[1]};
        for (int k = 0; k < 3; ++k) {
            aa[4 + k] += ax[4 + k];
            ab[4 + k] += ax[4 + k];
            aa[7 + k] += da * ax[7 + k];
            ab[7 + k] += db * ax[7 + k];
        }
        aa[2] += ea * ax[2]; aa[3] += ea * ax[3];
        ab[2] += eb * ax[2]; ab[3] += eb * ax[3];
        const double go[3] = {ax[4] + ax[7], ax[5] + ax[8], ax[6] + ax[9]};
        double gAa[2] = {ax[0], ax[1]}, gAb[2] = {ax[0], ax[1]};
        gAa[0] += go[0] * Ab[0] + go[2] * Ab[1];
        gAb[0] += go[0] * Aa[0] + go[2] * Aa[1];
        gAa[1] += go[1] * Ab[1] + go[2] * Ab[0];
        gAb[1] += go[1] * Aa[1] + go[2] * Aa[0];
        for (int k = nd.ss0; k < nd.ss1; ++k) {
            const int r = ssr_[k].first;
            const double c = ssr_[k].second, z = pr_[r] == 0 ? 1.0 : 0.0;
            dz[r] += -c * (2 * z * go[0] - 2 * (1 - z) * go[1] + 2 * (1 - 2 * z) * go[2]);
        }
        for (int e = S.doff[i]; e < S.doff[i + 1]; ++e) {
            const DEnt& en = S.de[e];
            const double* ae = &S.dA[4 * static_cast<size_t>(e)];
            const double Xa = en.sa >= 0 ? ea * S.de[en.sa].X : 0.0, Xb = en.sb >= 0 ? eb * S.de[en.sb].X : 0.0;
            for (int p = 0; p < 2; ++p) {
                const double gm = ae[p] + ae[2 + p];
                gAb[p] += gm * Xa;
                gAa[p] += gm * Xb;
            }
            if (en.sa >= 0) {
                double* as = &S.dA[4 * static_cast<size_t>(en.sa)];
                as[0] += ae[0]; as[1] += ae[1]; as[2] += da * ae[2]; as[3] += da * ae[3];
            }
            if (en.sb >= 0) {
                double* as = &S.dA[4 * static_cast<size_t>(en.sb)];
                as[0] += ae[0]; as[1] += ae[1]; as[2] += db * ae[2]; as[3] += db * ae[3];
            }
        }
        aa[0] += ea * gAa[0]; aa[1] += ea * gAa[1];
        ab[0] += eb * gAb[0]; ab[1] += eb * gAb[1];
    }
    return score;
}

double WGdlScorer::sweep(bool want, std::vector<double>* gr, std::vector<double>* gd) {
    ensure_scratch();
    const int T = static_cast<int>(trees_.size()), R = reals(), Dm = dummies();
    const int chunks = std::max(1, std::min(64, T));
    std::vector<double> c_score(chunks, 0.0);
    std::vector<double> c_dz(want ? static_cast<size_t>(chunks) * R : 0, 0.0), c_gd(want ? static_cast<size_t>(chunks) * Dm : 0, 0.0);
    auto work = [&](int c, int slot) {
        const int lo = static_cast<int>(static_cast<long>(T) * c / chunks), hi = static_cast<int>(static_cast<long>(T) * (c + 1) / chunks);
        Scratch& S = *scratch_[slot];
        double* dz = want ? c_dz.data() + static_cast<size_t>(c) * R : nullptr;
        double* g = want ? c_gd.data() + static_cast<size_t>(c) * Dm : nullptr;
        double acc = 0;
        for (int t = lo; t < hi; ++t) acc += tree_pass(t, want, dz, g, S);
        c_score[c] = acc;
    };
    if (tp_ && chunks > 1) tp_->parallel_for(chunks, work);
    else for (int c = 0; c < chunks; ++c) work(c, 0);
    double total = 0;
    for (int c = 0; c < chunks; ++c) total += c_score[c];
    if (!want) return total;
    gr->assign(R, 0.0);
    gd->assign(Dm, 0.0);
    for (int c = 0; c < chunks; ++c) {
        for (int r = 0; r < R; ++r) (*gr)[r] += c_dz[static_cast<size_t>(c) * R + r];
        for (int j = 0; j < Dm; ++j) (*gd)[j] += c_gd[static_cast<size_t>(c) * Dm + j];
    }
    for (int r = 0; r < R; ++r) (*gr)[r] *= pr_[r] == 0 ? -1.0 : 1.0;   // moving from side 0 lowers z by 1
    return total;
}

double WGdlScorer::score() { return sweep(false, nullptr, nullptr); }

double WGdlScorer::gains(std::vector<double>& real_gain, std::vector<double>& dummy_gain) {
    return sweep(true, &real_gain, &dummy_gain);
}

void WGdlScorer::scores(const ScoreBatch& batch, std::vector<double>& out) {
    const int Q = batch.size(), R = reals(), W = R + dummies();
    out.assign(Q, 0.0);
    for (int q = 0; q < Q; ++q) {
        const int8_t* s = batch.sides.data() + static_cast<size_t>(q) * W;
        pr_.assign(s, s + R);
        pd_.assign(s + R, s + W);
        out[q] = sweep(false, nullptr, nullptr);
    }
}

// ---------------------------------------------------------------- incremental scores (score_moves)
//
// An anchor's value is linear in its parent side's real single sums SK (agg_T is), F = F0 + gSK . tk, where F0 and
// gSK depend on the anchor's two child parts and the dummies only. The parent sides' sums follow the path entries,
// tk(k) = ec(k) (tk(parent) + es(k) R(sib(k))), so with G(k) = gSK(anchor at k) + sum over child entries c of
// ec(c) G(c) the score is sum F0 + sum over entries ec es R(sib) . G. A step recomputes the pass nodes above the moved
// units' (contracted) leaves (in place: the dummy entries' layout does not depend on the sides), the anchors whose
// child parts or parent-side dummies changed, G on the paths above them and the terms of the entries whose G or
// sibling sums changed. Each chunk of trees keeps its own state, so memory stays at a chunk per thread.

bool WGdlScorer::move_costs(double& setup, std::vector<double>& per_unit) const {
    if (trees_.empty() || ae_.empty()) return false;
    // A batch bipartition costs one pass over the pass nodes and anchors. Scoring moves first lays out and computes
    // every chunk (kSetup passes: fitted, the layout costs more than a pass), then per move recomputes the pass nodes
    // above the unit's leaves (depth summed), about kNode pass nodes each with their anchors and paths, and a dummy's
    // parent-side anchors.
    constexpr double kSetup = 8.0, kNode = 2.0, kAnchor = 1.0;   // fitted on SIM200 and SIM500, hybrid
    const int R = reals(), Dm = dummies();
    const double pass = static_cast<double>(pn_.size()) + static_cast<double>(ae_.size());
    setup = kSetup;
    per_unit.assign(static_cast<size_t>(R) + Dm, 0.0);
    std::vector<int> depth;
    for (size_t t = 0; t < trees_.size(); ++t) {
        const PNode* P = pn_.data() + pn_off_[t];
        const int n = pn_off_[t + 1] - pn_off_[t];
        depth.assign(n, 0);
        for (int i = n - 1; i >= 0; --i) {         // parents after their children
            const PNode& nd = P[i];
            if (nd.a >= 0) { depth[nd.a] = depth[nd.b] = depth[i] + 1; continue; }
            if (nd.kind == 1) per_unit[nd.unit] += kNode * (depth[i] + 1) / pass;
            else if (nd.kind == 2) per_unit[R + nd.unit] += kNode * (depth[i] + 1) / pass;
        }
    }
    for (const auto& kp : kap_) per_unit[R + kp.first] += kAnchor / pass;
    return true;
}

void WGdlScorer::score_moves(const MoveSeq& seq, std::vector<double>& out) {
    ensure_scratch();
    const int T = static_cast<int>(trees_.size()), R = reals(), Dm = dummies(), Q = seq.steps(), U = R + Dm;
    const int chunks = std::max(1, std::min(64, T));
    const double ks = 2 - kappa_, kv = kappa_;
    out.assign(Q, 0.0);
    std::vector<double> cs(static_cast<size_t>(Q) * chunks, 0.0);
    auto work = [&](int c, int slot) {
        Scratch& S = *scratch_[slot];
        if (static_cast<int>(S.loc.size()) < Dm) S.loc.assign(Dm, -1);
        const int t0 = static_cast<int>(static_cast<long>(T) * c / chunks), t1 = static_cast<int>(static_cast<long>(T) * (c + 1) / chunks);
        const int pb = pn_off_[t0], np = pn_off_[t1] - pb;
        const int kb = ke_off_[t0], nk = ke_off_[t1] - kb;
        const int ab = ae_off_[t0], na = ae_off_[t1] - ab;
        std::vector<int8_t> pr(R, 0), pd(Dm, 0);
        // layout: per pass node (chunk index) its tree, parent, anchor (as a child part) and the path entry it is
        // the sibling part of; the dummy entries; per path entry its parent, children and anchor
        std::vector<int> ptree(np), ppar(np, -1), pan(np, -1), psib(np, -1), doff(np + 1, 0);
        std::vector<DEnt> de;
        for (int t = t0; t < t1; ++t) {
            const PNode* P = pn_.data() + pn_off_[t];
            const int base = pn_off_[t] - pb, n = pn_off_[t + 1] - pn_off_[t];
            for (int i = 0; i < n; ++i) {
                const PNode& nd = P[i];
                ptree[base + i] = t;
                doff[base + i] = static_cast<int>(de.size());
                if (nd.a < 0) {
                    if (nd.kind == 2) de.push_back({nd.unit, -1, -1, 0, {0, 0}, {0, 0}});
                    continue;
                }
                ppar[base + nd.a] = ppar[base + nd.b] = base + i;
                int p = doff[base + nd.a], q = doff[base + nd.b];
                const int pe = doff[base + nd.a + 1], qe = doff[base + nd.b + 1];
                while (p < pe || q < qe) {
                    const int ja = p < pe ? de[p].j : std::numeric_limits<int>::max();
                    const int jb = q < qe ? de[q].j : std::numeric_limits<int>::max();
                    const int j = std::min(ja, jb);
                    const int sa = ja == j ? p++ : -1, sb = jb == j ? q++ : -1;
                    de.push_back({j, sa, sb, 0, {0, 0}, {0, 0}});
                }
            }
        }
        doff[np] = static_cast<int>(de.size());
        std::vector<int> kpar(nk, -1), kanc(nk, -1), kch_off(nk + 1, 0), kch;
        std::vector<int> akl(na), abase(na), kbase_of(nk);   // per anchor: its path entry; its and a path entry's
                                                             // tree's first pass node (chunk index)
        for (int t = t0; t < t1; ++t) {
            const int base = pn_off_[t] - pb, kbase = ke_off_[t] - kb;
            for (int q = ke_off_[t]; q < ke_off_[t + 1]; ++q) {
                const KEnt& k = ke_[q];
                const int kl = q - kb;
                kbase_of[kl] = base;
                if (k.parent >= 0) { kpar[kl] = kbase + k.parent; ++kch_off[kbase + k.parent + 1]; }
                if (k.sib >= 0) psib[base + k.sib] = kl;
            }
            for (int e = ae_off_[t]; e < ae_off_[t + 1]; ++e) {
                const AEnt& an = ae_[e];
                pan[base + an.ix] = pan[base + an.iy] = e - ab;
                kanc[kbase + an.k] = e - ab;
                akl[e - ab] = kbase + an.k;
                abase[e - ab] = base;
            }
        }
        for (int k = 0; k < nk; ++k) kch_off[k + 1] += kch_off[k];
        kch.resize(kch_off[nk]);
        {
            std::vector<int> fill(kch_off.begin(), kch_off.end() - 1);
            for (int k = 0; k < nk; ++k) if (kpar[k] >= 0) kch[fill[kpar[k]]++] = k;
        }
        // per unit: its leaves (real units, then dummies), and per dummy the anchors with it on the parent side
        std::vector<int> uoff(U + 1, 0), uleaf, doffa(Dm + 1, 0), danc;
        for (int x = 0; x < np; ++x) {
            const PNode& nd = pn_[pb + x];
            if (nd.a < 0 && (nd.kind == 1 || nd.kind == 2)) ++uoff[(nd.kind == 1 ? 0 : R) + nd.unit + 1];
        }
        for (int u = 0; u < U; ++u) uoff[u + 1] += uoff[u];
        uleaf.resize(uoff[U]);
        {
            std::vector<int> fill(uoff.begin(), uoff.end() - 1);
            for (int x = 0; x < np; ++x) {
                const PNode& nd = pn_[pb + x];
                if (nd.a < 0 && (nd.kind == 1 || nd.kind == 2)) uleaf[fill[(nd.kind == 1 ? 0 : R) + nd.unit]++] = x;
            }
        }
        if (Dm > 0) {
            for (int e = 0; e < na; ++e) {
                const int ai = ae_[ab + e].ai;
                for (int r = koff_[ai]; r < koff_[ai + 1]; ++r) ++doffa[kap_[r].first + 1];
            }
            for (int j = 0; j < Dm; ++j) doffa[j + 1] += doffa[j];
            danc.resize(doffa[Dm]);
            std::vector<int> fill(doffa.begin(), doffa.end() - 1);
            for (int e = 0; e < na; ++e) {
                const int ai = ae_[ab + e].ai;
                for (int r = koff_[ai]; r < koff_[ai + 1]; ++r) danc[fill[kap_[r].first]++] = e;
            }
        }
        // values
        std::vector<double> V(static_cast<size_t>(kV) * np), F0(na), gS(2 * static_cast<size_t>(na)), G(2 * static_cast<size_t>(nk)), X(nk, 0.0);
        auto node = [&](int x) {
            const int t = ptree[x], base = pn_off_[t] - pb;
            pass_node(pn_.data() + pn_off_[t], x - base, V.data() + static_cast<size_t>(kV) * base, doff.data() + base,
                      de.data(), ssr_.data(), pr.data(), pd.data());
        };
        const double zero[2] = {0, 0};
        S.deb = de.data();
        auto anchor = [&](int e) {                   // F0 and gSK of anchor ab + e
            const AEnt& an = ae_[ab + e];
            const int base = abase[e];
            const int ix = base + an.ix, iy = base + an.iy;
            const int xr[2] = {doff[ix], doff[ix + 1]}, yr[2] = {doff[iy], doff[iy + 1]};
            anchor_state(ab + e, &V[static_cast<size_t>(kV) * ix], &V[static_cast<size_t>(kV) * iy], xr, yr, zero, pd.data(), ks, kv, S);
            TGrad tx, ty;
            F0[e] = agg_F(S.st, S.c, &tx, &ty);
            gS[2 * static_cast<size_t>(e)] = tx.SK[0] + ty.SK[0];
            gS[2 * static_cast<size_t>(e) + 1] = tx.SK[1] + ty.SK[1];
        };
        auto gsum = [&](int k) {                     // G of path entry k from its anchor and children
            double g0 = 0, g1 = 0;
            if (kanc[k] >= 0) { g0 = gS[2 * static_cast<size_t>(kanc[k])]; g1 = gS[2 * static_cast<size_t>(kanc[k]) + 1]; }
            for (int q = kch_off[k]; q < kch_off[k + 1]; ++q) {
                const int ch = kch[q];
                const double ec = ke_[kb + ch].ec;
                g0 += ec * G[2 * static_cast<size_t>(ch)];
                g1 += ec * G[2 * static_cast<size_t>(ch) + 1];
            }
            G[2 * static_cast<size_t>(k)] = g0;
            G[2 * static_cast<size_t>(k) + 1] = g1;
        };
        auto xterm = [&](int k) {                    // the entry's term: ec es R(sib) . G
            const KEnt& ke = ke_[kb + k];
            if (ke.parent < 0 || ke.sib < 0) return 0.0;
            const double* xs = &V[static_cast<size_t>(kV) * (kbase_of[k] + ke.sib)];
            return ke.ec * ke.es * (xs[2] * G[2 * static_cast<size_t>(k)] + xs[3] * G[2 * static_cast<size_t>(k) + 1]);
        };
        double fs = 0, fc = 0, xsum = 0, xc = 0;
        for (int x = 0; x < np; ++x) node(x);
        for (int e = 0; e < na; ++e) { anchor(e); nadd(fs, fc, F0[e]); }
        for (int k = nk - 1; k >= 0; --k) gsum(k);  // children after their parents
        for (int k = 0; k < nk; ++k) { X[k] = xterm(k); nadd(xsum, xc, X[k]); }
        // the steps
        std::vector<unsigned> pmark(np, 0), amark(na, 0), kmark(nk, 0), xmark(nk, 0);   // xmark: term to redo
        unsigned stamp = 0;
        std::vector<int> Ud, Ad, Kd, Kx;
        for (int q = 0; q < Q; ++q) {
            ++stamp;
            Ud.clear(); Ad.clear(); Kd.clear(); Kx.clear();
            for (int e = seq.off[q]; e < seq.off[q + 1]; ++e) {
                const int u = seq.units[e];
                if (u < R) pr[u] = static_cast<int8_t>(1 - pr[u]);
                else pd[u - R] = static_cast<int8_t>(1 - pd[u - R]);
                for (int l = uoff[u]; l < uoff[u + 1]; ++l)
                    for (int x = uleaf[l]; x >= 0 && pmark[x] != stamp; x = ppar[x]) {
                        pmark[x] = stamp;
                        Ud.push_back(x);
                    }
                if (u >= R)
                    for (int l = doffa[u - R]; l < doffa[u - R + 1]; ++l)
                        if (amark[danc[l]] != stamp) { amark[danc[l]] = stamp; Ad.push_back(danc[l]); }
            }
            std::sort(Ud.begin(), Ud.end());
            for (int x : Ud) {
                node(x);
                if (pan[x] >= 0 && amark[pan[x]] != stamp) { amark[pan[x]] = stamp; Ad.push_back(pan[x]); }
                if (psib[x] >= 0 && xmark[psib[x]] != stamp) { xmark[psib[x]] = stamp; Kx.push_back(psib[x]); }
            }
            for (int e : Ad) {
                nadd(fs, fc, -F0[e]);
                anchor(e);
                nadd(fs, fc, F0[e]);
                for (int k = akl[e]; k >= 0 && kmark[k] != stamp; k = kpar[k]) {
                    kmark[k] = stamp;
                    Kd.push_back(k);
                    if (xmark[k] != stamp) { xmark[k] = stamp; Kx.push_back(k); }
                }
            }
            // G above the changed anchors (children first)
            std::sort(Kd.begin(), Kd.end(), std::greater<int>());
            for (int k : Kd) gsum(k);
            for (int k : Kx) {
                nadd(xsum, xc, -X[k]);
                X[k] = xterm(k);
                nadd(xsum, xc, X[k]);
            }
            cs[static_cast<size_t>(q) * chunks + c] = (fs + fc) + (xsum + xc);
        }
    };
    if (tp_ && chunks > 1) tp_->parallel_for(chunks, work);
    else for (int c = 0; c < chunks; ++c) work(c, 0);
    for (int q = 0; q < Q; ++q) {                   // chunk order, as in sweep
        double x = 0;
        for (int c = 0; c < chunks; ++c) x += cs[static_cast<size_t>(q) * chunks + c];
        out[q] = x;
    }
    pr_.assign(R, 0);
    pd_.assign(Dm, 0);
    for (int u : seq.units) {
        if (u < R) pr_[u] = static_cast<int8_t>(1 - pr_[u]);
        else pd_[u - R] = static_cast<int8_t>(1 - pd_[u - R]);
    }
}

}  // namespace wqfm
