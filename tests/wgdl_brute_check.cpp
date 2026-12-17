// Brute-force check of WGdlScorer (class-mean weighted wQFM-GDL-T) on random small rooted multi-copy gene-family
// trees with random supports and lengths (some missing).
//
// usage: wgdl_brute_check [seed] [trials]
//
// The reference enumerates every set of four leaves of every tree and keeps the speciation-driven quartets (four
// distinct species; the most recent common ancestor of every three of them is a speciation node). Each is a member of
// the class (tree, anchor LCA, four species) and weighs, as weighted ASTRAL weights a quartet: 1 - prod (1 - s)^P over
// the branches between its two anchor nodes (the root's two branches are one branch, support the larger), times
// exp(-C * total length of its four pendant paths). A class counts the mean of its members' weights times its
// species' locus-aware weights (as in gdl_brute_check), if its species are in four distinct units. Checked to 1e-9
// (relative): the score (kappa 1 and 0), every real and dummy gain (by moving the unit and recomputing), batch
// scores, a swap, the incremental scores of a move sequence (kappa 1 and 0.5); identical results with 1 and 3 threads; with supports 1 and lengths 0 (and with weighting off) the
// unweighted GdlScorer; and on complete single-copy trees with every support present, WScorer. The two children of the
// bipartition, set up from the parent's kept anchors (setup_child), keep the same anchors as a set-up from all anchors
// and give bitwise the same score and gains, which equal the reference (kappa 1 and 0). The scorer takes a speciation
// cluster's dummy weights from any of its kept anchors: every kept anchor of a cluster must have the same weights
// (bitwise); the run counts the clusters whose top anchor is dropped while a lower one is kept.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <random>
#include <string>
#include <vector>

#include "../src/forest.hpp"
#include "../src/gdl_prep.hpp"
#include "../src/gdl_scorer.hpp"
#include "../src/thread_pool.hpp"
#include "../src/units.hpp"
#include "../src/wgdl.hpp"
#include "../src/wscorer.hpp"

using namespace wqfm;

namespace {

std::mt19937_64 rng;
int uni(int lo, int hi) { return std::uniform_int_distribution<int>(lo, hi)(rng); }
double unif(double lo, double hi) { return std::uniform_real_distribution<double>(lo, hi)(rng); }

FamilyTree random_tree(int leaves, int n, bool single_copy) {
    FamilyTree t;
    std::vector<int> roots, sp(n);
    for (int s = 0; s < n; ++s) sp[s] = s;
    std::shuffle(sp.begin(), sp.end(), rng);
    for (int i = 0; i < leaves; ++i) roots.push_back(t.add(single_copy ? sp[i] : uni(0, n - 1)));
    while (roots.size() > 1) {
        const int i = uni(0, static_cast<int>(roots.size()) - 1);
        const int a = roots[i];
        roots.erase(roots.begin() + i);
        const int j = uni(0, static_cast<int>(roots.size()) - 1);
        const int b = roots[j];
        roots.erase(roots.begin() + j);
        const int v = t.add();
        t.children[v] = {a, b};
        t.parent[a] = t.parent[b] = v;
        roots.push_back(v);
    }
    t.root = roots[0];
    return t;
}

void random_branches(FamilyTree& t, bool all_supports) {
    for (int v : t.postorder()) {
        if (v == t.root) continue;
        if (!t.leaf(v)) {
            const int r = uni(0, 9);
            t.support[v] = !all_supports && r == 0 ? std::nan("") : r == 1 ? 0.0 : r == 2 ? 1.0 : unif(0, 1);
        }
        const int r = uni(0, 9);
        t.length[v] = r == 0 ? std::nan("") : r == 1 ? 0.0 : unif(0, 0.6);
    }
}

struct Units {
    std::vector<int> unit_of;    // species -> unit (0..R-1 real, R+j dummy j)
    Subproblem sp;
};

// many_dummies: dummies of one or two species, so that several of them meet at an anchor
Units random_units(int n, DummyPool& pool, bool no_dummies, bool many_dummies = false) {
    std::vector<int> s(n);
    for (int i = 0; i < n; ++i) s[i] = i;
    std::shuffle(s.begin(), s.end(), rng);
    Units u;
    const int R = no_dummies ? n : many_dummies ? uni(1, std::max(1, n / 3)) : uni(1, n - 1);
    u.sp.reals.assign(s.begin(), s.begin() + R);
    std::vector<int> rest(s.begin() + R, s.end());
    std::function<int(std::vector<int>)> make = [&](std::vector<int> taxa) -> int {
        if (taxa.size() >= 3 && uni(0, 2) > 0) {
            const int cut = uni(1, static_cast<int>(taxa.size()) - 1);
            std::vector<int> a(taxa.begin(), taxa.begin() + cut), b(taxa.begin() + cut, taxa.end());
            const int sub = make(b);
            if (uni(0, 3) == 0 && a.size() >= 2) {
                const int cut2 = uni(1, static_cast<int>(a.size()) - 1);
                const int sub2 = make(std::vector<int>(a.begin(), a.begin() + cut2));
                std::vector<int> a2(a.begin() + cut2, a.end());
                return pool.add(a2, {sub, sub2});
            }
            return pool.add(a, {sub});
        }
        return pool.add(taxa, {});
    };
    while (!rest.empty()) {
        const int take = uni(1, many_dummies ? std::min(2, static_cast<int>(rest.size())) : static_cast<int>(rest.size()));
        u.sp.dummies.push_back(make(std::vector<int>(rest.begin(), rest.begin() + take)));
        rest.erase(rest.begin(), rest.begin() + take);
    }
    u.unit_of.assign(n, -1);
    for (int i = 0; i < R; ++i) u.unit_of[u.sp.reals[i]] = i;
    for (size_t j = 0; j < u.sp.dummies.size(); ++j)
        for (int x : pool[u.sp.dummies[j]].flat) u.unit_of[x] = R + static_cast<int>(j);
    return u;
}

void nested(const DummyPool& pool, int id, double mult, const std::vector<char>& present, std::vector<double>& coeff) {
    const Dummy& d = pool[id];
    double sz = 0;
    for (int r : d.reals) sz += present[r];
    std::vector<char> has(d.subs.size(), 0);
    for (size_t i = 0; i < d.subs.size(); ++i) {
        for (int y : pool[d.subs[i]].flat) if (present[y]) { has[i] = 1; break; }
        sz += has[i];
    }
    for (int r : d.reals) if (present[r]) coeff[r] = sz * mult;
    for (size_t i = 0; i < d.subs.size(); ++i) if (has[i]) nested(pool, d.subs[i], sz * mult, present, coeff);
}

struct SatVio { double sat = 0, vio = 0; };

// the reference
SatVio brute(const std::vector<FamilyTree>& trees, const std::vector<std::vector<char>>& spec, int n, const Units& u,
             const DummyPool& pool, const std::vector<int>& side_of_unit, const WGdlOptions& o) {
    SatVio out;
    const int R = static_cast<int>(u.sp.reals.size());
    for (size_t g = 0; g < trees.size(); ++g) {
        const FamilyTree& t = trees[g];
        const int m = static_cast<int>(t.parent.size());
        std::vector<int> depth(m, 0), leaves;
        for (int v : t.postorder()) if (t.leaf(v)) leaves.push_back(v);
        std::vector<int> pre = t.postorder();
        std::reverse(pre.begin(), pre.end());
        for (int v : pre) if (t.parent[v] >= 0) depth[v] = depth[t.parent[v]] + 1;
        auto lca = [&](int a, int b) {
            while (depth[a] > depth[b]) a = t.parent[a];
            while (depth[b] > depth[a]) b = t.parent[b];
            while (a != b) { a = t.parent[a]; b = t.parent[b]; }
            return a;
        };
        auto below = [&](int v) {
            std::vector<int> s, st{v};
            while (!st.empty()) {
                const int x = st.back();
                st.pop_back();
                if (t.leaf(x)) s.push_back(t.species[x]);
                for (int c : t.children[x]) st.push_back(c);
            }
            return s;
        };
        std::vector<std::vector<char>> present(m);
        for (int v : t.postorder()) {
            if (t.leaf(v) || !spec[g][v]) continue;
            std::vector<char> pr(n, 0);
            for (int s : below(v)) pr[s] = 1;
            for (int x = v; t.parent[x] >= 0; x = t.parent[x]) {
                const int p = t.parent[x];
                if (!spec[g][p]) continue;
                for (int c : t.children[p]) if (c != x) for (int s : below(c)) pr[s] = 1;
            }
            present[v] = pr;
        }
        auto len = [&](int v) { const double l = t.length[v]; return std::isnan(l) ? 0.0 : l; };
        auto dfac = [&](double s) { return std::pow(1.0 - (std::isnan(s) ? o.support_missing : s), o.support_power); };
        auto up_len = [&](int lo, int hi) { double L = 0; for (int x = lo; x != hi; x = t.parent[x]) L += len(x); return L; };
        auto path_len = [&](int a, int b) { const int c = lca(a, b); return up_len(a, c) + up_len(b, c); };
        // support factor prod (1 - s)^P over the branches from lo up to its ancestor hi
        auto up_disc = [&](int lo, int hi) { double D = 1; for (int x = lo; x != hi; x = t.parent[x]) D *= dfac(t.support[x]); return D; };
        auto child_towards = [&](int top, int lo) { while (t.parent[lo] != top) lo = t.parent[lo]; return lo; };
        struct Cls { double sum = 0; int cnt = 0; int lf[4]; bool topo_ab_cd = true; };
        std::map<std::vector<int>, Cls> classes;
        const int L = static_cast<int>(leaves.size());
        for (int i = 0; i < L; ++i) for (int j = i + 1; j < L; ++j) for (int k = j + 1; k < L; ++k) for (int l = k + 1; l < L; ++l) {
            const int q[4] = {leaves[i], leaves[j], leaves[k], leaves[l]};
            int s[4];
            for (int x = 0; x < 4; ++x) s[x] = t.species[q[x]];
            bool distinct = true;
            for (int x = 0; x < 4; ++x) for (int y = x + 1; y < 4; ++y) distinct &= s[x] != s[y];
            if (!distinct) continue;
            bool sq = true;
            for (int skip = 0; skip < 4; ++skip) {
                int z[3], c = 0;
                for (int x = 0; x < 4; ++x) if (x != skip) z[c++] = q[x];
                sq &= static_cast<bool>(spec[g][lca(lca(z[0], z[1]), z[2])]);
            }
            if (!sq) continue;
            auto dist = [&](int a, int b) { return depth[a] + depth[b] - 2 * depth[lca(a, b)]; };
            const int pairs[3][4] = {{0, 1, 2, 3}, {0, 2, 1, 3}, {0, 3, 1, 2}};
            int best = 0, bd = 1 << 30;
            for (int p = 0; p < 3; ++p) {
                const int dd = dist(q[pairs[p][0]], q[pairs[p][1]]) + dist(q[pairs[p][2]], q[pairs[p][3]]);
                if (dd < bd) { bd = dd; best = p; }
            }
            int a = q[pairs[best][0]], b = q[pairs[best][1]], c = q[pairs[best][2]], d = q[pairs[best][3]];
            int x = lca(a, b), y = lca(c, d);
            auto anc = [&](int hi, int lo) { while (depth[lo] > depth[hi]) lo = t.parent[lo]; return lo == hi; };
            if (anc(x, y)) { std::swap(a, c); std::swap(b, d); std::swap(x, y); }   // the pair below is (a, b)
            int anchor;
            double D, Lsum;
            if (anc(y, x)) {                    // ((a,b),c),d: internal path x .. anchor (where the nearer of c, d joins)
                const int u1 = lca(x, c), u2 = lca(x, d);
                anchor = depth[u1] > depth[u2] ? u1 : u2;
                D = up_disc(x, anchor);
                Lsum = up_len(a, x) + up_len(b, x) + path_len(c, anchor) + path_len(d, anchor);
            } else {                            // ((a,b),(c,d)): internal path x .. lca .. y
                anchor = lca(x, y);
                const int cx = child_towards(anchor, x), cy = child_towards(anchor, y);
                D = up_disc(x, cx) * up_disc(y, cy);
                if (anchor == t.root) D *= dfac(same_branch_support(t.support[cx], t.support[cy]));
                else D *= dfac(t.support[cx]) * dfac(t.support[cy]);
                Lsum = up_len(a, x) + up_len(b, x) + up_len(c, y) + up_len(d, y);
            }
            const double w = (o.support ? 1.0 - D : 1.0) * (o.length ? std::exp(-o.length_scale * Lsum) : 1.0);
            std::vector<int> key{anchor, s[0], s[1], s[2], s[3]};
            std::sort(key.begin() + 1, key.end());
            Cls& cl = classes[key];
            if (cl.cnt == 0) { cl.lf[0] = a; cl.lf[1] = b; cl.lf[2] = c; cl.lf[3] = d; }
            cl.sum += w;
            ++cl.cnt;
        }
        for (const auto& [key, cl] : classes) {
            const int anchor = key[0];
            const int a = cl.lf[0], b = cl.lf[1], c = cl.lf[2], d = cl.lf[3];
            const int ua = u.unit_of[t.species[a]], ub = u.unit_of[t.species[b]], uc = u.unit_of[t.species[c]], ud = u.unit_of[t.species[d]];
            if (ua == ub || ua == uc || ua == ud || ub == uc || ub == ud || uc == ud) continue;
            std::vector<double> coeff(n, 0.0);
            for (size_t j2 = 0; j2 < u.sp.dummies.size(); ++j2) nested(pool, u.sp.dummies[j2], 1, present[anchor], coeff);
            double w = cl.sum / cl.cnt;
            for (int leaf : {a, b, c, d}) {
                const int sp = t.species[leaf];
                if (u.unit_of[sp] >= R) w /= coeff[sp];
            }
            const int pa = side_of_unit[ua], pb = side_of_unit[ub], pc = side_of_unit[uc], pd = side_of_unit[ud];
            if (pa == pb && pc == pd && pa != pc) out.sat += w;
            else if ((pa == pc && pb == pd && pa != pb) || (pa == pd && pb == pc && pa != pb)) out.vio += w;
        }
    }
    return out;
}

bool close(double a, double b, double scale) { return std::fabs(a - b) <= 1e-9 * std::max({1.0, std::fabs(a), std::fabs(b), scale}); }

struct Setup {
    GdlData data;
    std::vector<std::vector<int>> node_anchor;
    WGdlGeometry geom;
};

Setup make(const std::vector<FamilyTree>& trees, const std::vector<std::vector<char>>& spec, int n, const WGdlOptions& o) {
    Setup s;
    s.data = build_gdl_data(trees, spec, n, &s.node_anchor);
    s.geom = build_wgdl_geometry(trees, spec, s.node_anchor, n, o);
    return s;
}

}  // namespace

int main(int argc, char** argv) {
    const uint64_t seed = argc > 1 ? std::stoull(argv[1]) : 1;
    const int trials = argc > 2 ? std::stoi(argv[2]) : 300;
    rng.seed(seed);
    ThreadPool tp(3);
    int fails = 0, checks = 0, top_dropped = 0;
    auto fail = [&](int trial, const std::string& what, double got, double want) {
        if (fails < 15) std::printf("trial %d: %s: got %.12g, want %.12g\n", trial, what.c_str(), got, want);
        ++fails;
    };
    for (int trial = 0; trial < trials; ++trial) {
        const bool single = trial % 5 == 4;        // complete single-copy trees, every support present: also WScorer
        const int n = trial % 3 == 2 ? uni(6, 9) : uni(4, 8);
        const bool many = trial % 3 == 2;          // several small dummies meeting at anchors, supports on
        const int k = many ? uni(2, 4) : uni(1, 3);
        WGdlOptions o;
        const int mode = many ? (uni(0, 1) ? 1 : 3) : uni(1, 3);
        o.support = mode & 1;
        o.length = mode & 2;
        if (!single && uni(0, 2) == 0) o.length_scale = 0.7;
        if (!single && uni(0, 2) == 0) o.support_power = 2.0;
        o.support_missing = trial % 4 == 1 ? 1.0 : trial % 4 == 3 ? 0.4 : 0.0;   // a branch without support
        std::vector<FamilyTree> trees;
        std::vector<std::vector<char>> spec;
        for (int g = 0; g < k; ++g) {
            trees.push_back(random_tree(single ? n : many ? uni(8, 14) : uni(4, 12), n, single));
            random_branches(trees.back(), single);
            spec.push_back(disco_tag(trees.back(), n));
        }
        const Setup S = make(trees, spec, n, o);
        DummyPool pool;
        const Units u = random_units(n, pool, trial % 7 == 0 && !many, many);
        const int R = static_cast<int>(u.sp.reals.size()), D = static_cast<int>(u.sp.dummies.size());
        std::vector<int> side(R + D);
        for (int& x : side) x = uni(0, 1);
        std::vector<int8_t> pr(side.begin(), side.begin() + R), pd(side.begin() + R, side.end());
        WGdlScorer sc(S.data, S.geom);
        if (trial % 2) sc.set_pool(&tp);
        sc.setup(u.sp, pool);
        sc.set_partition(pr, pd);
        const SatVio base = brute(trees, spec, n, u, pool, side, o);
        const double ref = base.sat - base.vio;
        std::vector<double> gr, gd;
        const double s1 = sc.gains(gr, gd);
        ++checks;
        if (!close(s1, ref, sc.scale())) fail(trial, "score", s1, ref);
        if (!close(sc.score(), ref, sc.scale())) fail(trial, "score()", sc.score(), ref);
        sc.set_kappa(0);
        if (!close(sc.score(), 2 * base.sat, sc.scale())) fail(trial, "kappa 0", sc.score(), 2 * base.sat);
        sc.set_kappa(1);
        for (int x = 0; x < R + D; ++x) {
            std::vector<int> s2 = side;
            s2[x] ^= 1;
            const SatVio m = brute(trees, spec, n, u, pool, s2, o);
            const double want = (m.sat - m.vio) - ref, got = x < R ? gr[x] : gd[x - R];
            ++checks;
            if (!close(got, want, sc.scale())) fail(trial, std::string(x < R ? "real" : "dummy") + " gain " + std::to_string(x < R ? x : x - R), got, want);
        }
        // the same with 1 and 3 threads, bitwise
        {
            WGdlScorer s3(S.data, S.geom);
            s3.set_pool(trial % 2 ? nullptr : &tp);
            s3.setup(u.sp, pool);
            s3.set_partition(pr, pd);
            std::vector<double> g3r, g3d;
            const double v3 = s3.gains(g3r, g3d);
            ++checks;
            if (v3 != s1 || g3r != gr || g3d != gd) fail(trial, "1 vs 3 threads differ", v3, s1);
        }
        const int x = uni(0, R + D - 1);
        if (x < R) sc.swap_real(x); else sc.swap_dummy(x - R);
        std::vector<int> s3 = side;
        s3[x] ^= 1;
        {
            const SatVio m = brute(trees, spec, n, u, pool, s3, o);
            ++checks;
            if (!close(sc.score(), m.sat - m.vio, sc.scale())) fail(trial, "after swap", sc.score(), m.sat - m.vio);
        }
        ScoreBatch batch;
        std::vector<std::vector<int>> parts;
        for (int qq = 0; qq < 3; ++qq) {
            std::vector<int> s4(R + D);
            for (int& y : s4) y = uni(0, 1);
            parts.push_back(s4);
            for (int y : s4) batch.sides.push_back(static_cast<int8_t>(y));
            batch.reset.push_back(1);
            batch.off.push_back(0);
        }
        std::vector<double> outv;
        sc.scores(batch, outv);
        for (int qq = 0; qq < 3; ++qq) {
            const SatVio m = brute(trees, spec, n, u, pool, parts[qq], o);
            ++checks;
            if (!close(outv[qq], m.sat - m.vio, sc.scale())) fail(trial, "batch " + std::to_string(qq), outv[qq], m.sat - m.vio);
        }
        // the kept anchors of one speciation cluster have the same dummy weights; clusters with the top anchor dropped
        // and a lower one kept
        {
            const GdlActivation act = gdl_activate(S.data, u.sp, pool, nullptr, nullptr);
            std::vector<int> slot(S.data.anchors(), -1);
            for (size_t a = 0; a < act.anchors.size(); ++a) slot[act.anchors[a]] = static_cast<int>(a);
            const WGdlGeometry& G = S.geom;
            std::vector<int> first(G.clusters(), -1);
            for (int v = 0; v < G.nodes(); ++v) {
                if (!G.spec[v] || slot[G.anchor[v]] < 0) continue;
                const int C = G.cluster[v], a = slot[G.anchor[v]];
                if (first[C] < 0) { first[C] = a; continue; }
                const int b = first[C];
                const bool same = act.woff[a + 1] - act.woff[a] == act.woff[b + 1] - act.woff[b] &&
                                  std::equal(act.w.begin() + act.woff[a], act.w.begin() + act.woff[a + 1], act.w.begin() + act.woff[b]);
                ++checks;
                if (!same) fail(trial, "cluster " + std::to_string(C) + ": kept anchors with different dummy weights", a, b);
            }
            for (int C = 0; C < G.clusters(); ++C) top_dropped += first[C] >= 0 && slot[G.anchor[G.ctop[C]]] < 0;
        }
        // the two children of the bipartition `side`, as Search divides: set up from this scorer's kept anchors
        // (setup_child) they must keep the same anchors as a set-up from all anchors (an anchor dropped here has no
        // class in the child either), score and gain bitwise the same, and as the reference
        {
            std::vector<int> rts[2], dts[2];
            for (int i = 0; i < R; ++i) rts[side[i]].push_back(u.sp.reals[i]);
            for (int j = 0; j < D; ++j) dts[side[R + j]].push_back(u.sp.dummies[j]);
            const bool split = (!rts[0].empty() || !dts[0].empty()) && (!rts[1].empty() || !dts[1].empty());
            for (int s = 0; s < 2 && split; ++s) {
                Units cu;
                cu.sp.reals = rts[s];
                cu.sp.dummies = dts[s];
                cu.sp.dummies.push_back(pool.add(rts[1 - s], dts[1 - s]));
                const int cR = static_cast<int>(cu.sp.reals.size()), cD = static_cast<int>(cu.sp.dummies.size());
                if (cR + cD < 4) continue;
                cu.unit_of.assign(n, -1);
                for (int i = 0; i < cR; ++i) cu.unit_of[cu.sp.reals[i]] = i;
                for (int j = 0; j < cD; ++j)
                    for (int y : pool[cu.sp.dummies[j]].flat) cu.unit_of[y] = cR + j;
                const std::string tag = "child " + std::to_string(s);
                WGdlScorer ch(S.data, S.geom), all(S.data, S.geom);
                if (trial % 2) ch.set_pool(&tp);
                ch.setup_child(cu.sp, sc, s);
                all.setup(cu.sp, pool);
                ++checks;
                if (ch.active_anchors() != all.active_anchors()) fail(trial, tag + " kept anchors", ch.active_anchors(), all.active_anchors());
                std::vector<int> cside(cR + cD);
                for (int& y : cside) y = uni(0, 1);
                const std::vector<int8_t> cpr(cside.begin(), cside.begin() + cR), cpd(cside.begin() + cR, cside.end());
                ch.set_partition(cpr, cpd);
                all.set_partition(cpr, cpd);
                const SatVio cb = brute(trees, spec, n, cu, pool, cside, o);
                std::vector<double> cgr, cgd, agr, agd;
                const double cs1 = ch.gains(cgr, cgd), as1 = all.gains(agr, agd);
                ++checks;
                if (!close(cs1, cb.sat - cb.vio, ch.scale())) fail(trial, tag + " score", cs1, cb.sat - cb.vio);
                ++checks;
                if (cs1 != as1 || cgr != agr || cgd != agd) fail(trial, tag + ": setup_child and setup differ", cs1, as1);
                ch.set_kappa(0);
                ++checks;
                if (!close(ch.score(), 2 * cb.sat, ch.scale())) fail(trial, tag + " kappa 0", ch.score(), 2 * cb.sat);
                ch.set_kappa(1);
                for (int y = 0; y < cR + cD; ++y) {
                    std::vector<int> c2 = cside;
                    c2[y] ^= 1;
                    const SatVio m = brute(trees, spec, n, cu, pool, c2, o);
                    const double want = (m.sat - m.vio) - (cb.sat - cb.vio), got = y < cR ? cgr[y] : cgd[y - cR];
                    ++checks;
                    if (!close(got, want, ch.scale())) fail(trial, tag + " gain " + std::to_string(y), got, want);
                }
            }
        }
        // incremental scores of a move sequence from all units on side 0 (kappa 1 and 0.5), the state it leaves,
        // and the same bitwise with the other thread setting
        for (const double kap : {1.0, 0.5}) {
            MoveSeq ms;
            std::vector<std::vector<int>> at;
            std::vector<int> cur(R + D, 0);
            for (int st = 0; st < 6; ++st) {
                const int moves = uni(1, std::min(3, R + D));
                for (int mm = 0; mm < moves; ++mm) {
                    const int y = uni(0, R + D - 1);
                    if (std::find(ms.units.begin() + ms.off.back(), ms.units.end(), y) != ms.units.end()) continue;
                    ms.units.push_back(y);
                    cur[y] ^= 1;
                }
                ms.off.push_back(static_cast<int>(ms.units.size()));
                at.push_back(cur);
            }
            double setup_cost;
            std::vector<double> unit_cost;
            if (!sc.move_costs(setup_cost, unit_cost)) continue;   // nothing scored
            sc.set_kappa(kap);
            std::vector<double> mv;
            sc.score_moves(ms, mv);
            for (int st = 0; st < ms.steps(); ++st) {
                const SatVio m = brute(trees, spec, n, u, pool, at[st], o);
                const double want = (2 - kap) * m.sat - kap * m.vio;
                ++checks;
                if (!close(mv[st], want, sc.scale())) fail(trial, "moves step " + std::to_string(st) + " kappa " + std::to_string(kap), mv[st], want);
            }
            {
                const SatVio m = brute(trees, spec, n, u, pool, at.back(), o);
                ++checks;
                const double want = (2 - kap) * m.sat - kap * m.vio;
                if (!close(sc.score(), want, sc.scale())) fail(trial, "after moves", sc.score(), want);
            }
            WGdlScorer s5(S.data, S.geom);
            s5.set_pool(trial % 2 ? nullptr : &tp);
            s5.setup(u.sp, pool);
            s5.set_kappa(kap);
            std::vector<double> mv5;
            s5.score_moves(ms, mv5);
            ++checks;
            if (mv5 != mv) fail(trial, "moves: 1 vs 3 threads differ", mv5.empty() ? 0 : mv5.back(), mv.back());
            sc.set_kappa(1);
        }
        // supports 1 and lengths 0, and weighting off: the unweighted GdlScorer
        for (int variant = 0; variant < 2; ++variant) {
            std::vector<FamilyTree> ones = trees;
            WGdlOptions o1 = o;
            if (variant == 0) {
                for (auto& t : ones) for (int v : t.postorder()) {
                    if (v == t.root) continue;
                    if (!t.leaf(v)) t.support[v] = 1.0;
                    t.length[v] = 0.0;
                }
            } else {
                o1.support = o1.length = false;
            }
            const Setup S1 = make(ones, spec, n, o1);
            WGdlScorer w1(S1.data, S1.geom);
            GdlScorer g1(S1.data);
            w1.setup(u.sp, pool);
            g1.setup(u.sp, pool);
            w1.set_partition(pr, pd);
            g1.set_partition(pr, pd);
            std::vector<double> a1, b1, a2, b2;
            const double v1 = w1.gains(a1, b1), v2 = g1.gains(a2, b2);
            ++checks;
            const std::string tag = variant == 0 ? "supports 1, lengths 0" : "weighting off";
            if (!close(v1, v2, g1.scale())) fail(trial, tag + " vs GdlScorer", v1, v2);
            for (int y = 0; y < R; ++y) if (!close(a1[y], a2[y], g1.scale())) fail(trial, tag + ": real gain", a1[y], a2[y]);
            for (int y = 0; y < D; ++y) if (!close(b1[y], b2[y], g1.scale())) fail(trial, tag + ": dummy gain", b1[y], b2[y]);
        }
        if (single && o.length_scale == 1.0 && o.support_power == 1.0) {
            // the same trees as an unrooted single-copy forest: weighted wQFM-TREE (WScorer) must agree
            Taxa taxa;
            for (int s = 0; s < n; ++s) taxa.add(std::to_string(s));
            std::vector<ParsedTree> parsed;
            for (const auto& t : trees) parsed.push_back(parse_newick(newick(t, taxa, true, true)));
            const Forest f = make_forest(parsed, taxa);
            WScorer::Options wo;
            wo.support = o.support;
            wo.length = o.length;
            wo.smissing = o.support_missing;
            WScorer ws(f, true, wo);
            ws.setup(u.sp, pool);
            ws.set_partition(pr, pd);
            std::vector<double> rr, rd;
            const double rs = ws.gains(rr, rd);
            // Newick keeps 6 significant digits: compare the reference on the printed values
            std::vector<FamilyTree> printed;
            for (size_t g = 0; g < trees.size(); ++g) {
                FamilyTree t = family_tree(parsed[g], SpeciesMap{}, taxa);
                printed.push_back(t);
            }
            std::vector<std::vector<char>> spec2;
            for (const auto& t : printed) spec2.push_back(disco_tag(t, n));
            const SatVio pb = brute(printed, spec2, n, u, pool, side, o);
            ++checks;
            if (!close(rs, pb.sat - pb.vio, ws.scale())) fail(trial, "WScorer vs reference", rs, pb.sat - pb.vio);
            const Setup S2 = make(printed, spec2, n, o);
            WGdlScorer w2(S2.data, S2.geom);
            w2.setup(u.sp, pool);
            w2.set_partition(pr, pd);
            std::vector<double> qr, qd;
            const double qs = w2.gains(qr, qd);
            ++checks;
            if (!close(qs, rs, ws.scale())) fail(trial, "vs WScorer", qs, rs);
            for (int y = 0; y < R; ++y) if (!close(qr[y], rr[y], ws.scale())) fail(trial, "vs WScorer real gain", qr[y], rr[y]);
            for (int y = 0; y < D; ++y) if (!close(qd[y], rd[y], ws.scale())) fail(trial, "vs WScorer dummy gain", qd[y], rd[y]);
        }
    }
    std::printf("%d trials, %d checks, %d failures (%d clusters with the top anchor dropped and a lower one kept)\n",
                trials, checks, fails, top_dropped);
    return fails ? 1 : 0;
}
