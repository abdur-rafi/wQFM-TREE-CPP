// Brute-force check of GdlScorer (and build_gdl_data) on random small rooted multi-copy gene-family trees.
//
// usage: gdl_brute_check [seed] [trials]
//
// The reference enumerates every set of four leaves of every tree, keeps the speciation-driven quartets (four
// distinct species; the most recent common ancestor of every three of them is a speciation node) whose species
// belong to four distinct units, and counts one quartet per equivalence class (tree, anchor LCA, four species).
// A class's weight is the product of its species' locus-aware weights at the anchor LCA u: 1 for a real taxon,
// 1 / (nested coefficient over the species present at u) for a taxon under a dummy, where the species present at
// u are those below u and in the sibling subtrees of the speciation nodes on the path from u to the root
// (Java DummyTaxon.calcDivCoeffsWithAbsentTaxa). It then checks the score (kappa 1 and 0), every real and dummy
// gain (by moving the unit and recomputing), batch scores, swaps and scores along sequences of moves; the two children of the bipartition, set up
// from the parent's active anchors, the same way (and with the same active anchors as from all anchors); and on
// complete single-copy trees that GdlScorer equals Scorer (the wQFM-TREE objective).
//
// Finally, branch supports and lengths must survive Newick output, parsing, polytomy resolution and DISCO
// rerooting: every branch of the unrooted tree keeps its support and length. Exit status 0 iff all agree to 1e-9
// (relative).
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <cstdio>
#include <iostream>
#include <random>
#include <string>
#include <vector>

#include <map>

#include "../src/forest.hpp"
#include "../src/gdl_prep.hpp"
#include "../src/gdl_scorer.hpp"
#include "../src/scorer.hpp"
#include "../src/thread_pool.hpp"
#include "../src/units.hpp"

using namespace wqfm;

namespace {

std::mt19937_64 rng;
bool debug = false;
int uni(int lo, int hi) { return std::uniform_int_distribution<int>(lo, hi)(rng); }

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

struct Units {
    std::vector<int> unit_of;    // species -> unit (0..R-1 real, R+j dummy j)
    Subproblem sp;
};

// random reals and nested dummies over all n species
Units random_units(int n, DummyPool& pool, bool no_dummies) {
    std::vector<int> s(n);
    for (int i = 0; i < n; ++i) s[i] = i;
    std::shuffle(s.begin(), s.end(), rng);
    Units u;
    const int R = no_dummies ? n : uni(1, n - 1);
    u.sp.reals.assign(s.begin(), s.begin() + R);
    std::vector<int> rest(s.begin() + R, s.end());
    // build top dummies, some nested, recursively from random groups
    std::function<int(std::vector<int>)> make = [&](std::vector<int> taxa) -> int {
        if (taxa.size() >= 3 && uni(0, 2) > 0) {
            const int cut = uni(1, static_cast<int>(taxa.size()) - 1);
            std::vector<int> a(taxa.begin(), taxa.begin() + cut), b(taxa.begin() + cut, taxa.end());
            const int sub = make(b);
            if (uni(0, 3) == 0 && a.size() >= 2) {        // two sub-dummies, no direct reals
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
        const int take = uni(1, static_cast<int>(rest.size()));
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

// random supports on the internal non-root branches: some missing, some 0 or 1
void random_supports(FamilyTree& t) {
    for (int v : t.postorder()) {
        if (t.leaf(v) || v == t.root) continue;
        const int r = uni(0, 9);
        t.support[v] = r == 0 ? std::nan("") : r == 1 ? 0.0 : r == 2 ? 1.0 : std::uniform_real_distribution<double>(0, 1)(rng);
    }
}

// random lengths on the non-root branches: some missing, some 0
void random_lengths(FamilyTree& t) {
    for (int v : t.postorder()) {
        if (v == t.root) continue;
        const int r = uni(0, 9);
        t.length[v] = r == 0 ? std::nan("") : r == 1 ? 0.0 : std::uniform_real_distribution<double>(0, 0.5)(rng);
    }
}

// the reference: weighted satisfied and violated SQ classes
SatVio brute(const std::vector<FamilyTree>& trees, const std::vector<std::vector<char>>& spec, int n, const Units& u,
             const DummyPool& pool, const std::vector<int>& side_of_unit) {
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
        // species present at each speciation node u (for its locus-aware weights)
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
        std::vector<std::vector<int>> seen;     // (anchor, sorted species) already counted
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
            // topology: the pairing with the smallest path-length sum
            auto dist = [&](int a, int b) { return depth[a] + depth[b] - 2 * depth[lca(a, b)]; };
            const int pairs[3][4] = {{0, 1, 2, 3}, {0, 2, 1, 3}, {0, 3, 1, 2}};
            int best = 0, bd = 1 << 30;
            for (int p = 0; p < 3; ++p) {
                const int dd = dist(q[pairs[p][0]], q[pairs[p][1]]) + dist(q[pairs[p][2]], q[pairs[p][3]]);
                if (dd < bd) { bd = dd; best = p; }
            }
            const int a = q[pairs[best][0]], b = q[pairs[best][1]], c = q[pairs[best][2]], d = q[pairs[best][3]];
            const int x = lca(a, b), y = lca(c, d);
            int anchor;
            auto anc = [&](int hi, int lo) { while (depth[lo] > depth[hi]) lo = t.parent[lo]; return lo == hi; };
            if (anc(y, x)) {                    // ((a,b),c),d: the anchors are x and where the nearer of c, d joins
                const int u1 = lca(x, c), u2 = lca(x, d);
                anchor = depth[u1] > depth[u2] ? u1 : u2;
            } else if (anc(x, y)) {
                const int u1 = lca(y, a), u2 = lca(y, b);
                anchor = depth[u1] > depth[u2] ? u1 : u2;
            } else {
                anchor = lca(x, y);
            }
            std::vector<int> key{anchor, s[0], s[1], s[2], s[3]};
            std::sort(key.begin() + 1, key.end());
            if (std::find(seen.begin(), seen.end(), key) != seen.end()) continue;
            seen.push_back(key);
            const int ua = u.unit_of[t.species[a]], ub = u.unit_of[t.species[b]], uc = u.unit_of[t.species[c]], ud = u.unit_of[t.species[d]];
            if (ua == ub || ua == uc || ua == ud || ub == uc || ub == ud || uc == ud) continue;
            // locus-aware weight at the anchor
            std::vector<double> coeff(n, 0.0);
            for (size_t j2 = 0; j2 < u.sp.dummies.size(); ++j2) nested(pool, u.sp.dummies[j2], 1, present[anchor], coeff);
            double w = 1;
            for (int leaf : {a, b, c, d}) {
                const int sp = t.species[leaf];
                if (u.unit_of[sp] >= R) w /= coeff[sp];
            }
            const int pa = side_of_unit[ua], pb = side_of_unit[ub], pc = side_of_unit[uc], pd = side_of_unit[ud];
            if (debug) std::printf("  class tree %zu anchor %d: %d%d|%d%d species %d,%d|%d,%d units %d,%d|%d,%d w %.4g\n", g, anchor, 0,0,0,0,
                                   t.species[a], t.species[b], t.species[c], t.species[d], ua, ub, uc, ud, w);
            if (pa == pb && pc == pd && pa != pc) out.sat += w;
            else if ((pa == pc && pb == pd && pa != pb) || (pa == pd && pb == pc && pa != pb)) out.vio += w;
        }
    }
    return out;
}

// the unrooted tree's non-trivial branches -> support: a branch is the sorted keys of the leaves on the side
// without the smallest key; the two branches at a two-child root are one (same_branch_support)
std::map<std::vector<int>, double> branch_supports(const FamilyTree& t, const std::function<int(int)>& key) {
    std::vector<std::vector<int>> below(t.parent.size());
    std::vector<int> all;
    for (int v : t.postorder()) {
        if (t.leaf(v)) { below[v] = {key(v)}; all.push_back(key(v)); continue; }
        for (int c : t.children[v]) below[v].insert(below[v].end(), below[c].begin(), below[c].end());
    }
    std::sort(all.begin(), all.end());
    std::map<std::vector<int>, double> out;
    for (int v : t.postorder()) {
        if (t.leaf(v) || v == t.root) continue;
        std::vector<int> side = below[v];
        std::sort(side.begin(), side.end());
        if (side.size() < 2 || side.size() + 2 > all.size()) continue;
        if (std::binary_search(side.begin(), side.end(), all[0])) {
            std::vector<int> comp;
            std::set_difference(all.begin(), all.end(), side.begin(), side.end(), std::back_inserter(comp));
            side.swap(comp);
        }
        auto it = out.find(side);
        if (it == out.end()) out.emplace(side, t.support[v]);
        else it->second = same_branch_support(it->second, t.support[v]);
    }
    return out;
}

// the unrooted tree's branches (terminal ones too) -> length, keyed as in branch_supports; the two branches at a
// two-child root are one (their lengths add)
std::map<std::vector<int>, double> branch_lengths(const FamilyTree& t, const std::function<int(int)>& key) {
    std::vector<std::vector<int>> below(t.parent.size());
    std::vector<int> all;
    for (int v : t.postorder()) {
        if (t.leaf(v)) { below[v] = {key(v)}; all.push_back(key(v)); continue; }
        for (int c : t.children[v]) below[v].insert(below[v].end(), below[c].begin(), below[c].end());
    }
    std::sort(all.begin(), all.end());
    std::map<std::vector<int>, double> out;
    for (int v : t.postorder()) {
        if (v == t.root) continue;
        std::vector<int> side = below[v];
        std::sort(side.begin(), side.end());
        if (std::binary_search(side.begin(), side.end(), all[0])) {
            std::vector<int> comp;
            std::set_difference(all.begin(), all.end(), side.begin(), side.end(), std::back_inserter(comp));
            side.swap(comp);
        }
        auto it = out.find(side);
        if (it == out.end()) out.emplace(side, t.length[v]);
        else it->second = combine_length(it->second, t.length[v]);
    }
    return out;
}

bool same_supports(const std::map<std::vector<int>, double>& a, const std::map<std::vector<int>, double>& b, double tol = 1e-12) {
    if (a.size() != b.size()) return false;
    for (auto ia = a.begin(), ib = b.begin(); ia != a.end(); ++ia, ++ib) {
        if (ia->first != ib->first) return false;
        if (std::isnan(ia->second) != std::isnan(ib->second)) return false;
        if (!std::isnan(ia->second) && std::fabs(ia->second - ib->second) > tol) return false;
    }
    return true;
}

// a two-child root with an internal child becomes a three-child root (as FastTree writes unrooted trees)
void unroot_like_fasttree(FamilyTree& t) {
    if (t.children[t.root].size() != 2) return;
    const int c = t.children[t.root][1];
    if (t.leaf(c)) return;
    t.children[t.root].pop_back();
    for (int g : t.children[c]) { t.children[t.root].push_back(g); t.parent[g] = t.root; }
    t.children[c].clear();
    t.parent[c] = -1;
}

bool close(double a, double b, double scale) { return std::fabs(a - b) <= 1e-9 * std::max({1.0, std::fabs(a), std::fabs(b), scale}); }

}  // namespace

int main(int argc, char** argv) {
    const uint64_t seed = argc > 1 ? std::stoull(argv[1]) : 1;
    const int trials = argc > 2 ? std::stoi(argv[2]) : 300;
    rng.seed(seed);
    ThreadPool tp(3);
    int fails = 0, checks = 0;
    for (int trial = 0; trial < trials; ++trial) {
        const bool single = trial % 5 == 4;        // complete single-copy trees: also compare with Scorer
        const int n = uni(4, 9);
        const int k = uni(1, 4);
        std::vector<FamilyTree> trees;
        std::vector<std::vector<char>> spec;
        for (int g = 0; g < k; ++g) {
            trees.push_back(random_tree(single ? n : uni(4, 13), n, single));
            spec.push_back(disco_tag(trees.back(), n));
        }
        const GdlData data = build_gdl_data(trees, spec, n, nullptr, true);
        DummyPool pool;
        const Units u = random_units(n, pool, trial % 7 == 0);
        debug = std::getenv("GDL_DEBUG") && std::stoi(std::getenv("GDL_DEBUG")) == trial;
        if (debug) {
            Taxa tx;
            for (int s2 = 0; s2 < n; ++s2) tx.add(std::to_string(s2));
            for (size_t g = 0; g < trees.size(); ++g) {
                std::printf("tree %zu: %s  tags:", g, newick(trees[g], tx).c_str());
                for (int v : trees[g].postorder()) if (!trees[g].leaf(v)) std::printf(" %d%s", v, spec[g][v] ? "S" : "D");
                std::printf("\n");
            }
            std::printf("reals:");
            for (int r : u.sp.reals) std::printf(" %d", r);
            for (int id : u.sp.dummies) std::printf("  dummy %s", pool.desc(id).c_str());
            std::printf("\nanchors:");
            for (int a2 = 0; a2 < data.anchors(); ++a2) std::printf(" (%d,%d|%d)x%g", data.a0[a2], data.a1[a2], data.ak[a2], data.mult[a2]);
            std::printf("\ncomponents:");
            for (int c2 = n; c2 < data.components(); ++c2) {
                std::printf(" %d=[", c2);
                for (int e = 0; e < data.nchildren(c2); ++e) std::printf("%s%d", e ? "," : "", data.children(c2)[e]);
                std::printf("]");
            }
            std::printf("\n");
        }
        const int R = static_cast<int>(u.sp.reals.size()), D = static_cast<int>(u.sp.dummies.size());
        std::vector<int> side(R + D);
        for (int& x : side) x = uni(0, 1);
        std::vector<int8_t> pr(side.begin(), side.begin() + R), pd(side.begin() + R, side.end());
        GdlScorer::level_threads = 2;                             // (tp has 3 threads)
        GdlScorer::level_min = trial % 4 == 3 ? 0 : 1 << 16;    // half the threaded trials: the DAG loops by levels,
        GdlScorer::level_block = trial % 8 == 3 ? 1 : 1024;     //   half of those in blocks of one component
        GdlScorer sc(data);
        if (trial % 2) sc.set_pool(&tp);
        sc.setup(u.sp, pool);
        sc.set_partition(pr, pd);
        const SatVio base = brute(trees, spec, n, u, pool, side);
        const double ref = base.sat - base.vio;
        std::vector<double> gr, gd;
        const double s1 = sc.gains(gr, gd);
        auto fail = [&](const std::string& what, double got, double want) {
            if (fails < 15) std::printf("trial %d (n=%d, k=%d, R=%d, D=%d): %s: got %.12g, want %.12g\n", trial, n, k, R, D, what.c_str(), got, want);
            ++fails;
        };
        if (trial % 2) {                          // the DAG loops by levels give the serial loops' sums to the bit
            const int keep = GdlScorer::level_min;
            GdlScorer::level_min = keep == 0 ? 1 << 16 : 0;
            std::vector<double> gr2, gd2;
            const double s2 = sc.gains(gr2, gd2);
            GdlScorer::level_min = keep;
            ++checks;
            const bool same = std::memcmp(&s1, &s2, sizeof s1) == 0 && gr.size() == gr2.size() && gd.size() == gd2.size() &&
                              std::memcmp(gr.data(), gr2.data(), gr.size() * sizeof(double)) == 0 &&
                              std::memcmp(gd.data(), gd2.data(), gd.size() * sizeof(double)) == 0;
            if (!same) fail("levels vs serial loops: not the same bits", s2, s1);
        }
        // scores along a random sequence of real and dummy moves (score_moves) from all units on side 0, at kappa 1
        // and 0.5; afterwards the scorer holds the last bipartition
        auto check_moves = [&](GdlScorer& g, const Units& gu, const std::string& who) {
            const int gR = g.reals(), gD = g.dummies();
            for (const double kap : {1.0, 0.5}) {
                MoveSeq ms;
                std::vector<int> cur(gR + gD, 0);
                std::vector<double> want;
                for (int q = 0; q < 6; ++q) {
                    for (int y = 0; y < gR + gD; ++y)
                        if (uni(0, q == 0 ? 1 : 3) == 0) { ms.units.push_back(y); cur[y] ^= 1; }
                    ms.off.push_back(static_cast<int>(ms.units.size()));
                    const SatVio m = brute(trees, spec, n, gu, pool, cur);
                    want.push_back((2 - kap) * m.sat - kap * m.vio);
                }
                g.set_kappa(kap);
                std::vector<double> got;
                g.score_moves(ms, got);
                for (int q = 0; q < ms.steps(); ++q) {
                    ++checks;
                    if (!close(got[q], want[q], g.scale())) fail(who + " moves step " + std::to_string(q), got[q], want[q]);
                }
                bool held = close(g.score(), want.back(), g.scale());
                for (int y = 0; y < gR + gD; ++y) held = held && (y < gR ? g.part_real(y) : g.part_dummy(y - gR)) == cur[y];
                ++checks;
                if (!held) fail(who + " moves: state afterwards", g.score(), want.back());
                g.set_kappa(1);
            }
        };
        ++checks;
        if (!close(s1, ref, sc.scale())) fail("score", s1, ref);
        if (!close(sc.score(), ref, sc.scale())) fail("score()", sc.score(), ref);
        sc.set_kappa(0);
        if (!close(sc.score(), 2 * base.sat, sc.scale())) fail("kappa 0", sc.score(), 2 * base.sat);
        sc.set_kappa(1);
        for (int x = 0; x < R + D; ++x) {
            std::vector<int> s2 = side;
            s2[x] ^= 1;
            const SatVio m = brute(trees, spec, n, u, pool, s2);
            const double want = (m.sat - m.vio) - ref, got = x < R ? gr[x] : gd[x - R];
            ++checks;
            if (!close(got, want, sc.scale())) fail(std::string(x < R ? "real" : "dummy") + " gain " + std::to_string(x < R ? x : x - R), got, want);
        }
        // swaps, then a batch of random bipartitions
        const int x = uni(0, R + D - 1);
        if (x < R) sc.swap_real(x); else sc.swap_dummy(x - R);
        std::vector<int> s3 = side;
        s3[x] ^= 1;
        {
            const SatVio m = brute(trees, spec, n, u, pool, s3);
            ++checks;
            if (!close(sc.score(), m.sat - m.vio, sc.scale())) fail("after swap", sc.score(), m.sat - m.vio);
        }
        ScoreBatch batch;
        std::vector<std::vector<int>> parts;
        for (int q = 0; q < 3; ++q) {
            std::vector<int> s4(R + D);
            for (int& y : s4) y = uni(0, 1);
            parts.push_back(s4);
            for (int y : s4) batch.sides.push_back(static_cast<int8_t>(y));
            batch.reset.push_back(1);
            batch.off.push_back(0);
        }
        std::vector<double> out;
        sc.scores(batch, out);
        for (int q = 0; q < 3; ++q) {
            const SatVio m = brute(trees, spec, n, u, pool, parts[q]);
            ++checks;
            if (!close(out[q], m.sat - m.vio, sc.scale())) fail("batch " + std::to_string(q), out[q], m.sat - m.vio);
        }
        check_moves(sc, u, "parent");
        // the two children of the bipartition `side`, as Search divides: set up from this scorer's active anchors
        // (setup_child) they must keep the same anchors as a set-up from all anchors (an anchor dropped here has no
        // class in the child either), and score and gain as the reference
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
            GdlScorer ch(data), all(data);
            if (trial % 2) ch.set_pool(&tp);
            ch.setup_child(cu.sp, sc, s);
            all.setup(cu.sp, pool);
            ++checks;
            if (ch.active_anchors() != all.active_anchors())
                fail("child " + std::to_string(s) + " active anchors", ch.active_anchors(), all.active_anchors());
            std::vector<int> cside(cR + cD);
            for (int& y : cside) y = uni(0, 1);
            ch.set_partition(std::vector<int8_t>(cside.begin(), cside.begin() + cR), std::vector<int8_t>(cside.begin() + cR, cside.end()));
            const SatVio cb = brute(trees, spec, n, cu, pool, cside);
            std::vector<double> cgr, cgd;
            const double cs1 = ch.gains(cgr, cgd);
            ++checks;
            if (!close(cs1, cb.sat - cb.vio, ch.scale())) fail("child " + std::to_string(s) + " score", cs1, cb.sat - cb.vio);
            ch.set_kappa(0);
            ++checks;
            if (!close(ch.score(), 2 * cb.sat, ch.scale())) fail("child " + std::to_string(s) + " kappa 0", ch.score(), 2 * cb.sat);
            ch.set_kappa(1);
            for (int y = 0; y < cR + cD; ++y) {
                std::vector<int> c2 = cside;
                c2[y] ^= 1;
                const SatVio m = brute(trees, spec, n, cu, pool, c2);
                const double want = (m.sat - m.vio) - (cb.sat - cb.vio), got = y < cR ? cgr[y] : cgd[y - cR];
                ++checks;
                if (!close(got, want, ch.scale())) fail("child " + std::to_string(s) + " gain " + std::to_string(y), got, want);
            }
            check_moves(ch, cu, "child " + std::to_string(s));
        }
        if (single) {
            // the same trees as an unrooted single-copy forest: the wQFM-TREE objective must agree
            Taxa taxa;
            for (int s = 0; s < n; ++s) taxa.add(std::to_string(s));
            std::vector<ParsedTree> parsed;
            for (const auto& t : trees) parsed.push_back(parse_newick(newick(t, taxa)));
            const Forest f = make_forest(parsed, taxa);
            Scorer ref_sc(f, true);
            ref_sc.setup(u.sp, pool);
            ref_sc.set_partition(pr, pd);
            std::vector<double> rr, rd;
            const double rs = ref_sc.gains(rr, rd);
            ++checks;
            if (!close(s1, rs, sc.scale())) fail("vs Scorer", s1, rs);
            for (int y = 0; y < R; ++y) if (!close(gr[y], rr[y], sc.scale())) fail("vs Scorer real gain", gr[y], rr[y]);
            for (int y = 0; y < D; ++y) if (!close(gd[y], rd[y], sc.scale())) fail("vs Scorer dummy gain", gd[y], rd[y]);
        }
    }
    // branch supports through Newick, parsing, polytomy resolution and DISCO rerooting
    int sup_fails = 0, rerooted = 0;
    for (int trial = 0; trial < trials; ++trial) {
        const bool single = trial % 2 == 0;      // unique species: also compare with the tree before writing it
        const int n = single ? uni(4, 14) : uni(3, 8);
        FamilyTree t = random_tree(single ? n : uni(4, 16), n, single);
        random_supports(t);
        random_lengths(t);
        unroot_like_fasttree(t);
        Taxa taxa;
        for (int x = 0; x < n; ++x) taxa.add(std::to_string(x));
        FamilyTree p = family_tree(parse_newick(newick(t, taxa, true, true)), SpeciesMap{}, taxa);
        resolve_polytomies_dendropy(p);
        const auto before = branch_supports(p, [&](int v) { return v; });
        const auto before_len = branch_lengths(p, [&](int v) { return v; });
        auto root_side = [&]() {              // the leaves below the root's first child
            std::vector<int> side, st{p.children[p.root][0]};
            while (!st.empty()) {
                const int v = st.back();
                st.pop_back();
                if (p.leaf(v)) side.push_back(v);
                for (int c : p.children[v]) st.push_back(c);
            }
            std::sort(side.begin(), side.end());
            return side;
        };
        const std::vector<int> r0 = root_side();
        disco_root(p, n);
        std::vector<int> r1 = root_side(), all1;
        for (int v : p.postorder()) if (p.leaf(v)) all1.push_back(v);
        std::sort(all1.begin(), all1.end());
        std::vector<int> r1c;
        std::set_difference(all1.begin(), all1.end(), r1.begin(), r1.end(), std::back_inserter(r1c));
        rerooted += r1 != r0 && r1c != r0;    // the root moved to another branch
        ++checks;
        if (!same_supports(before, branch_supports(p, [&](int v) { return v; }))) {
            if (sup_fails++ < 5) std::printf("supports trial %d: changed by rerooting: %s\n", trial, newick(t, taxa, true).c_str());
        }
        ++checks;
        if (!same_supports(before_len, branch_lengths(p, [&](int v) { return v; }), 1e-12))
            if (sup_fails++ < 5) std::printf("lengths trial %d: changed by rerooting: %s\n", trial, newick(t, taxa, true, true).c_str());
        if (single) {
            ++checks;
            auto by_species = [](const FamilyTree& f) { return branch_supports(f, [&](int v) { return f.species[v]; }); };
            if (!same_supports(by_species(t), by_species(p), 1e-6))     // Newick keeps 6 significant digits
                if (sup_fails++ < 5) std::printf("supports trial %d: changed by parsing/resolution: %s\n", trial, newick(t, taxa, true).c_str());
            auto len_by_species = [](const FamilyTree& f) { return branch_lengths(f, [&](int v) { return f.species[v]; }); };
            ++checks;
            if (!same_supports(len_by_species(t), len_by_species(p), 1e-5))
                if (sup_fails++ < 5) std::printf("lengths trial %d: changed by parsing/resolution: %s\n", trial, newick(t, taxa, true, true).c_str());
        }
    }
    fails += sup_fails;
    std::printf("support and length survival: %d trees, %d with the root moved to another branch\n", trials, rerooted);
    std::printf("%d trials, %d checks, %d failures\n", trials, checks, fails);
    return fails ? 1 : 0;
}
