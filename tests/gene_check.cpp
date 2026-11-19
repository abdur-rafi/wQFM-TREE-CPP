// Brute-force check of SimilarityStarts::gene_splits (--sim-starts gene): on random subproblems (random real
// taxa, flat and nested dummies covering the other taxa), every bipartition with 2+ units per side of every
// gene tree and its number of trees, recounted on the uncompressed gene trees with the Eq. 1 weights, must equal
// what gene_splits finds on the scorer's compressed forest; the counts must not increase along the list.
// A side is the one away from the tree's real unit of lowest index, which takes the units missing from the tree
// and the dummies with half of their weight on each side.
// usage: gene_check <gene trees> [trials] [seed]
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <random>
#include <set>
#include <string>
#include <vector>

#include "forest.hpp"
#include "newick.hpp"
#include "scorer.hpp"
#include "similarity.hpp"
#include "units.hpp"

using namespace wqfm;

int main(int argc, char** argv) {
    if (argc < 2) { std::fprintf(stderr, "usage: gene_check <gene trees> [trials] [seed]\n"); return 2; }
    const int trials = argc > 2 ? std::atoi(argv[2]) : 20;
    std::mt19937_64 rng(argc > 3 ? std::strtoull(argv[3], nullptr, 10) : 1);
    std::ifstream in(argv[1]);
    std::vector<ParsedTree> trees;
    std::string line;
    while (std::getline(in, line))
        if (line.find('(') != std::string::npos) trees.push_back(parse_newick(line));
    Taxa taxa;
    for (const auto& t : trees) for (size_t v = 0; v < t.label.size(); ++v) if (t.children[v].empty()) taxa.add(t.label[v]);
    const Forest f = make_forest(trees, taxa);
    const int n = f.n;
    int bad = 0;
    long checked = 0;
    for (int trial = 0; trial < trials; ++trial) {
        std::vector<int> perm(n);
        for (int t = 0; t < n; ++t) perm[t] = t;
        std::shuffle(perm.begin(), perm.end(), rng);
        const int d = static_cast<int>(rng() % 5);                       // top-level dummies
        const int r = d ? 2 + static_cast<int>(rng() % std::max(1, n - 2 - 2 * d)) : n;
        DummyPool pool;
        Subproblem sp;
        sp.reals.assign(perm.begin(), perm.begin() + r);
        std::vector<std::vector<int>> groups(d);
        for (int i = r; i < n; ++i) groups[i - r < d ? i - r : rng() % d].push_back(perm[i]);
        for (auto& gr : groups) {
            if (gr.size() >= 3 && rng() % 2) {                          // nested: an inner dummy and more reals
                const size_t h = gr.size() / 2;
                const int inner = pool.add(std::vector<int>(gr.begin(), gr.begin() + h), {});
                sp.dummies.push_back(pool.add(std::vector<int>(gr.begin() + h, gr.end()), {inner}));
            } else {
                sp.dummies.push_back(pool.add(gr, {}));
            }
        }
        const int R = static_cast<int>(sp.reals.size()), D = static_cast<int>(sp.dummies.size()), m = R + D;
        if (m < 4) continue;
        sp.part_r.assign(R, 0);
        sp.part_d.assign(D, 0);
        Scorer sc(f, true);
        sc.setup(sp, pool);
        std::vector<int8_t> sides;
        std::vector<int> counts;
        SimilarityStarts::gene_splits(sc.forest(), R, D, static_cast<size_t>(-1), sides, counts);
        std::map<std::string, int> got;
        for (size_t q = 0; q < counts.size(); ++q) {
            std::string key(m, '0');
            for (int u = 0; u < m; ++u) key[u] = static_cast<char>('0' + sides[q * m + u]);
            if (key[0] != '0' || !got.emplace(key, counts[q]).second) { std::printf("trial %d: bad or repeated side\n", trial); ++bad; }
            if (q && counts[q] > counts[q - 1]) { std::printf("trial %d: counts increase\n", trial); ++bad; }
        }
        // brute force on the uncompressed trees
        std::vector<int> unit_of(n, -1);
        std::vector<double> w(n, 0.0), coeff(n, 0.0);
        for (int i = 0; i < R; ++i) { unit_of[sp.reals[i]] = i; w[sp.reals[i]] = 1; }
        for (int j = 0; j < D; ++j) {
            pool.coeffs(sp.dummies[j], 1.0, coeff);
            for (int t : pool[sp.dummies[j]].flat) { unit_of[t] = R + j; w[t] = 1.0 / coeff[t]; }
        }
        std::map<std::string, int> want;
        for (int g = 0; g < f.k; ++g) {
            const int off = f.tree_off[g], cnt = f.tree_off[g + 1] - off;
            std::vector<std::vector<int>> below(cnt);      // taxa below each node
            for (int v = 0; v < cnt; ++v) {
                const int gv = off + v;
                if (f.taxon[gv] >= 0) { below[v] = {f.taxon[gv]}; continue; }
                for (int e = f.child_off[gv]; e < f.child_off[gv + 1]; ++e) {
                    const auto& c = below[f.children[e] - off];
                    below[v].insert(below[v].end(), c.begin(), c.end());
                }
            }
            std::vector<double> tot(m, 0.0);
            std::set<int> present;
            for (int t : below[cnt - 1]) if (unit_of[t] >= 0) { tot[unit_of[t]] += w[t]; present.insert(unit_of[t]); }
            if (present.size() < 4) continue;               // the compressed forest drops such trees
            int r0 = R;
            for (int u : present) if (u < R) r0 = std::min(r0, u);
            if (r0 == R) continue;                          // no real unit: no candidates
            std::set<std::string> mine;
            for (int v = 0; v + 1 < cnt; ++v) {
                std::vector<double> bw(m, 0.0);
                for (int t : below[v]) if (unit_of[t] >= 0) bw[unit_of[t]] += w[t];
                // the side away from the reference unit (the tree's real unit of lowest index; ties and missing
                // units go with it)
                const bool rb = bw[r0] > 0;
                std::string key(m, '0');
                int c = 0;
                for (int u = 0; u < m; ++u) {
                    bool b;
                    if (u < R) b = rb ? tot[u] > 0 && bw[u] == 0 : bw[u] > 0;
                    else {
                        const double x = 2 * bw[u] - tot[u], eps = 1e-9 * tot[u];
                        b = tot[u] > 0 && (rb ? x < -eps : x > eps);
                    }
                    if (b) { key[u] = '1'; ++c; }
                }
                if (c < 2 || c > m - 2) continue;
                if (key[0] == '1') for (char& x : key) x = x == '1' ? '0' : '1';
                mine.insert(key);
            }
            for (const auto& k : mine) ++want[k];
        }
        ++checked;
        if (got != want) {
            ++bad;
            int only_got = 0, only_want = 0, differ = 0;
            for (const auto& [k, c] : got) { auto it = want.find(k); if (it == want.end()) ++only_got; else if (it->second != c) ++differ; }
            for (const auto& [k, c] : want) if (!got.count(k)) ++only_want;
            std::printf("trial %d (R %d, D %d): %zu found, %zu expected; only found %d, only expected %d, other count %d\n",
                        trial, R, D, got.size(), want.size(), only_got, only_want, differ);
        }
    }
    std::printf("%d taxa, %d trees: %ld subproblems checked, %d mismatches\n", n, f.k, checked, bad);
    return bad ? 1 : 0;
}
