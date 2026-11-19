// Brute-force check of SimilarityStarts' taxon matrices (--sim-starts): internode distances by BFS on each
// unrooted gene tree (a degree-2 root suppressed) and the quartet sibling fraction from the four-point
// condition on those distances. usage: sim_check <gene trees> [max trees]
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <queue>
#include <string>
#include <vector>

#include "forest.hpp"
#include "newick.hpp"
#include "similarity.hpp"

using namespace wqfm;

int main(int argc, char** argv) {
    if (argc < 2) { std::fprintf(stderr, "usage: sim_check <gene trees> [max trees]\n"); return 2; }
    const int maxk = argc > 2 ? std::atoi(argv[2]) : 1 << 30;
    std::ifstream in(argv[1]);
    std::vector<ParsedTree> trees;
    std::string line;
    while (std::getline(in, line) && static_cast<int>(trees.size()) < maxk)
        if (line.find('(') != std::string::npos) trees.push_back(parse_newick(line));
    Taxa taxa;
    for (const auto& t : trees) for (size_t v = 0; v < t.label.size(); ++v) if (t.children[v].empty()) taxa.add(t.label[v]);
    const Forest f = make_forest(trees, taxa);
    const int n = f.n;
    const SimilarityStarts sim(f, SimilarityStarts::parse("all"));

    std::vector<double> dsum(static_cast<size_t>(n) * n, 0), qsum(dsum), qden(dsum), cnt(dsum);
    for (int g = 0; g < f.k; ++g) {
        const int off = f.tree_off[g], m = f.tree_off[g + 1] - off, root = m - 1;
        std::vector<std::vector<int>> adj(m);
        for (int v = 0; v < m; ++v)
            for (int e = f.child_off[v + off]; e < f.child_off[v + off + 1]; ++e) {
                const int c = f.children[e] - off;
                adj[v].push_back(c);
                adj[c].push_back(v);
            }
        if (adj[root].size() == 2) {           // suppress a degree-2 root
            const int a = adj[root][0], b = adj[root][1];
            for (int& x : adj[a]) if (x == root) x = b;
            for (int& x : adj[b]) if (x == root) x = a;
            adj[root].clear();
        }
        std::vector<int> leaves, tax;
        for (int v = 0; v < m; ++v) if (f.taxon[v + off] >= 0) { leaves.push_back(v); tax.push_back(f.taxon[v + off]); }
        const int L = static_cast<int>(leaves.size());
        std::vector<std::vector<int>> d(L, std::vector<int>(L));
        for (int i = 0; i < L; ++i) {
            std::vector<int> dist(m, -1);
            std::queue<int> q;
            dist[leaves[i]] = 0;
            q.push(leaves[i]);
            while (!q.empty()) {
                const int v = q.front();
                q.pop();
                for (int w : adj[v]) if (dist[w] < 0) { dist[w] = dist[v] + 1; q.push(w); }
            }
            for (int j = 0; j < L; ++j) d[i][j] = dist[leaves[j]];
        }
        const double den = (L - 2.0) * (L - 3.0) / 2;
        for (int i = 0; i < L; ++i)
            for (int j = 0; j < L; ++j) {
                if (i == j) continue;
                const size_t ab = static_cast<size_t>(tax[i]) * n + tax[j];
                dsum[ab] += d[i][j];
                cnt[ab] += 1;
                qden[ab] += den;
                for (int c = 0; c < L; ++c) {
                    if (c == i || c == j) continue;
                    for (int e = c + 1; e < L; ++e) {
                        if (e == i || e == j) continue;
                        const int s = d[i][j] + d[c][e];
                        if (s < d[i][c] + d[j][e] && s < d[i][e] + d[j][c]) qsum[ab] += 1;
                    }
                }
            }
    }
    double worst_d = 0, worst_q = 0;
    for (int a = 0; a < n; ++a)
        for (int b = 0; b < n; ++b) {
            if (a == b) continue;
            const size_t ab = static_cast<size_t>(a) * n + b;
            if (!cnt[ab]) continue;
            worst_d = std::max(worst_d, std::fabs(dsum[ab] / cnt[ab] - sim.dist()[ab]));
            worst_q = std::max(worst_q, std::fabs(1 - qsum[ab] / qden[ab] - sim.quartet()[ab]));
        }
    std::printf("%d taxa, %d trees: max |dist error| %.3g, max |quartet error| %.3g\n", n, f.k, worst_d, worst_q);
    return worst_d < 1e-9 && worst_q < 1e-9 ? 0 : 1;
}
