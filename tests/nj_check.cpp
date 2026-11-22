// Check of SimilarityStarts::nj_longest (--sim-single): on the path-length matrix of a random unrooted binary tree
// with random branch lengths (additive, so neighbour joining recovers the tree and its lengths exactly), the side
// and length of the longest internal branch must be the tree's. usage: nj_check [trials] [seed]
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <random>
#include <vector>

#include "similarity.hpp"

using namespace wqfm;

int main(int argc, char** argv) {
    const int trials = argc > 1 ? std::atoi(argv[1]) : 2000;
    std::mt19937_64 rng(argc > 2 ? std::strtoull(argv[2], nullptr, 10) : 1);
    std::uniform_real_distribution<double> len(0.05, 1.0);
    int bad = 0;
    for (int trial = 0; trial < trials; ++trial) {
        const int m = 4 + static_cast<int>(rng() % 60);
        // nodes 0..m-1 are leaves; build by inserting leaves into random edges of a 3-leaf star
        struct Edge { int a, b; double w; };
        std::vector<Edge> edges;
        int next = m;
        const int c0 = next++;
        for (int i = 0; i < 3; ++i) edges.push_back({i, c0, len(rng)});
        for (int leaf = 3; leaf < m; ++leaf) {
            const size_t e = rng() % edges.size();
            const int mid = next++;
            const Edge old = edges[e];
            const double f = 0.2 + 0.6 * static_cast<double>(rng() % 1000) / 1000;
            edges[e] = {old.a, mid, old.w * f};
            edges.push_back({mid, old.b, old.w * (1 - f)});
            edges.push_back({leaf, mid, len(rng)});
        }
        const int N = next;
        std::vector<std::vector<std::pair<int, double>>> adj(N);
        for (const auto& e : edges) { adj[e.a].push_back({e.b, e.w}); adj[e.b].push_back({e.a, e.w}); }
        std::vector<double> d(static_cast<size_t>(m) * m, 0.0);
        for (int s = 0; s < m; ++s) {
            std::vector<double> dist(N, -1);
            std::function<void(int, int, double)> dfs = [&](int v, int p, double x) {
                dist[v] = x;
                for (auto [u, w] : adj[v]) if (u != p) dfs(u, v, x + w);
            };
            dfs(s, -1, 0);
            for (int t = 0; t < m; ++t) d[static_cast<size_t>(s) * m + t] = dist[t];
        }
        // the true longest internal branch (both ends internal) and its side
        double best = -1;
        std::vector<int8_t> want;
        for (const auto& e : edges) {
            if (e.a < m || e.b < m || e.w <= best) continue;
            std::vector<int8_t> side(m, 0);
            std::function<void(int, int)> mark = [&](int v, int p) {
                if (v < m) side[v] = 1;
                for (auto [u, w] : adj[v]) if (u != p) mark(u, v);
            };
            mark(e.b, e.a);
            if (side[0]) for (auto& v : side) v ^= 1;
            best = e.w;
            want = side;
        }
        std::vector<int8_t> got;
        double glen = 0;
        const bool ok = SimilarityStarts::nj_longest(d, m, got, &glen);
        if (!ok || got != want || std::fabs(glen - best) > 1e-9 * std::max(1.0, best)) {
            ++bad;
            if (bad <= 5) std::printf("trial %d (m %d): ok %d, length %.12g expected %.12g, side %s\n", trial, m, ok, glen, best,
                                      got == want ? "same" : "DIFFERENT");
        }
    }
    std::printf("%d trials, %d mismatches\n", trials, bad);
    return bad ? 1 : 0;
}
