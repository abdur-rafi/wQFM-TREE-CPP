// Parity of GdlScorer with Java wQFM-GDL on real data, subproblem by subproblem.
//
// usage: gdl_java_check <rooted trees> <dump> [-t threads]
//
// <rooted trees>: the DISCO-rooted gene-family trees Java read (species labels, e.g. *-disco-rooted-cleaned.tre);
// <dump>: written by tools/gdl's Java build with -Dgdl.dump (GdlDump.java): every dumped subproblem's real taxa,
// nested dummy taxa and bipartition, with Java's score and gains. Each subproblem is rebuilt here and scored by
// GdlScorer; all values must agree to 1e-9 relative to the score's scale. Also reports how many speciation
// tripartitions Java's InternalNode key (which sorts the parent-side set in with the two child sets) merges.
#include <algorithm>
#include <chrono>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../src/gdl_prep.hpp"
#include "../src/gdl_scorer.hpp"
#include "../src/thread_pool.hpp"

using namespace wqfm;

namespace {

struct Dumped {
    int index = 0, level = 0;
    std::vector<std::pair<std::string, int>> reals;     // label, side
    std::vector<std::pair<int, std::string>> dummies;   // side, nested
    double score = 0;
    std::vector<double> gr, gd;
};

std::vector<Dumped> read_dump(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::vector<Dumped> out;
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream ss(line);
        std::string tag;
        ss >> tag;
        if (tag == "P") { out.emplace_back(); ss >> out.back().index >> out.back().level; }
        else if (tag == "R") { std::string l; int s; ss >> l >> s; out.back().reals.push_back({l, s}); }
        else if (tag == "D") { int s; std::string d; ss >> s >> d; out.back().dummies.push_back({s, d}); }
        else if (tag == "S") ss >> out.back().score;
        else if (tag == "GR") { std::string l; double g; ss >> l >> g; out.back().gr.push_back(g); }
        else if (tag == "GD") { int j; double g; ss >> j >> g; out.back().gd.push_back(g); }
    }
    return out;
}

// "{a,b,{c,{d}}}" -> DummyPool id (direct reals first, then nested dummies, as GdlDump prints them)
int parse_nested(const std::string& s, size_t& i, const Taxa& sp, DummyPool& pool) {
    if (s[i] != '{') throw std::runtime_error("bad dummy: " + s);
    ++i;
    std::vector<int> reals, subs;
    while (s[i] != '}') {
        if (s[i] == ',') { ++i; continue; }
        if (s[i] == '{') { subs.push_back(parse_nested(s, i, sp, pool)); continue; }
        size_t j = i;
        while (s[j] != ',' && s[j] != '}') ++j;
        const int t = sp.find(s.substr(i, j - i));
        if (t < 0) throw std::runtime_error("unknown species in dummy: " + s.substr(i, j - i));
        reals.push_back(t);
        i = j;
    }
    ++i;
    return pool.add(reals, subs);
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 3) {
            std::cerr << "usage: gdl_java_check <rooted trees> <dump> [-t threads]\n";
            return 2;
        }
        int threads = 1, bench = 0;
        for (int i = 3; i + 1 < argc; ++i) {
            if (std::string(argv[i]) == "-t") threads = std::stoi(argv[++i]);
            else if (std::string(argv[i]) == "--bench") bench = std::stoi(argv[++i]);
        }
        std::ifstream in(argv[1]);
        if (!in) throw std::runtime_error(std::string("cannot read ") + argv[1]);
        std::vector<ParsedTree> parsed;
        std::vector<std::string> labels;
        std::string line;
        while (std::getline(in, line)) {
            if (line.find('(') == std::string::npos) continue;
            parsed.push_back(parse_newick(line));
            for (size_t v = 0; v < parsed.back().label.size(); ++v)
                if (parsed.back().children[v].empty()) labels.push_back(parsed.back().label[v]);
        }
        const Taxa sp = java_species_order(labels);
        const int n = sp.size();
        const SpeciesMap plain;
        std::vector<FamilyTree> trees;
        std::vector<std::vector<char>> spec;
        for (const auto& p : parsed) {
            trees.push_back(family_tree(p, plain, sp));
            spec.push_back(disco_tag(trees.back(), n));
        }
        const GdlData data = build_gdl_data(trees, spec, n);
        // Java's key: the three sets sorted together
        std::map<std::array<int, 3>, std::set<int>> java_key;
        for (int a = 0; a < data.anchors(); ++a) {
            std::array<int, 3> k{data.a0[a], data.a1[a], data.ak[a]};
            std::sort(k.begin(), k.end());
            java_key[k].insert(a);
        }
        long merged = 0, merged_nodes = 0;
        for (const auto& [k, s] : java_key)
            if (s.size() > 1) {
                merged += static_cast<long>(s.size()) - 1;
                for (int a : s) merged_nodes += static_cast<long>(data.mult[a]);
            }
        std::printf("%d trees, %d species: %ld speciation and %ld duplication nodes, %d components, %d tripartitions; "
                    "Java's key merges %ld of them (covering %ld speciation nodes)\n",
                    data.k, n, data.speciation_nodes, data.duplication_nodes, data.components(), data.anchors(), merged, merged_nodes);

        ThreadPool tp(threads);
        int bad = 0, checked = 0;
        for (const Dumped& dp : read_dump(argv[2])) {
            DummyPool pool;
            Subproblem s;
            for (const auto& [l, side] : dp.reals) {
                const int t = sp.find(l);
                if (t < 0) throw std::runtime_error("unknown species " + l);
                s.reals.push_back(t);
                s.part_r.push_back(static_cast<int8_t>(side));
            }
            for (const auto& [side, desc] : dp.dummies) {
                size_t i = 0;
                s.dummies.push_back(parse_nested(desc, i, sp, pool));
                s.part_d.push_back(static_cast<int8_t>(side));
            }
            GdlScorer sc(data);
            sc.set_pool(&tp);
            sc.setup(s, pool);
            sc.set_partition(s.part_r, s.part_d);
            std::vector<double> gr, gd;
            const double score = sc.gains(gr, gd);
            if (bench > 0) {                   // time `bench` gain sweeps and score-only sweeps
                const auto t0 = std::chrono::steady_clock::now();
                for (int b = 0; b < bench; ++b) sc.gains(gr, gd);
                const auto t1 = std::chrono::steady_clock::now();
                for (int b = 0; b < bench; ++b) sc.score();
                const auto t2 = std::chrono::steady_clock::now();
                const double g = std::chrono::duration<double>(t1 - t0).count() / bench, sc_ = std::chrono::duration<double>(t2 - t1).count() / bench;
                std::printf("subproblem %d: %d active tripartitions (%d distinct); gains sweep %.2f ms (%.1f ns per tripartition), score sweep %.2f ms\n",
                            dp.index, sc.active_anchors(), sc.distinct_anchors(), g * 1e3, g * 1e9 / std::max(1, sc.active_anchors()), sc_ * 1e3);
            }
            const double mag = std::max({1.0, std::fabs(dp.score), std::fabs(score)});
            double worst = std::fabs(score - dp.score);
            for (size_t i = 0; i < gr.size(); ++i) worst = std::max(worst, std::fabs(gr[i] - dp.gr[i]));
            for (size_t j = 0; j < gd.size(); ++j) worst = std::max(worst, std::fabs(gd[j] - dp.gd[j]));
            const bool ok = worst <= 1e-9 * mag;
            bad += !ok;
            ++checked;
            if (!ok || dp.index < 3)
                std::printf("subproblem %d (level %d, %zu reals, %zu dummies, %d active tripartitions): score %.10g (Java %.10g), "
                            "largest difference %.3g (%s)\n", dp.index, dp.level, s.reals.size(), s.dummies.size(),
                            sc.active_anchors(), score, dp.score, worst, ok ? "ok" : "MISMATCH");
        }
        std::printf("%d subproblems checked, %d mismatches\n", checked, bad);
        return bad ? 1 : 0;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 2;
    }
}
