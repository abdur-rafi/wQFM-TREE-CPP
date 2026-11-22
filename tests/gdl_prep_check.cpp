// Parity check of the native GDL preprocessing against files written by the Java pipeline's Python tools.
//
// usage: gdl_prep_check <input trees> [--resolved REF] [--rooted REF] [--decomp REF] [--consensus REF]
//                       [--delim C] [--min-leaves M]
//
// The input trees go through family_tree -> resolve_polytomies_dendropy -> disco_root -> disco_tag ->
// disco_decompose. Each given REF (one tree per line) is compared tree by tree, as rooted topologies with
// children sorted (resolved, rooted), and for the decomposition also in DISCO's output order. The consensus of the
// decomposed trees (greedy_consensus_family) is compared with PAUP's as unrooted splits.
// Exit status 0 iff everything compared equal.
#include <algorithm>
#include <fstream>
#include <set>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "../src/gdl_prep.hpp"

using namespace wqfm;

namespace {

std::vector<std::string> read_lines(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::vector<std::string> out;
    std::string line;
    while (std::getline(in, line))
        if (line.find('(') != std::string::npos) out.push_back(line);
    return out;
}

void collect_labels(const ParsedTree& p, const SpeciesMap& m, std::vector<std::string>& out) {
    for (size_t v = 0; v < p.label.size(); ++v)
        if (p.children[v].empty()) out.push_back(m.species(p.label[v]));
}

int compare(const char* what, const std::vector<std::string>& mine, const std::vector<std::string>& ref_lines,
            const SpeciesMap& m, const Taxa& sp) {
    if (mine.size() != ref_lines.size()) {
        std::cout << what << ": " << mine.size() << " trees vs " << ref_lines.size() << " in the reference\n";
        return 1;
    }
    int bad = 0;
    for (size_t i = 0; i < mine.size(); ++i) {
        const std::string ref = canonical(family_tree(parse_newick(ref_lines[i]), m, sp), sp);
        if (ref != mine[i]) {
            if (bad < 3) std::cout << what << ": tree " << i + 1 << " differs\n  mine: " << mine[i].substr(0, 300)
                                   << "\n  ref:  " << ref.substr(0, 300) << "\n";
            ++bad;
        }
    }
    std::cout << what << ": " << mine.size() - bad << "/" << mine.size() << " trees equal\n";
    return bad ? 1 : 0;
}

// nontrivial splits of a single-copy tree on all n species, each as the side without species 0
std::set<std::vector<int>> splits(const FamilyTree& t, int n) {
    std::vector<std::vector<int>> below(t.parent.size());
    std::set<std::vector<int>> out;
    for (int v : t.postorder()) {
        if (t.leaf(v)) {
            below[v] = {t.species[v]};
            continue;
        }
        for (int c : t.children[v]) below[v].insert(below[v].end(), below[c].begin(), below[c].end());
        if (v == t.root) continue;
        std::vector<int> side = below[v];
        std::sort(side.begin(), side.end());
        if (side.size() < 2 || static_cast<int>(side.size()) > n - 2) continue;
        if (side[0] == 0) {
            std::vector<int> comp;
            for (int x = 1, i = 1; x < n; ++x) {
                while (i < static_cast<int>(side.size()) && side[i] < x) ++i;
                if (i == static_cast<int>(side.size()) || side[i] != x) comp.push_back(x);
            }
            side.swap(comp);
        }
        out.insert(side);
    }
    return out;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 2) {
            std::cerr << "usage: gdl_prep_check <input trees> [--resolved REF] [--rooted REF] [--decomp REF] [--delim C] [--min-leaves M]\n";
            return 2;
        }
        std::string in = argv[1], resolved_ref, rooted_ref, decomp_ref, cons_ref;
        SpeciesMap m;
        int min_leaves = 4;
        for (int i = 2; i < argc; ++i) {
            const std::string a = argv[i];
            auto next = [&]() -> std::string {
                if (i + 1 >= argc) throw std::runtime_error(a + " needs a value");
                return argv[++i];
            };
            if (a == "--resolved") resolved_ref = next();
            else if (a == "--rooted") rooted_ref = next();
            else if (a == "--decomp") decomp_ref = next();
            else if (a == "--consensus") cons_ref = next();
            else if (a == "--delim") m.delim = next()[0];
            else if (a == "--min-leaves") min_leaves = std::stoi(next());
            else throw std::runtime_error("unknown option " + a);
        }
        const std::vector<std::string> lines = read_lines(in);
        std::vector<ParsedTree> parsed;
        std::vector<std::string> labels;
        for (const auto& l : lines) {
            parsed.push_back(parse_newick(l));
            collect_labels(parsed.back(), m, labels);
        }
        const Taxa sp = java_species_order(labels);
        const int n = sp.size();
        std::vector<std::string> res, roo, dec;
        std::vector<FamilyTree> pieces;
        long dup_nodes = 0, spec_nodes = 0;
        for (const auto& p : parsed) {
            FamilyTree t = family_tree(p, m, sp);
            resolve_polytomies_dendropy(t);
            res.push_back(canonical(t, sp));
            disco_root(t, n);
            roo.push_back(canonical(t, sp));
            const std::vector<char> tags = disco_tag(t, n);
            for (int v : t.postorder())
                if (!t.leaf(v)) (tags[v] ? spec_nodes : dup_nodes)++;
            for (auto& d : disco_decompose(t, tags, n, min_leaves)) {
                dec.push_back(canonical(d, sp));
                pieces.push_back(std::move(d));
            }
        }
        std::cout << lines.size() << " trees, " << n << " species, " << spec_nodes << " speciation and " << dup_nodes
                  << " duplication nodes, " << dec.size() << " decomposed trees\n";
        // reference files hold species labels only (DISCO relabels leaves), so read them with no delimiter
        const SpeciesMap plain;
        int bad = 0;
        if (!resolved_ref.empty()) {
            // the resolved reference still has gene labels: map them like the input
            bad |= compare("resolved", res, read_lines(resolved_ref), m, sp);
        }
        if (!rooted_ref.empty()) bad |= compare("rooted", roo, read_lines(rooted_ref), plain, sp);
        if (!decomp_ref.empty()) bad |= compare("decomposed", dec, read_lines(decomp_ref), plain, sp);
        if (!cons_ref.empty()) {
            const std::string mine = greedy_consensus_family(pieces, n, sp);
            const auto a = splits(family_tree(parse_newick(mine), plain, sp), n);
            const auto b = splits(family_tree(parse_newick(read_lines(cons_ref).at(0)), plain, sp), n);
            int common = 0;
            for (const auto& x : a) common += b.count(x);
            std::cout << "consensus: " << a.size() << " splits (PAUP " << b.size() << "), " << common << " shared, "
                      << a.size() - common << " only ours, " << b.size() - common << " only PAUP's\n";
            bad |= (common != static_cast<int>(a.size()) || common != static_cast<int>(b.size()));
        }
        return bad;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << "\n";
        return 2;
    }
}
