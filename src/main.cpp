// wqfm-tree: species tree estimation from gene trees with the wQFM-TREE algorithm.
//
// usage: wqfm-tree -i <gene trees> -o <output> [-c <consensus tree>] [-t threads] [--relative-eps]
//                  [--resolve-polytomies] [--taxa-order <file>] [--trace <file>] [--replay <java trace>]
//                  [--subproblem-log <file>]
//        GDL mode (wQFM-GDL-T, multi-copy gene-family trees; see docs/gdl-usage.md):
//        wqfm-tree -i <gene-family trees> -o <output> [--mode auto|gdl] [--species-delim C] [-a <gene-species map>]
//                  [-c <consensus tree>] [--write-consensus <file>] [--write-rooted <file>] [--write-decomposed <file>]
//                  [-t threads] [--weight support|length|hybrid] ...
//
//   -i            gene trees, one Newick tree per line (branch lengths and supports are used only with --weight)
//   --mode        auto (default): GDL mode if a species occurs twice in a gene tree; tree: wQFM-TREE; gdl: GDL mode
//   --species-delim C  the species of a leaf is the text before the first C; -a: a "gene species" map file (first)
//   --write-rooted, --write-decomposed  GDL mode: the DISCO-rooted gene-family trees, the decomposed single-copy trees
//   -c            greedy consensus of the gene trees (e.g. PAUP's, as in run.sh); default: built in
//                 (complete gene trees only; PAUP may break frequency ties differently)
//   --write-consensus  write the consensus tree used
//   --resolve-polytomies  resolve gene-tree polytomies arbitrarily before the search, as
//                 runResolvingPolytomy.sh did (DendroPy: join the first two children until two remain).
//                 The built-in consensus still uses the unresolved trees, as that script's PAUP run did.
//   --taxa-order  "id label" lines, or a Java trace ("T id label" lines). Taxon ids decide ties, and
//                 the Java version numbers taxa in HashSet order; pass its order to reproduce it.
//                 Default: order of first appearance in the gene trees.
//   --trace       write a step-by-step trace (format shared with the instrumented Java build)
//   --replay      follow the decisions recorded in a Java trace (validation; implies its taxa order)
//   --subproblem-log  one tab-separated line per subproblem: real and dummy taxa, score of the initial
//                 bipartition, score after FM, FM passes, 1 if FM changed the bipartition, the weight T of
//                 the quartets with two units on each side before and after FM (analysis)
//   -t            threads (default 1); the tree does not depend on it. Every FM move ends with a
//                 parallel loop, so keep the threads of concurrent jobs within the core count.
//   --quiet        no progress messages (stderr); --progress N prints the search progress every N seconds
//   --relative-eps FM keeps a longer prefix only if it beats the best by 1e-5 + 1e-12 * (sum of
//                 |gain| so far) instead of Java's 1e-5 (robust to rounding at large score scales;
//                 may differ from the Java version)
//   --fm-patience K  end an FM pass after K moves in a row without a new best prefix instead of moving
//                 every unit (faster; may differ from the Java version; 0: off, the default)
//   --fm-keep-flips  count an FM pass whose best prefix moves every unit as an improvement and start
//                 another pass, as Java does. By default it ends the subproblem's FM: it is the same
//                 bipartition with the sides swapped, its gain is rounding (same trees, faster)
//   --no-compress score on the full gene trees instead of the per-subproblem compressed ones (testing)
//   --kappa K, --power P, --dummy-gamma G  experimental objectives: maximise (2F - K T) / T^P, where
//                 F = satisfied + unresolved/2 and T = all quartets with two units per side (K = 1, P = 0:
//                 satisfied - violated; K = 2a/(1+a): satisfied - a violated), and weight the real taxa
//                 under a dummy taxon of m members by m^(G-1) per level (G = 0: total weight 1);
//                 --init-kappa K scores the initial-bipartition candidates with K instead
//   --init-moves auto|on|off  score the initial-bipartition candidates through one sequence of taxon moves
//                 (every mode but the experimental objectives; auto: where estimated cheaper than a pass over the
//                 trees per candidate) or always or never that way; the same bipartitions (testing)
//   --quartets    run wQFM (2020: quartet amalgamation, the algorithm wQFM-TREE derives from) instead of
//                 wQFM-TREE. -i is then either weighted quartets in wQFM's format ("((a,b),(c,d)); w" per
//                 line) or gene trees, from which the embedded quartets are counted (weight: the number of
//                 gene trees showing the quartet, as wQFM's -im gene-trees; quartets a gene-tree polytomy leaves
//                 unresolved are left out). Replicates wQFM v1.4, including the mean weight of quartets that
//                 become the same quartet with a dummy taxon and Java's tie-breaking.
//   --write-quartets FILE  with --quartets and gene trees: write the embedded quartets in wQFM's format (running
//                 wQFM on FILE gives the same tree)
//   --quartet-beta B  with --quartets: partition score ws - B * wv (wQFM's -beta; default 1)
//   --qfm-jdk N   with --quartets: break ties in the HashMap order of JDK N (default 21; before 19, copied maps
//                 are sized differently)
//   --init-exact U  experimental (default objective only): the limit of the initial bipartition. After the
//                 usual search of a subproblem, a higher-scoring bipartition replaces FM's result: with at most U
//                 units (<= 31) the best of all bipartitions with 2+ units per side, scored from the counted
//                 quartets; with at most --init-local L units (<= 96) the best found by FM passes on those quartets
//                 from FM's result, the consensus candidates, the best two- and three-unit sides (--init-small N),
//                 random bipartitions (--init-randoms N) and perturbations of the best (--init-kicks N);
//                 --init-verify V also enumerates subproblems of up to V units (<= 31) there, for the log; larger
//                 subproblems: --init-starts R runs of FM from the best so far with a few units moved.
//                 --init-seed S; --exact-log FILE: one line per such subproblem
//   --exact-no-fm  with --init-exact U: subproblems of up to U units take the best of all bipartitions without FM
//   --cons-fm N   experimental (default objective only): in subproblems above --init-exact, FM also from the N - 1
//                 best-scoring other consensus candidates; the best result replaces FM's if it scores higher.
//                 The candidates (all distinct): the consensus edges; --cons-dummy LO,HI: also with each dummy that
//                 has a share in [LO, HI] of its weight on one side on the other side (at most --cons-dummy-max A
//                 of them, the closest to half first: 2^A variants; default 4); --cons-collapse F: the consensus
//                 splits in fewer than a fraction F of the gene trees count as unresolved, and up to
//                 --cons-alternatives N (default 100) alternatives to them per subproblem are added, the most
//                 frequent in the gene trees first: every grouping of a polytomy with at most --cons-groupings K
//                 neighbours (default 6, <= 16), and the gene-tree splits that refine a polytomy (at most
//                 --cons-pool P, default 20000)
//   --weight support|length|hybrid  weighted quartets (as weighted ASTRAL): by 1 - prod(1 - s) over the
//                 supports s on the path between a quartet's anchors, by exp(-total pendant length), or
//                 both; --support-scale MIN MAX rescales supports from [MIN, MAX] (default: 0..1, or
//                 0..100 if any support exceeds 1); --length-scale C weights by exp(-C * length),
//                 --support-power P by 1 - prod((1 - s)^P) (default 1 for both). A branch without support
//                 counts as support D with --support-default D, on the input's scale (as weighted ASTRAL's
//                 -d; default MIN, i.e. 0: as if the branch were contracted). In GDL mode (class-mean
//                 weighting, see wgdl.hpp): every speciation-driven quartet class weighs the mean of its member
//                 gene quartets' weights.

#include <cctype>
#include <cmath>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

#include "consensus.hpp"
#include "gdl_prep.hpp"
#include "gdl_scorer.hpp"
#include "wgdl.hpp"
#include "thread_pool.hpp"
#include "forest.hpp"
#include "greedy.hpp"
#include "newick.hpp"
#include "qfm.hpp"
#include "trace.hpp"
#include "wqfm.hpp"

using namespace wqfm;

namespace {

std::vector<ParsedTree> read_trees(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::vector<ParsedTree> trees;
    std::string line;
    for (int no = 1; std::getline(in, line); ++no) {
        if (line.find('(') == std::string::npos) continue;
        try {
            trees.push_back(parse_newick(line));
        } catch (const std::exception& e) {
            throw std::runtime_error(path + " line " + std::to_string(no) + ": " + e.what());
        }
    }
    if (trees.empty()) throw std::runtime_error("no trees in " + path);
    return trees;
}

Taxa taxa_from_order(const std::vector<std::pair<int, std::string>>& entries) {
    std::vector<std::string> by_id(entries.size());
    for (const auto& [id, label] : entries) {
        if (id < 0 || id >= static_cast<int>(entries.size()) || !by_id[id].empty())
            throw std::runtime_error("taxa order: ids must be 0..n-1, each once");
        by_id[id] = label;
    }
    Taxa taxa;
    for (const auto& l : by_id) taxa.add(l);
    return taxa;
}

std::vector<std::pair<int, std::string>> read_order(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::vector<std::pair<int, std::string>> out;
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream ss(line);
        std::string first;
        if (!(ss >> first)) continue;
        if (first == "T") { if (!(ss >> first)) continue; }
        else if (line.size() > 1 && line[1] == ' ' && std::isalpha(static_cast<unsigned char>(line[0]))) continue;   // other trace lines
        std::string label;
        if (!(ss >> label)) continue;
        out.emplace_back(std::stoi(first), label);
    }
    return out;
}

[[noreturn]] void usage() {
    std::fprintf(stderr, "usage: wqfm-tree -i <gene trees> -o <output> [--mode auto|tree|gdl] [--species-delim C] [-a <gene-species map>]\n"
                         "                 [-c <consensus tree>] [--write-consensus <file>]\n"
                         "                 [-t threads (default 1)] [--relative-eps] [--fm-patience K] [--fm-keep-flips] [--resolve-polytomies] [--taxa-order <file>] [--trace <file>]\n"
                         "                 [--replay <java trace>] [--no-compress] [--quiet] [--progress <seconds, default 10>]\n"
                         "                 [--subproblem-log <file>] [--weight support|length|hybrid] [--support-scale MIN MAX]\n"
                         "                 [--length-scale C] [--support-power P] [--support-default D]\n"
                         "                 [--init-exact U] [--init-local L] [--init-verify V] [--init-small N] [--init-randoms N]\n"
                         "                 [--init-kicks N] [--init-starts R] [--init-seed S] [--exact-log <file>] [--exact-no-fm]\n"
                         "                 [--cons-fm N] [--cons-dummy LO,HI] [--cons-dummy-max A] [--cons-collapse F]\n"
                         "                 [--cons-alternatives N] [--cons-groupings K] [--cons-pool P]\n"
                         "       GDL mode (multi-copy gene-family trees; auto: if a species occurs twice in a tree):\n"
                         "                 [--write-rooted <file>] [--write-decomposed <file>] [-t threads] [--quiet]\n"
                         "                 [--weight support|length|hybrid] [--support-scale MIN MAX] [--length-scale C]\n"
                         "                 [--support-power P] [--support-default D]\n"
                         "       wqfm-tree --quartets -i <weighted quartets or gene trees> -o <output> [-t threads]\n"
                         "                 [--write-quartets <file>] [--quartet-beta B] [--qfm-jdk N] [--resolve-polytomies] [--quiet]\n");
    std::exit(2);
}

// wQFM-GDL-T: root and tag the gene-family trees as DISCO does, decompose them for the consensus, and search with
// the speciation-driven quartet score (GdlScorer). Leaf labels are species names here.
void run_gdl(std::vector<ParsedTree>& gene_trees, const std::string& out_path, const std::string& cons_path,
             const std::string& cons_out_path, const std::string& rooted_out, const std::string& decomp_out, SearchOptions opt,
             double support_max, double length_scale, double support_power, double support_default, int init_moves,
             const std::function<void(const std::string&)>& log, std::chrono::steady_clock::time_point t0) {
    const bool class_mean = opt.weighting != 0;
    const bool weighted = opt.weighting & 1;   // supports are used
    if (weighted) {                    // supports to [0, 1] before the trees are edited (edits combine supports)
        double smax = 0;
        long with = 0, internal = 0;
        for (const auto& t : gene_trees)
            for (size_t v = 0; v < t.parent.size(); ++v) {
                if (t.parent[v] < 0 || t.children[v].empty()) continue;
                ++internal;
                if (!std::isnan(t.support[v])) { ++with; smax = std::max(smax, t.support[v]); }
            }
        if (support_max < 0) support_max = smax > 1 ? 100 : 1;
        if (!(support_max > opt.support_min)) throw std::runtime_error("--support-scale: MAX must exceed MIN");
        const double sdef = std::isnan(support_default) ? opt.support_min : support_default;
        opt.support_missing = std::min(1.0, std::max(0.0, (sdef - opt.support_min) / (support_max - opt.support_min)));
        log(std::to_string(with) + " of " + std::to_string(internal) + " internal branches have supports (max " + std::to_string(smax) +
            "); rescaling from [" + std::to_string(opt.support_min) + ", " + std::to_string(support_max) +
            "]; a branch without support counts as " + std::to_string(opt.support_missing) + " (branches added by polytomy resolution: 0)");
        if (with == 0 && internal > 0 && opt.support_missing == 0)
            throw std::runtime_error("--weight " + std::string(opt.weighting == 1 ? "support" : "hybrid") +
                                     ": no internal branch has a support, so every quartet would weigh 0 (a branch without"
                                     " support counts as --support-default, MIN by default)");
        for (auto& t : gene_trees)
            for (double& x : t.support)
                if (!std::isnan(x)) x = std::min(1.0, std::max(0.0, (x - opt.support_min) / (support_max - opt.support_min)));
    }
    std::vector<std::string> labels;
    for (const auto& t : gene_trees)
        for (size_t v = 0; v < t.label.size(); ++v)
            if (t.children[v].empty()) labels.push_back(t.label[v]);
    const Taxa species = java_species_order(std::move(labels));
    const int n = species.size(), k = static_cast<int>(gene_trees.size());
    if (n < 4) throw std::runtime_error("fewer than 4 species");
    log(std::to_string(k) + " gene-family trees, " + std::to_string(n) + " species; rooting, tagging and decomposing (DISCO)");
    std::vector<FamilyTree> rooted(k);
    std::vector<std::vector<char>> tags(k);
    std::vector<std::vector<FamilyTree>> pieces(k);
    const bool need_pieces = cons_path.empty() || !decomp_out.empty();
    {
        ThreadPool tp(opt.threads);
        const SpeciesMap plain;
        tp.parallel_for(k, [&](int g, int) {
            FamilyTree t = family_tree(gene_trees[g], plain, species);
            resolve_polytomies_dendropy(t);
            disco_root(t, n);
            tags[g] = disco_tag(t, n);
            if (need_pieces) pieces[g] = disco_decompose(t, tags[g], n);
            rooted[g] = std::move(t);
        });
    }
    std::vector<ParsedTree>().swap(gene_trees);
    if (!rooted_out.empty()) {
        std::ofstream o(rooted_out);
        for (const auto& t : rooted) o << newick(t, species, weighted, class_mean) << "\n";
    }
    std::vector<FamilyTree> flat;
    for (auto& p : pieces) for (auto& t : p) flat.push_back(std::move(t));
    std::vector<std::vector<FamilyTree>>().swap(pieces);
    if (!decomp_out.empty()) {
        std::ofstream o(decomp_out);
        for (const auto& t : flat) o << newick(t, species) << "\n";
    }
    std::vector<std::vector<int>> node_anchor;
    // unweighted: the trees node by node too, for scoring the initial-bipartition candidates through moves
    const GdlData data = build_gdl_data(rooted, tags, n, class_mean ? &node_anchor : nullptr, !class_mean && init_moves >= 0);
    log(std::to_string(data.speciation_nodes) + " speciation and " + std::to_string(data.duplication_nodes) + " duplication nodes; " +
        std::to_string(data.anchors()) + " distinct speciation tripartitions over " + std::to_string(data.components()) + " species sets");
    WGdlGeometry geom;
    if (class_mean) {
        WGdlOptions wo;
        wo.support = opt.weighting & 1;
        wo.length = opt.weighting & 2;
        wo.length_scale = length_scale;
        wo.support_power = support_power;
        wo.support_missing = opt.support_missing;
        geom = build_wgdl_geometry(rooted, tags, node_anchor, n, wo);
        size_t pass = 0;
        for (int C = 0; C < geom.clusters(); ++C) pass += geom.size[geom.ctop[C]];
        log("class-mean weighting (" + std::string(wo.support && wo.length ? "hybrid" : wo.support ? "support" : "length") + "): " +
            std::to_string(geom.clusters()) + " speciation clusters, " + std::to_string(pass) + " pass nodes (" +
            std::to_string(geom.nodes()) + " tree nodes), " + std::to_string(geom.ss_leaf.size()) + " split copy pairs");
        opt.wgdl = &geom;
    }
    std::vector<FamilyTree>().swap(rooted);
    std::vector<std::vector<int>>().swap(node_anchor);
    opt.weighting = 0;                 // the weights are in the GDL data; the forest search does not weight

    std::string cons_newick;
    if (!cons_path.empty()) {
        std::ifstream in(cons_path);
        std::string line;
        while (std::getline(in, line) && line.find('(') == std::string::npos) {}
        if (line.find('(') == std::string::npos) throw std::runtime_error("no tree in " + cons_path);
        cons_newick = line;
    } else {
        log("building the greedy consensus of " + std::to_string(flat.size()) + " decomposed single-copy trees");
        cons_newick = greedy_consensus_family(flat, n, species);
    }
    std::vector<FamilyTree>().swap(flat);
    if (!cons_out_path.empty()) std::ofstream(cons_out_path) << cons_newick << "\n";
    ConsensusPartitioner cons(parse_newick(cons_newick), species);
    cons.set_moves(init_moves);

    Forest stub;                       // the search needs only the numbers of species and trees from it
    stub.n = n;
    stub.k = k;
    opt.gdl = &data;
    log("searching with " + std::to_string(opt.threads) + " thread(s)");
    Search search(stub, cons, nullptr, nullptr, opt);
    const SpeciesTree tree = search.run();
    std::ofstream(out_path) << tree.newick(species) << "\n";
    log("search finished; species tree written to " + out_path);
    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    const SearchStats st = search.stats();
    std::fprintf(stderr, "GDL: species %d, gene-family trees %d, tripartitions %d; subproblems %ld, FM passes %ld, moves %ld; "
                         "%d threads; %.2f s\n", n, k, data.anchors(), st.subproblems, st.passes, st.moves, st.threads, secs);
    std::fprintf(stderr, "time (summed over threads): initial bipartitions %.2f s, FM passes %.2f s, subproblem setup %.2f s\n",
                 st.t_initial, st.t_fm, st.t_setup);
}

}  // namespace

int main(int argc, char** argv) {
    std::string in_path, cons_path, out_path, order_path, trace_path, replay_path, cons_out_path, sublog_path;
    std::string exact_log_path;
    std::string mode = "auto", map_path, rooted_out_path, decomp_out_path;
    SpeciesMap smap;
    SearchOptions opt;
    bool quiet = false, resolve = false;
    int init_moves = 0;                          // --init-moves: -1 off, 0 auto, 1 on
    double support_max = -1;                     // --support-scale MAX; < 0: from the data
    double length_scale = 1, support_power = 1;  // --length-scale, --support-power
    double support_default = std::nan("");       // --support-default; NaN: MIN
    bool quartet_mode = false;                   // --quartets
    bool cons_dummy = false;                     // --cons-dummy given
    double cons_collapse = 0;                    // --cons-collapse
    int cons_groupings = 6, cons_pool = 20000;   // --cons-groupings, --cons-pool
    std::string quartets_out_path;
    QfmOptions qfm;
    opt.progress_secs = 10;
    for (int a = 1; a < argc; ++a) {
        const std::string arg = argv[a];
        auto value = [&]() -> std::string { if (a + 1 >= argc) usage(); return argv[++a]; };
        if (arg == "-i") in_path = value();
        else if (arg == "-c") cons_path = value();
        else if (arg == "-o") out_path = value();
        else if (arg == "--taxa-order") order_path = value();
        else if (arg == "--trace") trace_path = value();
        else if (arg == "--replay") replay_path = value();
        else if (arg == "--no-compress") opt.compress = false;
        else if (arg == "--relative-eps") opt.relative_eps = true;
        else if (arg == "--fm-patience") opt.fm_patience = std::max(0, std::atoi(value().c_str()));
        else if (arg == "--fm-keep-flips") opt.fm_skip_flips = false;
        else if (arg == "--resolve-polytomies") resolve = true;
        else if (arg == "--quiet") quiet = true;
        else if (arg == "--progress") opt.progress_secs = std::max(0.1, std::atof(value().c_str()));
        else if (arg == "--write-consensus") cons_out_path = value();
        else if (arg == "--subproblem-log") sublog_path = value();
        else if (arg == "--kappa") opt.kappa = std::atof(value().c_str());
        else if (arg == "--power") opt.power = std::atof(value().c_str());
        else if (arg == "--dummy-gamma") opt.dummy_gamma = std::atof(value().c_str());
        else if (arg == "--init-kappa") opt.init_kappa = std::atof(value().c_str());
        else if (arg == "--init-moves") {
            const std::string v = value();
            if (v != "auto" && v != "on" && v != "off") throw std::runtime_error("--init-moves: auto, on or off");
            init_moves = v == "on" ? 1 : v == "off" ? -1 : 0;
        }
        else if (arg == "--tqmc-alpha") {
            const std::string v = value();
            opt.tqmc = true;
            opt.tqmc_search = v == "search";
            opt.tqmc_alpha = v == "ratio" || v == "search" ? -1 : std::atof(v.c_str());
        }
        else if (arg == "--tqmc-dscale") opt.tqmc_dscale = std::atof(value().c_str());
        else if (arg == "--fm-skip-weak") opt.fm_skip_weak = true;
        else if (arg == "--weak-alpha") opt.weak_alpha = true;
        else if (arg == "--weight") {
            const std::string w = value();
            opt.weighting = w == "support" ? 1 : w == "length" ? 2 : w == "hybrid" ? 3 : -1;
            if (opt.weighting < 0) usage();
        }
        else if (arg == "--support-scale") { opt.support_min = std::atof(value().c_str()); support_max = std::atof(value().c_str()); }
        else if (arg == "--length-scale") length_scale = std::atof(value().c_str());
        else if (arg == "--support-power") support_power = std::atof(value().c_str());
        else if (arg == "--support-default") support_default = std::atof(value().c_str());
        else if (arg == "--init-exact") opt.init_exact = std::atoi(value().c_str());
        else if (arg == "--init-starts") opt.init_starts = std::atoi(value().c_str());
        else if (arg == "--init-local") opt.init_local = std::atoi(value().c_str());
        else if (arg == "--init-verify") opt.init_verify = std::atoi(value().c_str());
        else if (arg == "--init-kicks") opt.init_kicks = std::atoi(value().c_str());
        else if (arg == "--init-randoms") opt.init_randoms = std::atoi(value().c_str());
        else if (arg == "--init-small") opt.init_small = std::atoi(value().c_str());
        else if (arg == "--init-seed") opt.init_seed = std::strtoull(value().c_str(), nullptr, 10);
        else if (arg == "--exact-log") exact_log_path = value();
        else if (arg == "--exact-no-fm") opt.exact_no_fm = true;
        else if (arg == "--cons-fm") opt.cons_fm = std::atoi(value().c_str());
        else if (arg == "--cons-dummy") {
            const std::string v = value();
            const size_t c = v.find(',');
            if (c == std::string::npos) usage();
            opt.cons_alt.lo = std::atof(v.substr(0, c).c_str());
            opt.cons_alt.hi = std::atof(v.substr(c + 1).c_str());
            cons_dummy = true;
        }
        else if (arg == "--cons-dummy-max") opt.cons_alt.dummy_max = std::atoi(value().c_str());
        else if (arg == "--cons-collapse") cons_collapse = std::atof(value().c_str());
        else if (arg == "--cons-alternatives") opt.cons_alt.alternatives = std::atoi(value().c_str());
        else if (arg == "--cons-groupings") cons_groupings = std::atoi(value().c_str());
        else if (arg == "--cons-pool") cons_pool = std::atoi(value().c_str());
        else if (arg == "--quartets") quartet_mode = true;
        else if (arg == "--write-quartets") quartets_out_path = value();
        else if (arg == "--quartet-beta") qfm.beta = std::atof(value().c_str());
        else if (arg == "--qfm-jdk") qfm.jdk = std::atoi(value().c_str());
        else if (arg == "-t") opt.threads = std::max(1, std::atoi(value().c_str()));
        else if (arg == "--mode") { mode = value(); if (mode != "auto" && mode != "tree" && mode != "gdl") usage(); }
        else if (arg == "--species-delim") { const std::string v = value(); if (v.size() != 1) usage(); smap.delim = v[0]; }
        else if (arg == "-a") map_path = value();
        else if (arg == "--write-rooted") rooted_out_path = value();
        else if (arg == "--write-decomposed") decomp_out_path = value();
        else usage();
    }
    if (in_path.empty() || out_path.empty()) usage();
    if (quiet) opt.progress_secs = 0;
    if ((cons_dummy || cons_collapse > 0) && opt.cons_fm <= 0) {
        std::fprintf(stderr, "error: --cons-dummy and --cons-collapse need --cons-fm\n");
        return 2;
    }
    if (opt.cons_alt.dummy_max < 0 || opt.cons_alt.dummy_max > 10 || cons_groupings > 16 || cons_collapse > 1) {
        std::fprintf(stderr, "error: --cons-dummy-max at most 10, --cons-groupings at most 16, --cons-collapse at most 1\n");
        return 2;
    }

    try {
        const auto t0 = std::chrono::steady_clock::now();
        auto log = [&](const std::string& msg) {
            if (quiet) return;
            std::fprintf(stderr, "[%7.1f s] %s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(), msg.c_str());
        };
        if (quartet_mode) {
            if (!cons_path.empty() || !cons_out_path.empty() || !trace_path.empty() || !replay_path.empty() || !order_path.empty() ||
                !sublog_path.empty() || opt.weighting || opt.init_exact || opt.init_local || opt.init_starts || opt.cons_fm ||
                cons_collapse > 0 || cons_dummy)
                throw std::runtime_error("--quartets: -c, --write-consensus, --trace, --replay, --taxa-order, --subproblem-log and "
                                         "--weight apply to wQFM-TREE only");
            QuartetSet qs;
            if (looks_like_quartets(in_path)) {
                if (!quartets_out_path.empty()) throw std::runtime_error("--write-quartets needs gene trees as input");
                log("reading weighted quartets from " + in_path);
                qs = read_quartets(in_path);
            } else {
                log("reading gene trees from " + in_path);
                std::vector<ParsedTree> gene_trees = read_trees(in_path);
                Taxa taxa;
                for (const auto& t : gene_trees) for (size_t v = 0; v < t.label.size(); ++v) if (t.children[v].empty()) taxa.add(t.label[v]);
                Forest forest = make_forest(gene_trees, taxa);
                std::vector<ParsedTree>().swap(gene_trees);
                if (resolve) forest = resolve_polytomies(forest);
                log(std::to_string(forest.k) + " gene trees, " + std::to_string(taxa.size()) + " taxa; counting the embedded quartets");
                const EmbeddedQuartets e = embedded_quartets(forest, taxa, opt.threads);
                if (e.unresolved) log(std::to_string(e.unresolved) + " gene-tree quartets are unresolved (polytomies) and left out");
                if (!quartets_out_path.empty()) {
                    write_quartets(quartets_out_path, e, taxa);
                    log("weighted quartets written to " + quartets_out_path);
                }
                qs = quartet_set(e, taxa);
            }
            log(std::to_string(qs.q.size()) + " weighted quartets on " + std::to_string(qs.names.size()) + " taxa; running wQFM with " +
                std::to_string(opt.threads) + " thread(s)");
            qfm.threads = opt.threads;
            QfmStats st;
            const std::string tree = qfm_tree(qs, qfm, &st);
            std::ofstream(out_path) << tree << "\n";
            log("species tree written to " + out_path);
            const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            std::fprintf(stderr, "wQFM: taxa %zu, quartets %zu; subproblems %ld, FM iterations %ld, passes %ld, moves %ld; "
                                 "dummy quartets %ld; %d threads; %.2f s\n",
                         qs.names.size(), qs.q.size(), st.subproblems, st.iterations, st.passes, st.moves, st.dummy_quartets,
                         opt.threads, secs);
            if (st.order_approx)
                std::fprintf(stderr, "note: a Java HashMap bin would have become a tree; ties may be broken differently from wQFM\n");
            return 0;
        }
        log("reading gene trees from " + in_path);
        std::vector<ParsedTree> gene_trees = read_trees(in_path);
        if (!map_path.empty()) smap.table = read_species_table(map_path);
        if (smap.delim || !smap.table.empty())        // leaves become species names
            for (auto& t : gene_trees)
                for (size_t v = 0; v < t.label.size(); ++v)
                    if (t.children[v].empty()) t.label[v] = smap.species(t.label[v]);
        bool gdl = mode == "gdl";
        if (mode == "auto") {                          // multi-copy: a species twice in one tree
            std::unordered_set<std::string> seen_in_tree;
            for (const auto& t : gene_trees) {
                seen_in_tree.clear();
                for (size_t v = 0; v < t.label.size() && !gdl; ++v)
                    if (t.children[v].empty() && !seen_in_tree.insert(t.label[v]).second) gdl = true;
                if (gdl) break;
            }
        }
        if (gdl) {
            if (!trace_path.empty() || !replay_path.empty() || !order_path.empty() || !sublog_path.empty() ||
                opt.tqmc || opt.weak_alpha || opt.fm_skip_weak || opt.kappa != 1 || opt.power != 0 || opt.dummy_gamma != 0 ||
                opt.init_kappa >= 0 || resolve || opt.init_exact > 0 || opt.init_local > 0 || opt.init_starts > 0 || opt.exact_no_fm ||
                opt.cons_fm > 0 || !exact_log_path.empty())
                throw std::runtime_error("GDL mode: --trace, --replay, --taxa-order, --subproblem-log, --resolve-polytomies and the "
                                         "experimental objectives and starts apply to wQFM-TREE only");
            log("GDL mode (wQFM-GDL-T)" + std::string(mode == "auto" ? ": a species occurs more than once in a gene tree" : ""));
            run_gdl(gene_trees, out_path, cons_path, cons_out_path, rooted_out_path, decomp_out_path, opt, support_max, length_scale,
                    support_power, support_default, init_moves, log, t0);
            return 0;
        }
        if (!rooted_out_path.empty() || !decomp_out_path.empty())
            throw std::runtime_error("--write-rooted and --write-decomposed apply to GDL mode only"
                                     " (with --mode auto, GDL mode needs a species that occurs twice in a gene tree)");

        std::unique_ptr<Replay> replay;
        if (!replay_path.empty()) replay = std::make_unique<Replay>(Replay::load(replay_path));

        Taxa taxa;
        if (!order_path.empty()) taxa = taxa_from_order(read_order(order_path));
        else if (replay) taxa = taxa_from_order(replay->taxa);
        else for (const auto& t : gene_trees) for (size_t v = 0; v < t.label.size(); ++v) if (t.children[v].empty()) taxa.add(t.label[v]);

        Forest forest = make_forest(gene_trees, taxa);
        std::vector<ParsedTree>().swap(gene_trees);   // only the forest is used from here on (~60 bytes a node)
        log(std::to_string(forest.k) + " gene trees, " + std::to_string(taxa.size()) + " taxa, " + std::to_string(forest.nodes()) + " nodes");
        if (opt.weighting & 1) {
            double smax = 0;
            long with = 0, internal = 0;
            for (int v = 0; v < forest.nodes(); ++v) {
                if (forest.parent[v] < 0 || forest.child_off[v + 1] == forest.child_off[v]) continue;
                ++internal;
                if (!std::isnan(forest.supp[v])) { ++with; smax = std::max(smax, forest.supp[v]); }
            }
            if (support_max < 0) support_max = smax > 1 ? 100 : 1;
            opt.support_max = support_max;
            if (!(opt.support_max > opt.support_min)) throw std::runtime_error("--support-scale: MAX must exceed MIN");
            const double sdef = std::isnan(support_default) ? opt.support_min : support_default;
            opt.support_missing = std::min(1.0, std::max(0.0, (sdef - opt.support_min) / (opt.support_max - opt.support_min)));
            if (support_power != 1.0) opt.support_missing = 1.0 - std::pow(1.0 - opt.support_missing, support_power);
            log(std::to_string(with) + " of " + std::to_string(internal) + " internal branches have supports (max " +
                std::to_string(smax) + "); rescaling from [" + std::to_string(opt.support_min) + ", " + std::to_string(opt.support_max) +
                "]; a branch without support counts as " + std::to_string(opt.support_missing));
            if (with == 0 && internal > 0 && opt.support_missing == 0)
                throw std::runtime_error("--weight " + std::string(opt.weighting == 1 ? "support" : "hybrid") +
                                         ": no internal branch has a support, so every quartet would weigh 0 (a branch without"
                                         " support counts as --support-default, MIN by default)");
            if (support_power != 1.0) {                // on the data, so that everything built from it sees the same values
                for (double& s : forest.supp) {
                    if (std::isnan(s)) continue;
                    const double t = std::min(1.0, std::max(0.0, (s - opt.support_min) / (opt.support_max - opt.support_min)));
                    s = 1.0 - std::pow(1.0 - t, support_power);
                }
                opt.support_min = 0;
                opt.support_max = 1;
            }
        }
        if ((opt.weighting & 2) && length_scale != 1.0)
            for (double& l : forest.blen) l *= length_scale;
        std::vector<char> seen(taxa.size(), 0);
        for (int t : forest.taxon) if (t >= 0) seen[t] = 1;
        for (int t = 0; t < taxa.size(); ++t)
            if (!seen[t]) throw std::runtime_error("taxon '" + taxa.label[t] + "' from the taxa order is in no gene tree");

        std::string cons_newick;
        if (!cons_path.empty()) {
            std::ifstream in(cons_path);
            std::string line;
            while (std::getline(in, line) && line.find('(') == std::string::npos) {}
            if (line.find('(') == std::string::npos) throw std::runtime_error("no tree in " + cons_path);
            cons_newick = line;
        } else {
            log("building the greedy consensus tree");
            cons_newick = greedy_consensus_newick(forest, taxa);
        }
        if (!cons_out_path.empty()) std::ofstream(cons_out_path) << cons_newick << "\n";
        ConsensusPartitioner cons(parse_newick(cons_newick), taxa);
        if (cons_collapse > 0) {                 // from the gene trees as given (as the consensus)
            log("counting the gene-tree splits (--cons-collapse)");
            const SplitCounts counts(forest);
            const auto ex = cons.extend(counts, cons_collapse, cons_groupings, cons_pool);
            log("consensus splits in at least " + std::to_string(cons_collapse) + " of the gene trees: " + std::to_string(ex.kept) + " of " +
                std::to_string(ex.splits) + "; " + std::to_string(ex.polytomies) + " polytomies (at most " + std::to_string(ex.max_degree) +
                " neighbours); alternatives: " + std::to_string(ex.groupings) + " groupings, " + std::to_string(ex.alternatives) + " gene-tree splits");
        }
        if (resolve) {
            long polytomies = 0;     // unrooted: a root with three children is not one
            for (int v = 0; v < forest.nodes(); ++v)
                polytomies += forest.child_off[v + 1] - forest.child_off[v] > (forest.parent[v] < 0 ? 3 : 2);
            const int before = forest.nodes();
            forest = resolve_polytomies(forest);
            log("resolved " + std::to_string(polytomies) + " polytomies arbitrarily (" + std::to_string(forest.nodes() - before) +
                " nodes added, counting the split of three-child roots)");
        }
        cons.set_objective(opt.kappa, opt.power);
        cons.set_init_kappa(opt.init_kappa);
        cons.set_moves(init_moves);
        if (opt.tqmc || opt.weak_alpha) cons.set_tqmc(opt.tqmc_alpha, forest.k, opt.tqmc_dscale, opt.tqmc);
        std::unique_ptr<Trace> trace;
        if (!trace_path.empty()) {
            trace = std::make_unique<Trace>(trace_path);
            for (int t = 0; t < taxa.size(); ++t) trace->line("T " + std::to_string(t) + " " + taxa.label[t]);
        }

        std::unique_ptr<std::FILE, int (*)(std::FILE*)> sublog(nullptr, std::fclose);
        if (!sublog_path.empty()) {
            sublog.reset(std::fopen(sublog_path.c_str(), "w"));
            if (!sublog) throw std::runtime_error("cannot write " + sublog_path);
            opt.subproblem_log = sublog.get();
        }

        std::vector<uint32_t> qcounts;
        if (opt.init_exact > 0 || opt.init_local > 0) {
            log("counting the quartets of the gene trees (--init-exact, --init-local)");
            long unresolved = 0;
            qcounts = quartet_counts(forest, taxa.size(), opt.threads, &unresolved);
            opt.quartet_counts = &qcounts;
            log("counted; " + std::to_string(unresolved) + " gene-tree quartets are unresolved");
        }
        std::unique_ptr<std::FILE, int (*)(std::FILE*)> exact_log(nullptr, std::fclose);
        if (!exact_log_path.empty()) {
            exact_log.reset(std::fopen(exact_log_path.c_str(), "w"));
            if (!exact_log) throw std::runtime_error("cannot write " + exact_log_path);
            opt.exact_log = exact_log.get();
        }

        log("searching with " + std::to_string(opt.threads) + " thread(s)");
        Search search(forest, cons, trace.get(), replay.get(), opt);
        const SpeciesTree tree = search.run();
        sublog.reset();
        std::ofstream(out_path) << tree.newick(taxa) << "\n";
        log("search finished; species tree written to " + out_path);

        const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        const SearchStats st = search.stats();
        std::fprintf(stderr, "taxa %d, gene trees %d, nodes %d; subproblems %ld, FM passes %ld, moves %ld; %d threads; %.2f s\n",
                     taxa.size(), forest.k, forest.nodes(), st.subproblems, st.passes, st.moves, st.threads, secs);
        std::fprintf(stderr, "time (summed over threads): initial bipartitions %.2f s, FM passes %.2f s, subproblem setup %.2f s\n",
                     st.t_initial, st.t_fm, st.t_setup);
        if (opt.tqmc_search)
            std::fprintf(stderr, "search over alpha: %ld of %ld subproblems without a positive cut\n", st.tqmc_unresolved, st.subproblems);
        if (opt.fm_skip_weak || opt.weak_alpha)
            std::fprintf(stderr, "weak subproblems: %ld of %ld; without a positive cut at alpha < 3: %ld\n", st.weak, st.subproblems, st.tqmc_unresolved);
        if (opt.init_exact > 0 || opt.init_local > 0 || opt.init_starts > 0 || opt.cons_fm > 0)
            std::fprintf(stderr, "best start: %ld subproblems enumerated (%ld improved), %ld with local search (%ld improved), "
                                 "%ld with FM restarts (%ld improved), %ld with FM from more consensus candidates (%ld improved), of %ld\n",
                         st.exact, st.exact_better, st.local, st.local_better, st.starts, st.starts_better, st.cons, st.cons_better,
                         st.subproblems);
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        return 1;
    }
    return 0;
}
