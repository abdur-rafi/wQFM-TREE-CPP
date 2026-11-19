#pragma once

// wQFM (Mahbub et al., Bioinformatics 2021; github.com/Mahim1997/wQFM-2020, v1.4): species tree estimation by
// amalgamating an explicit set of weighted quartets, the algorithm wQFM-TREE derives from. Used by
// `wqfm-tree --quartets`.

#include <array>
#include <cstdint>
#include <string>
#include <vector>

#include "forest.hpp"

namespace wqfm {

// Weighted quartets ab|cd, numbered as wQFM numbers them: taxon ids in order of first appearance (a, b, c, d of
// each line in turn), each quartet stored as Quartet.sort_quartet_taxa_names leaves it (each pair ascending, the
// pair with the smaller first id on the left).
struct QuartetSet {
    std::vector<std::string> names;          // taxon id -> label
    std::vector<std::array<int32_t, 4>> q;   // l0, l1 | r0, r1
    std::vector<double> w;
};

// True if the first line with a '(' carries a number after its last ';' (a weighted-quartet line such as
// "((A,B),(C,D)); 34"); gene-tree lines end at the ';'.
bool looks_like_quartets(const std::string& path);

// wQFM's input format, read as FMRunner does: reading stops at the first empty line; a line without exactly
// three '(' and three ')' (a star, from a gene-tree polytomy) is an error; spaces are ignored.
QuartetSet read_quartets(const std::string& path);

// Embedded weighted quartets of gene trees (wQFM's -im gene-trees): every resolved quartet topology a gene
// tree shows, weighted by the number of gene trees showing it. Unresolved quartets (gene-tree polytomies) are
// left out and counted. Quartets are ordered as wQFM's helper scripts order their output file (by the text of
// the quartet), with our own text form ((x,y),(z,w)): names ascending within a pair, the pair with the smaller
// first name first. The QuartetSet is numbered as wQFM numbers that file, so the search gives the same tree
// as running wQFM on write_quartets' file.
struct EmbeddedQuartets {
    std::vector<std::array<int32_t, 4>> q;   // ids into the gene trees' Taxa, in text order x, y | z, w
    std::vector<uint32_t> count;
    long unresolved = 0;                     // quartets of gene trees left out as unresolved
};
EmbeddedQuartets embedded_quartets(const Forest& genes, const Taxa& taxa, int threads);
// The same counts, dense: for taxa a < b < c < d (ids of the forest, n taxa) at rank C(d,4) + C(c,3) + C(b,2) + a,
// three counters: the gene trees showing ab|cd, ac|bd and ad|bc. unresolved: quartets that gene trees leave unresolved.
std::vector<uint32_t> quartet_counts(const Forest& genes, int n, int threads, long* unresolved = nullptr);
void write_quartets(const std::string& path, const EmbeddedQuartets& e, const Taxa& taxa);
QuartetSet quartet_set(const EmbeddedQuartets& e, const Taxa& taxa);

struct QfmOptions {
    double beta = 1;    // partition score ws - beta * wv (wQFM's -beta; its default 1 is satisfied - violated)
    int threads = 1;    // the tree does not depend on it
    // Ties are broken in Java's HashMap iteration order, which depends on how a copied HashMap sizes its table:
    // JDK 19+ (JDK-8281631) pre-sizes to tableSizeFor(ceil(s / 0.75)), older JDKs to tableSizeFor(s / 0.75 + 1)
    int jdk = 21;
};

struct QfmStats {
    long subproblems = 0, iterations = 0, passes = 0, moves = 0;
    long dummy_quartets = 0;      // quartets created with dummy taxa (after averaging)
    // a HashMap bin would have become a tree (9+ keys in one bucket of a table >= 64), whose iteration
    // order this emulation does not follow: ties may be broken differently from Java
    bool order_approx = false;
};

// The wQFM divide and conquer on the quartets, replicating wQFM v1.4 (FMRunner, InitialBipartition,
// FMComputer, FMResultObject) including its tie-breaking. Returns the tree in Newick, with qs.names.
std::string qfm_tree(const QuartetSet& qs, const QfmOptions& opt, QfmStats* stats = nullptr);

}  // namespace wqfm
