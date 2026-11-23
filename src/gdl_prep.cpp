#include "gdl_prep.hpp"

#include "greedy.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <deque>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace wqfm {

std::string SpeciesMap::species(const std::string& label) const {
    if (!table.empty()) {
        auto it = table.find(label);
        if (it != table.end()) return it->second;
    }
    if (delim) {
        const size_t p = label.find(delim);
        if (p != std::string::npos) return label.substr(0, p);
    }
    return label;
}

std::unordered_map<std::string, std::string> read_species_table(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::unordered_map<std::string, std::string> out;
    std::string line, gene, sp;
    while (std::getline(in, line)) {
        std::istringstream ss(line);
        if (!(ss >> gene)) continue;
        if (!(ss >> sp)) throw std::runtime_error(path + ": line without a species: " + line);
        out[gene] = sp;
    }
    return out;
}

int FamilyTree::add(int sp) {
    parent.push_back(-1);
    children.emplace_back();
    species.push_back(sp);
    support.push_back(std::nan(""));
    length.push_back(std::nan(""));
    return static_cast<int>(parent.size()) - 1;
}

double path_support(double a, double b) {
    if (std::isnan(a)) return b;
    if (std::isnan(b)) return a;
    return 1.0 - (1.0 - a) * (1.0 - b);
}

double same_branch_support(double a, double b) {
    if (std::isnan(a)) return b;
    if (std::isnan(b)) return a;
    return std::max(a, b);
}

int FamilyTree::leaves() const {
    int c = 0;
    for (int v : postorder()) c += leaf(v);
    return c;
}

std::vector<int> FamilyTree::postorder() const {
    // treeswift: push the root; pop, record, push the children in order; emit the record backwards
    std::vector<int> s1{root}, s2;
    if (root < 0) return s2;
    while (!s1.empty()) {
        const int v = s1.back();
        s1.pop_back();
        s2.push_back(v);
        for (int c : children[v]) s1.push_back(c);
    }
    std::reverse(s2.begin(), s2.end());
    return s2;
}

Taxa java_species_order(std::vector<std::string> labels) {
    std::sort(labels.begin(), labels.end());
    labels.erase(std::unique(labels.begin(), labels.end()), labels.end());
    const bool numeric = std::all_of(labels.begin(), labels.end(), [](const std::string& s) {
        return !s.empty() && std::all_of(s.begin(), s.end(), [](unsigned char c) { return std::isdigit(c); });
    });
    if (numeric)
        std::stable_sort(labels.begin(), labels.end(), [](const std::string& a, const std::string& b) {
            return std::stoll(a) < std::stoll(b);
        });
    Taxa t;
    for (const auto& l : labels) t.add(l);
    return t;
}

FamilyTree family_tree(const ParsedTree& p, const SpeciesMap& map, const Taxa& species) {
    FamilyTree t;
    // ParsedTree keeps children in reverse Newick order; popping them off a stack restores Newick order. `carry`:
    // the support and length of the branches of suppressed single-child nodes between u and its parent in t
    struct Item { int u, par; double carry, carry_len; };
    std::vector<Item> st{{p.root, -1, std::nan(""), std::nan("")}};
    while (!st.empty()) {
        const auto [u, par, carry, carry_len] = st.back();
        st.pop_back();
        const auto& ch = p.children[u];
        const double own = u == p.root || ch.empty() ? std::nan("") : path_support(carry, p.support[u]);
        const double own_len = u == p.root ? std::nan("") : combine_length(carry_len, p.length[u]);
        if (ch.size() == 1) {                    // suppress a single-child node
            st.push_back({ch[0], par, own, own_len});
            continue;
        }
        int v;
        if (ch.empty()) {
            const std::string sp = map.species(p.label[u]);
            const int s = species.find(sp);
            if (s < 0) throw std::runtime_error("unknown species '" + sp + "' (leaf '" + p.label[u] + "')");
            v = t.add(s);
        } else {
            v = t.add();
            if (par >= 0) t.support[v] = own;
        }
        if (par >= 0) t.length[v] = own_len;
        if (par < 0) t.root = v;
        else {
            t.parent[v] = par;
            t.children[par].push_back(v);
        }
        for (int c : ch) st.push_back({c, v, std::nan(""), std::nan("")});
    }
    return t;
}

void resolve_polytomies_dendropy(FamilyTree& t) {
    std::vector<int> poly;
    for (int v : t.postorder())
        if (t.children[v].size() > 2) poly.push_back(v);
    for (int v : poly) {
        while (t.children[v].size() > 2) {
            const int c1 = t.children[v][0], c2 = t.children[v][1];
            t.children[v].erase(t.children[v].begin(), t.children[v].begin() + 2);
            const int nn = t.add();
            t.children[nn] = {c1, c2};
            t.parent[c1] = t.parent[c2] = nn;
            t.parent[nn] = v;
            // an arbitrary resolution has support 0 (as --resolve-polytomies in TREE mode), except the root's last
            // join: with its sibling's branch it forms one branch of the unrooted tree, which keeps that support
            if (!(v == t.root && t.children[v].size() == 1)) t.support[nn] = 0.0;
            t.children[v].push_back(nn);
        }
    }
}

namespace {

void remove_child(FamilyTree& t, int p, int c) {
    auto& ch = t.children[p];
    auto it = std::find(ch.begin(), ch.end(), c);
    if (it == ch.end()) throw std::logic_error("remove_child: not a child");
    ch.erase(it);
}

// treeswift Tree.suppress_unifurcations: breadth first; a single child replaces its parent and is appended as the
// last child of its grandparent
void suppress_unifurcations(FamilyTree& t) {
    std::deque<int> q{t.root};
    while (!q.empty()) {
        const int v = q.front();
        q.pop_front();
        if (t.children[v].size() != 1) {
            for (int c : t.children[v]) q.push_back(c);
            continue;
        }
        const int child = t.children[v].back();
        t.children[v].pop_back();
        if (v == t.root) {
            t.root = child;
            t.parent[child] = -1;
            t.support[child] = std::nan("");
            t.length[child] = std::nan("");
        } else {
            const int p = t.parent[v];
            remove_child(t, p, v);
            t.children[p].push_back(child);
            t.parent[child] = p;
            if (!t.leaf(child)) t.support[child] = path_support(t.support[child], t.support[v]);
            t.length[child] = combine_length(t.length[child], t.length[v]);
        }
        t.support[v] = std::nan("");
        t.length[v] = std::nan("");
        t.parent[v] = -1;
        q.push_back(child);
    }
}

// treeswift Tree.reroot(node, length > 0): a new node splits node's edge (and takes node's place as the last child
// of its parent); then every ancestor edge is reversed, the old parent appended as the last child. Supports move
// with their branches (treeswift's branch_support): both halves of node's edge keep its support, a reversed edge
// takes the support of the edge it was, and the two branches left at the old root (if it had two children) are
// one branch, whose support goes to the remaining child before the old root is suppressed (their lengths add up
// there). node's edge is split into two halves of its length.
void reroot_on_edge(FamilyTree& t, int node) {
    if (node == t.root) return;
    const int old_root = t.root;
    const int p = t.parent[node];
    const int nn = t.add();
    remove_child(t, p, node);
    t.children[p].push_back(nn);
    t.parent[nn] = p;
    t.children[nn] = {node};
    t.parent[node] = nn;
    t.support[nn] = t.support[node];
    t.length[nn] = t.length[node] / 2;         // NaN stays NaN
    t.length[node] = t.length[nn];
    std::vector<int> anc;
    for (int a = nn; t.parent[a] != -1; a = t.parent[a]) anc.push_back(a);
    for (int i = static_cast<int>(anc.size()) - 1; i >= 0; --i) {
        const int curr = anc[i], cp = t.parent[curr];
        remove_child(t, cp, curr);
        t.children[curr].push_back(cp);
        t.parent[cp] = curr;
        t.parent[curr] = -1;
        t.support[cp] = t.support[curr];        // the edge curr -> cp is now cp -> curr
        t.length[cp] = t.length[curr];
    }
    t.root = nn;
    t.support[nn] = std::nan("");
    t.length[nn] = std::nan("");
    if (t.children[old_root].size() == 1) {
        const int c = t.children[old_root][0];
        if (!t.leaf(c)) t.support[c] = same_branch_support(t.support[c], t.support[old_root]);
        t.support[old_root] = std::nan("");
    }
}

struct Sets {
    int w;
    std::vector<uint64_t> bits;
    Sets(int nodes, int n) : w((n + 63) / 64), bits(static_cast<size_t>(nodes) * w, 0) {}
    uint64_t* at(int v) { return bits.data() + static_cast<size_t>(v) * w; }
};

bool intersects(const uint64_t* a, const uint64_t* b, int w) {
    for (int i = 0; i < w; ++i)
        if (a[i] & b[i]) return true;
    return false;
}
bool subset(const uint64_t* a, const uint64_t* b, int w) {      // a within b
    for (int i = 0; i < w; ++i)
        if (a[i] & ~b[i]) return false;
    return true;
}

// DISCO's score(s1 | s2, s1, s2): 0 if disjoint, 1 if equal, 2 if one contains the other, else 3
int disco_score(const uint64_t* a, const uint64_t* b, int w) {
    if (!intersects(a, b, w)) return 0;
    const bool ab = subset(a, b, w), ba = subset(b, a, w);
    return ab && ba ? 1 : ab || ba ? 2 : 3;
}

// species sets below every node of t (postorder fill)
Sets down_sets(const FamilyTree& t, int n, const std::vector<int>& order) {
    Sets s(static_cast<int>(t.parent.size()), n);
    for (int v : order) {
        uint64_t* d = s.at(v);
        if (t.leaf(v)) {
            d[t.species[v] >> 6] |= uint64_t{1} << (t.species[v] & 63);
            continue;
        }
        for (int c : t.children[v]) {
            const uint64_t* x = s.at(c);
            for (int i = 0; i < s.w; ++i) d[i] |= x[i];
        }
    }
    return s;
}

FamilyTree extract(const FamilyTree& t, int v) {
    FamilyTree o;
    // depth first, children appended in order
    struct Frame { int u, copy; size_t next; };
    std::vector<Frame> fs;
    const int r = o.add(t.species[v]);
    o.root = r;
    fs.push_back({v, r, 0});
    while (!fs.empty()) {
        Frame& f = fs.back();
        if (f.next == t.children[f.u].size()) {
            fs.pop_back();
            continue;
        }
        const int c = t.children[f.u][f.next++];
        const int cc = o.add(t.species[c]);
        o.support[cc] = t.support[c];
        o.length[cc] = t.length[c];
        o.parent[cc] = f.copy;
        o.children[f.copy].push_back(cc);
        fs.push_back({c, cc, 0});           // invalidates f
    }
    return o;
}

// copy of the tree with only the reachable nodes, in preorder (keeps child order)
FamilyTree compact(const FamilyTree& t) { return extract(t, t.root); }

}  // namespace

int disco_root(FamilyTree& t, int n) {
    if (t.root < 0) throw std::runtime_error("empty gene tree");
    if (t.leaf(t.root)) return 0;
    if (t.children[t.root].size() != 2) throw std::logic_error("disco_root: resolve polytomies first");
    const std::vector<int> order = t.postorder();
    const int N = static_cast<int>(t.parent.size());
    Sets down = down_sets(t, n, order), up(N, n);
    const int w = down.w;
    std::vector<int> d(N, 0), u(N, 0);
    for (int v : order) {
        if (t.leaf(v)) continue;
        if (t.children[v].size() != 2) throw std::runtime_error("disco_root: vertex has more than 2 children");
        const int l = t.children[v][0], r = t.children[v][1];
        d[v] = d[l] + d[r] + disco_score(down.at(l), down.at(r), w);
    }
    const int root = t.root, L = t.children[root][0], R = t.children[root][1];
    std::copy_n(down.at(R), w, up.at(L));
    std::copy_n(down.at(L), w, up.at(R));
    u[L] = d[R];
    u[R] = d[L];
    int best_score = u[L] + d[L] + disco_score(up.at(L), down.at(L), w);
    int best = !t.leaf(L) ? L : !t.leaf(R) ? R : root;
    // treeswift traverse_preorder: a stack, so the last child is visited first
    std::vector<int> st{root};
    while (!st.empty()) {
        const int v = st.back();
        st.pop_back();
        for (int c : t.children[v]) st.push_back(c);
        if (t.leaf(v) || v == root || v == L || v == R) continue;
        const int p = t.parent[v];
        const int other = t.children[p][0] != v ? t.children[p][0] : t.children[p][1];
        uint64_t* uv = up.at(v);
        const uint64_t *upp = up.at(p), *dot = down.at(other);
        for (int i = 0; i < w; ++i) uv[i] = upp[i] | dot[i];
        u[v] = u[p] + d[other] + disco_score(upp, dot, w);
        const int total = u[v] + d[v] + disco_score(uv, down.at(v), w);
        if (total < best_score) {
            best_score = total;
            best = v;
        }
    }
    reroot_on_edge(t, best);
    suppress_unifurcations(t);
    return best_score;
}

std::vector<char> disco_tag(const FamilyTree& t, int n) {
    const std::vector<int> order = t.postorder();
    Sets down = down_sets(t, n, order);
    std::vector<char> spec(t.parent.size(), 0);
    for (int v : order) {
        if (t.leaf(v)) continue;
        if (t.children[v].size() != 2) throw std::runtime_error("disco_tag: gene tree is not binary");
        spec[v] = !intersects(down.at(t.children[v][0]), down.at(t.children[v][1]), down.w);
    }
    return spec;
}

std::vector<FamilyTree> disco_decompose(const FamilyTree& t0, const std::vector<char>& spec, int n, int min_leaves) {
    FamilyTree t = t0;
    const std::vector<int> order = t.postorder();
    std::vector<int> nsp(t.parent.size(), 0);
    {
        Sets down = down_sets(t, n, order);
        for (int v : order) {
            int c = 0;
            const uint64_t* d = down.at(v);
            for (int i = 0; i < down.w; ++i) c += __builtin_popcountll(d[i]);
            nsp[v] = c;
        }
    }
    std::vector<FamilyTree> out;
    for (int v : order) {
        if (t.leaf(v) || spec[v]) continue;
        const int l = t.children[v][0], r = t.children[v][1];
        const int del = nsp[l] < nsp[r] ? l : r;
        out.push_back(extract(t, del));
        suppress_unifurcations(out.back());
        remove_child(t, v, del);
        t.parent[del] = -1;
    }
    suppress_unifurcations(t);
    out.push_back(compact(t));
    std::vector<FamilyTree> kept;
    for (auto& x : out) {
        if (x.leaves() < min_leaves) continue;
        // DISCO unroot(): contract the right child of a two-child root if internal, else the left one
        if (x.children[x.root].size() == 2) {
            const int l = x.children[x.root][0], r = x.children[x.root][1];
            const int c = !x.leaf(r) ? r : !x.leaf(l) ? l : -1;
            if (c >= 0) {
                for (int g : x.children[c]) {
                    x.children[x.root].push_back(g);
                    x.parent[g] = x.root;
                }
                x.children[c].clear();
                remove_child(x, x.root, c);
                x.parent[c] = -1;
            }
        }
        suppress_unifurcations(x);
        kept.push_back(compact(x));
    }
    return kept;
}

std::string greedy_consensus_family(const std::vector<FamilyTree>& trees, int n, const Taxa& species) {
    if (n < 4) throw std::runtime_error("consensus: fewer than 4 species");
    struct Key {
        uint64_t a, b;
        bool operator==(const Key& o) const { return a == o.a && b == o.b; }
    };
    struct KeyHash {
        size_t operator()(const Key& k) const { return static_cast<size_t>(k.a ^ (k.b * 0x9E3779B97F4A7C15ULL)); }
    };
    struct Split { int count, tree, node; bool flip; };
    auto splitmix = [](uint64_t& x) {
        uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        return z ^ (z >> 31);
    };
    std::vector<Key> key(n);
    uint64_t seed = 0x5eed;
    Key all{0, 0};
    for (int t = 0; t < n; ++t) {
        key[t] = {splitmix(seed), splitmix(seed)};
        all.a ^= key[t].a;
        all.b ^= key[t].b;
    }
    std::unordered_map<Key, int, KeyHash> index;
    std::vector<Split> splits;
    std::vector<Key> h;
    std::vector<int> size;
    std::vector<char> has0;
    for (int g = 0; g < static_cast<int>(trees.size()); ++g) {
        const FamilyTree& t = trees[g];
        const int m = static_cast<int>(t.parent.size());
        h.assign(m, Key{0, 0});
        size.assign(m, 0);
        has0.assign(m, 0);
        for (int v : t.postorder()) {
            if (t.leaf(v)) {
                h[v] = key[t.species[v]];
                size[v] = 1;
                has0[v] = t.species[v] == 0;
                continue;
            }
            for (int c : t.children[v]) {
                h[v].a ^= h[c].a;
                h[v].b ^= h[c].b;
                size[v] += size[c];
                has0[v] |= has0[c];
            }
            if (v == t.root || size[v] < 2 || size[v] > n - 2) continue;
            const Key k = has0[v] ? Key{all.a ^ h[v].a, all.b ^ h[v].b} : h[v];
            auto [it, inserted] = index.try_emplace(k, static_cast<int>(splits.size()));
            if (inserted) splits.push_back({0, g, v, static_cast<bool>(has0[v])});
            ++splits[it->second].count;
        }
    }
    std::vector<int> ranked(splits.size());
    for (size_t i = 0; i < ranked.size(); ++i) ranked[i] = static_cast<int>(i);
    std::stable_sort(ranked.begin(), ranked.end(), [&](int x, int y) { return splits[x].count > splits[y].count; });
    std::vector<int> stack;
    std::vector<char> in_clade(n, 0);
    auto next_clade = [&](int r, std::vector<int>& clade) {
        const Split& sp = splits[ranked[r]];
        const FamilyTree& t = trees[sp.tree];
        clade.clear();
        stack.assign(1, sp.node);
        while (!stack.empty()) {
            const int v = stack.back();
            stack.pop_back();
            if (t.leaf(v)) clade.push_back(t.species[v]);
            else for (int c : t.children[v]) stack.push_back(c);
        }
        if (sp.flip) {                      // the side without species 0 is the complement in all n species
            for (int x : clade) in_clade[x] = 1;
            std::vector<int> comp;
            for (int x = 1; x < n; ++x) if (!in_clade[x]) comp.push_back(x);
            for (int x : clade) in_clade[x] = 0;
            clade.swap(comp);
        }
        return true;
    };
    return greedy_consensus_from_clades(n, static_cast<int>(ranked.size()), next_clade, species);
}

std::string newick(const FamilyTree& t, const Taxa& species, bool supports, bool lengths) {
    std::string out;
    struct Frame { int v; size_t next; };
    std::vector<Frame> st{{t.root, 0}};
    if (t.leaf(t.root)) return species.label[t.species[t.root]] + ";";
    out += '(';
    while (!st.empty()) {
        Frame& f = st.back();
        if (f.next == t.children[f.v].size()) {
            out += ')';
            if (supports && f.v != t.root && !std::isnan(t.support[f.v])) {
                char buf[32];
                std::snprintf(buf, sizeof buf, "%.6g", t.support[f.v]);
                out += buf;
            }
            if (lengths && f.v != t.root && !std::isnan(t.length[f.v])) {
                char buf[32];
                std::snprintf(buf, sizeof buf, ":%.6g", t.length[f.v]);
                out += buf;
            }
            st.pop_back();
            continue;
        }
        if (f.next > 0) out += ',';
        const int c = t.children[f.v][f.next++];
        if (t.leaf(c)) {
            out += species.label[t.species[c]];
            if (lengths && !std::isnan(t.length[c])) {
                char buf[32];
                std::snprintf(buf, sizeof buf, ":%.6g", t.length[c]);
                out += buf;
            }
        } else {
            out += '(';
            st.push_back({c, 0});           // invalidates f
        }
    }
    return out + ";";
}

std::string canonical(const FamilyTree& t, const Taxa& species) {
    std::vector<std::string> s(t.parent.size());
    for (int v : t.postorder()) {
        if (t.leaf(v)) {
            s[v] = species.label[t.species[v]];
            continue;
        }
        std::vector<std::string> parts;
        for (int c : t.children[v]) parts.push_back(std::move(s[c]));
        std::sort(parts.begin(), parts.end());
        std::string x = "(";
        for (size_t i = 0; i < parts.size(); ++i) x += (i ? "," : "") + parts[i];
        s[v] = x + ")";
    }
    return s[t.root];
}

}  // namespace wqfm
