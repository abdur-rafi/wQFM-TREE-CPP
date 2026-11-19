#include "qfm.hpp"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <thread>
#include <unordered_map>

#include "thread_pool.hpp"
#include "wqfm.hpp"

namespace wqfm {
namespace {

// ------------------------------------------------------------------ Java semantics

constexpr int8_t LEFT = -1, RIGHT = 1;   // DefaultValues.LEFT_PARTITION / RIGHT_PARTITION (0: unassigned)
enum : int { BLANK = 0, DEFERRED = 1, VIOLATED = 2, SATISFIED = 3 };

// TaxaUtils.findQuartetStatus for the sides of l0, l1 | r0, r1
inline int status4(int a, int b, int c, int d) {
    const int s = a + b + c + d;
    if (s == 4 || s == -4) return BLANK;
    if (s == 2 || s == -2) return DEFERRED;
    if (a == b && c == d && a != c) return SATISFIED;
    return VIOLATED;
}

// Quartet.sort_quartet_taxa_names
inline void java_sort(std::array<int32_t, 4>& t) {
    if (t[0] > t[1]) std::swap(t[0], t[1]);
    if (t[2] > t[3]) std::swap(t[2], t[3]);
    if (!(t[0] < t[2])) { std::swap(t[0], t[2]); std::swap(t[1], t[3]); }
}

// Quartet.hashCode on a sorted quartet: 97 * (97 * 3 + Arrays.hashCode(left)) + Arrays.hashCode(right), int arithmetic
inline int32_t quartet_hash(const std::array<int32_t, 4>& t) {
    const uint32_t hl = 31u * (31u + static_cast<uint32_t>(t[0])) + static_cast<uint32_t>(t[1]);
    const uint32_t hr = 31u * (31u + static_cast<uint32_t>(t[2])) + static_cast<uint32_t>(t[3]);
    return static_cast<int32_t>(97u * (97u * 3u + hl) + hr);
}

// Double.compare (the key order of a TreeMap<Double, ...>): -0.0 < 0.0, NaN largest
inline int java_compare(double a, double b) {
    if (a < b) return -1;
    if (a > b) return 1;
    auto bits = [](double v) {
        if (std::isnan(v)) return static_cast<int64_t>(0x7ff8000000000000LL);
        int64_t r;
        std::memcpy(&r, &v, sizeof r);
        return r;
    };
    const int64_t x = bits(a), y = bits(b);
    return x == y ? 0 : x < y ? -1 : 1;
}

// java.util.HashMap (JDK 8+): iteration visits the buckets in order, each bucket's keys in insertion order
// (resizes split buckets keeping that order). Given the hashCode()s of distinct keys in insertion order,
// returns the indices in iteration order. initial_capacity: 0 for new HashMap<>() (16 at the first put),
// else the table size a copy constructor chose. A bucket that reaches 9 keys makes Java resize (table < 64)
// or turn the bucket into a tree, whose order is not insertion order: *approx is then set.
inline uint32_t spread(int32_t h) { const uint32_t u = static_cast<uint32_t>(h); return u ^ (u >> 16); }

std::vector<int> java_hash_order(const std::vector<int32_t>& codes, int initial_capacity, std::atomic<bool>* approx) {
    int cap = 0, thr = initial_capacity;
    std::vector<int> cnt;
    size_t inserted = 0;
    auto resize = [&] {
        int ncap, nthr = 0;
        if (cap > 0) {
            ncap = cap << 1;
            if (cap >= 16) nthr = thr << 1;
        } else if (thr > 0) {
            ncap = thr;
        } else {
            ncap = 16;
            nthr = 12;
        }
        if (nthr == 0) nthr = static_cast<int>(static_cast<float>(ncap) * 0.75f);
        cap = ncap;
        thr = nthr;
        cnt.assign(cap, 0);
        for (size_t i = 0; i < inserted; ++i) ++cnt[spread(codes[i]) & (cap - 1)];
    };
    for (size_t i = 0; i < codes.size(); ++i) {
        if (cap == 0) resize();
        const int before = cnt[spread(codes[i]) & (cap - 1)]++;
        ++inserted;
        if (before >= 8) {                       // putVal: binCount >= TREEIFY_THRESHOLD - 1 -> treeifyBin
            if (cap < 64) resize();
            else if (approx) *approx = true;
        }
        if (static_cast<int>(inserted) > thr) resize();
    }
    std::vector<int> order(codes.size());
    std::iota(order.begin(), order.end(), 0);
    const uint32_t mask = cap > 0 ? static_cast<uint32_t>(cap - 1) : 0;
    std::stable_sort(order.begin(), order.end(),
                     [&](int x, int y) { return (spread(codes[x]) & mask) < (spread(codes[y]) & mask); });
    return order;
}

int table_size_for(double c) {
    int n = 1;
    while (n < c) n <<= 1;
    return n;
}

// the table size of new HashMap<>(m) for a map m of s entries (HashMap.putMapEntries)
int copy_capacity(size_t s, int jdk) {
    if (jdk >= 19) return table_size_for(std::ceil(static_cast<double>(s) / 0.75));
    return table_size_for(static_cast<int>(static_cast<float>(s) / 0.75f + 1.0f));
}

// ------------------------------------------------------------------ trees

SpeciesTree star(const std::vector<int32_t>& taxa, int n) {
    SpeciesTree t;
    const int c = t.add(-1, -1);
    for (int32_t x : taxa) {
        const int v = x < n ? t.add(x, -1) : t.add(-1, x);
        t.adj[c].push_back(v);
        t.adj[v].push_back(c);
    }
    return t;
}

// TreeHandler.mergeUnrootedTrees: root both trees at the dummy leaf, drop it, join the rest
SpeciesTree join(const SpeciesTree& t0, const SpeciesTree& t1, int32_t dummy) {
    auto find = [dummy](const SpeciesTree& t) {
        for (size_t v = 0; v < t.adj.size(); ++v)
            if (t.dummy[v] == dummy) return static_cast<int>(v);
        throw std::logic_error("dummy leaf not found while joining subtrees");
    };
    const int p0 = find(t0), p1 = find(t1);
    if (t0.adj[p0].size() != 1 || t1.adj[p1].size() != 1) throw std::logic_error("dummy taxon is not a leaf");
    SpeciesTree out;
    std::vector<int> m0(t0.adj.size(), -1), m1(t1.adj.size(), -1);
    for (size_t v = 0; v < t0.adj.size(); ++v) if (static_cast<int>(v) != p0) m0[v] = out.add(t0.taxon[v], t0.dummy[v]);
    for (size_t v = 0; v < t1.adj.size(); ++v) if (static_cast<int>(v) != p1) m1[v] = out.add(t1.taxon[v], t1.dummy[v]);
    for (size_t v = 0; v < t0.adj.size(); ++v)
        if (m0[v] >= 0) for (int w : t0.adj[v]) if (w != p0) out.adj[m0[v]].push_back(m0[w]);
    for (size_t v = 0; v < t1.adj.size(); ++v)
        if (m1[v] >= 0) for (int w : t1.adj[v]) if (w != p1) out.adj[m1[v]].push_back(m1[w]);
    const int q0 = m0[t0.adj[p0][0]], q1 = m1[t1.adj[p1][0]];
    out.adj[q0].push_back(q1);
    out.adj[q1].push_back(q0);
    return out;
}

// ------------------------------------------------------------------ the search

struct Sub {
    std::vector<int32_t> taxa;                // ids (real < n, dummy n + level), in wQFM's taxa_list_int order
    std::vector<std::array<int32_t, 4>> q;    // in wQFM's quartet_indices_list_unsorted order
    std::vector<double> w;
};

class Qfm {
public:
    Qfm(int n, const QfmOptions& opt) : n_(n), beta_(opt.beta), jdk_(opt.jdk) {
        if (opt.threads > 1) pool_ = std::make_unique<ThreadPool>(opt.threads);
    }
    SpeciesTree recurse(Sub& sp, int level);   // FMRunner.recursiveDivideAndConquer
    QfmStats stats() const {
        QfmStats s;
        s.subproblems = subproblems_;
        s.iterations = iterations_;
        s.passes = passes_;
        s.moves = moves_;
        s.dummy_quartets = dummy_quartets_;
        s.order_approx = approx_;
        return s;
    }
    std::atomic<bool> approx_{false};

private:
    struct Eval {            // one taxon's hypothetical move in an FM pass
        double gain;
        int ns;              // numSatisfied of the whole bipartition after the move
        int8_t kind;         // 0: would leave a side with one taxon, 1: no relevant quartets (gets locked), 2: candidate
    };

    const int n_;            // InitialTable.TAXA_COUNTER
    const double alpha_ = 1, beta_;
    const int jdk_;
    std::unique_ptr<ThreadPool> pool_;
    std::atomic<long> subproblems_{0}, iterations_{0}, passes_{0}, moves_{0}, dummy_quartets_{0};
};

SpeciesTree Qfm::recurse(Sub& sp, int level) {
    if (sp.taxa.size() <= 3 || sp.q.empty()) return star(sp.taxa, n_);
    ++level;
    ++subproblems_;
    const int32_t dummy = n_ + level;          // TaxaUtils.getDummyTaxonName
    const int m = static_cast<int>(sp.taxa.size());
    const size_t nq = sp.q.size();

    Sub child[2];
    {
        // local taxon ids 0..m-1, in list order
        int32_t maxid = dummy;
        for (int32_t x : sp.taxa) maxid = std::max(maxid, x);
        std::vector<int32_t> li(static_cast<size_t>(maxid) + 1, -1);
        for (int i = 0; i < m; ++i) li[sp.taxa[i]] = i;
        std::vector<int32_t> lq(4 * nq);
        for (size_t j = 0; j < nq; ++j)
            for (int k = 0; k < 4; ++k) {
                const int32_t x = sp.q[j][k];
                if (x > maxid || li[x] < 0) throw std::logic_error("quartet with a taxon outside its subproblem");
                lq[4 * j + k] = li[x];
            }
        const std::vector<double>& w = sp.w;

        // CustomDSPerLevel.fillRelevantQuartetsMap: per taxon its quartets, in list order
        std::vector<uint32_t> roff(m + 1, 0), rel(4 * nq);
        for (int32_t x : lq) ++roff[x + 1];
        for (int i = 0; i < m; ++i) roff[i + 1] += roff[i];
        {
            std::vector<uint32_t> pos(roff.begin(), roff.end() - 1);
            for (size_t j = 0; j < nq; ++j)
                for (int k = 0; k < 4; ++k) rel[pos[lq[4 * j + k]]++] = static_cast<uint32_t>(j);
        }

        // InitialBipartition.getInitialBipartitionGreedy: quartets by weight, heaviest first (TreeMap with
        // reverseOrder, equal weights in list order); map_partition is a HashMap filled in list order
        std::vector<uint32_t> by_weight(nq);
        std::iota(by_weight.begin(), by_weight.end(), 0u);
        std::stable_sort(by_weight.begin(), by_weight.end(), [&](uint32_t x, uint32_t y) { return java_compare(w[x], w[y]) > 0; });
        const std::vector<int> a_order = java_hash_order(sp.taxa, 0, &approx_);
        std::vector<int8_t> side(m, 0);
        int nleft = 0, nright = 0;
        for (uint32_t j : by_weight) {
            const int32_t* x = &lq[4 * j];
            int s1 = side[x[0]], s2 = side[x[1]], s3 = side[x[2]], s4 = side[x[3]];
            if (s1 == 0 && s2 == 0 && s3 == 0 && s4 == 0) {
                side[x[0]] = side[x[1]] = LEFT;
                side[x[2]] = side[x[3]] = RIGHT;
                nleft += 2;
                nright += 2;
                continue;
            }
            auto put = [&](int k, int8_t v, int& s) { side[x[k]] = v; s = v; (v == LEFT ? nleft : nright)++; };
            if (s1 == 0) {
                if (s2 != 0) put(0, s2 == LEFT ? LEFT : RIGHT, s1);
                else if (s3 != 0) put(0, s3 == LEFT ? RIGHT : LEFT, s1);
                else if (s4 != 0) put(0, s4 == LEFT ? RIGHT : LEFT, s1);
            }
            if (s2 == 0) put(1, s1 == LEFT ? LEFT : RIGHT, s2);
            if (s3 == 0) {
                if (s4 != 0) put(2, s4 == RIGHT ? RIGHT : LEFT, s3);
                else put(2, s1 == RIGHT ? LEFT : RIGHT, s3);
            }
            if (s4 == 0) put(3, s3 == LEFT ? LEFT : RIGHT, s4);
        }
        int flag = 0;                            // the remaining taxa, in map_partition's iteration order
        for (int i : a_order) {
            if (side[i] != 0) continue;
            if (nleft < nright) flag = 2;
            else if (nleft > nright) flag = 1;
            else ++flag;
            if (flag % 2 == 0) { side[i] = LEFT; ++nleft; }
            else { side[i] = RIGHT; ++nright; }
        }

        // FMComputer.run_FM_Algorithm_Whole
        std::vector<int8_t> cur = side;
        int sum = 0;
        for (int8_t s : cur) sum += s;
        int ns_whole = 0;                        // Bipartition_8_values.numSatisfied of the current bipartition
        for (size_t j = 0; j < nq; ++j) {
            const int32_t* x = &lq[4 * j];
            ns_whole += status4(cur[x[0]], cur[x[1]], cur[x[2]], cur[x[3]]) == SATISFIED;
        }
        double prev_max = 0;
        std::vector<int8_t> prev_map;
        std::vector<char> locked(m, 0);
        std::vector<int> free_taxa;
        std::vector<Eval> ev(m);
        struct Pass { int t; double gain; int ns; };
        std::vector<Pass> passes;
        auto evaluate = [&](int t) {
            Eval& e = ev[t];
            const int after = sum - 2 * cur[t];
            if (std::abs(after) == m - 2 || std::abs(after) == m) { e.kind = 0; return; }   // isThisSingletonBipartition
            if (roff[t] == roff[t + 1]) { e.kind = 1; return; }
            double wsb = 0, wvb = 0, wsa = 0, wva = 0;
            int nsb = 0, nsa = 0;
            for (uint32_t p = roff[t]; p < roff[t + 1]; ++p) {
                const uint32_t j = rel[p];
                const int32_t* x = &lq[4 * j];
                const int a = cur[x[0]], b = cur[x[1]], c = cur[x[2]], d = cur[x[3]];
                const int st = status4(a, b, c, d);
                if (st == SATISFIED) { wsb += w[j]; ++nsb; }      // after the move: deferred
                else if (st == VIOLATED) wvb += w[j];
                else if (st == DEFERRED) {
                    const int st2 = status4(x[0] == t ? -a : a, x[1] == t ? -b : b, x[2] == t ? -c : c, x[3] == t ? -d : d);
                    if (st2 == SATISFIED) { wsa += w[j]; ++nsa; }
                    else if (st2 == VIOLATED) wva += w[j];
                }
            }
            const double before_score = alpha_ * wsb - beta_ * wvb, after_score = alpha_ * wsa - beta_ * wva;
            e.gain = after_score - before_score;
            e.ns = ns_whole + nsa - nsb;
            e.kind = 2;
        };
        const bool parallel = pool_ && nq >= 20000;
        for (long iteration = 0;; ++iteration) {
            if (iteration > 1000000) break;      // Config.MAX_ITERATIONS_LIMIT
            ++iterations_;
            const std::vector<int8_t> start = cur;
            passes.clear();
            for (;;) {                           // run_FM_single_iteration: one pass moves one taxon
                free_taxa.clear();
                for (int t = 0; t < m; ++t) if (!locked[t]) free_taxa.push_back(t);
                if (free_taxa.empty()) break;
                if (parallel) pool_->parallel_for(static_cast<int>(free_taxa.size()), [&](int i, int) { evaluate(free_taxa[i]); });
                else for (int t : free_taxa) evaluate(t);
                int best = -1;
                for (int t : free_taxa) {
                    if (ev[t].kind == 1) locked[t] = 1;
                    else if (ev[t].kind == 2 && (best < 0 || java_compare(ev[t].gain, ev[best].gain) > 0)) best = t;
                }
                if (best < 0) {                  // every move leaves a singleton side: lock all
                    std::fill(locked.begin(), locked.end(), 1);
                    break;
                }
                // ties on the gain: the most satisfied quartets afterwards, the last in list order among those
                int chosen = -1, ties = 0, best_ns = INT_MIN;
                for (int t : free_taxa)
                    if (ev[t].kind == 2 && java_compare(ev[t].gain, ev[best].gain) == 0) {
                        ++ties;
                        if (ev[t].ns >= best_ns) { best_ns = ev[t].ns; chosen = t; }
                    }
                if (ties == 1) chosen = best;
                locked[chosen] = 1;
                cur[chosen] = static_cast<int8_t>(-cur[chosen]);
                sum += 2 * cur[chosen];
                ns_whole = ev[chosen].ns;
                passes.push_back({chosen, ev[best].gain, ns_whole});
            }
            passes_ += static_cast<long>(passes.size());
            bool more = false;                   // changeAndCheckAfterFMSingleIteration
            if (!passes.empty()) {
                double cumulative = 0, best_cumulative = static_cast<double>(INT_MIN);
                size_t at = 0;
                for (size_t i = 0; i < passes.size(); ++i) {
                    cumulative += passes[i].gain;
                    if (cumulative > best_cumulative) { best_cumulative = cumulative; at = i; }
                }
                if (best_cumulative > 0.0) {     // Config.SMALLEPSILON = 0
                    std::vector<int8_t> best_map = start;
                    for (size_t i = 0; i <= at; ++i) best_map[passes[i].t] = static_cast<int8_t>(-best_map[passes[i].t]);
                    bool repeat = false;
                    if (best_cumulative == prev_max && !prev_map.empty()) {
                        repeat = best_map == prev_map;
                        if (!repeat) {
                            repeat = true;
                            for (int i = 0; i < m && repeat; ++i) repeat = best_map[i] == -prev_map[i];
                        }
                    }
                    if (!repeat) {
                        cur = best_map;
                        sum = 0;
                        for (int8_t s : cur) sum += s;
                        ns_whole = passes[at].ns;
                        std::fill(locked.begin(), locked.end(), 0);
                        prev_max = best_cumulative;
                        prev_map = best_map;
                        moves_ += static_cast<long>(at + 1);
                        more = true;
                    }
                }
            }
            if (!more) {
                cur = start;
                break;
            }
        }

        // FMResultObject.createFMResultObjects. The final bipartition map is a copy (new HashMap<>(map)) of
        // copies of map_partition: its iteration order decides the children's taxa lists.
        std::vector<int32_t> a_codes(m);
        for (int k = 0; k < m; ++k) a_codes[k] = sp.taxa[a_order[k]];
        const std::vector<int> f_order = java_hash_order(a_codes, copy_capacity(m, jdk_), &approx_);
        for (int k : f_order) {
            const int i = a_order[k];
            child[cur[i] == LEFT ? 0 : 1].taxa.push_back(sp.taxa[i]);
        }
        child[0].taxa.push_back(dummy);
        child[1].taxa.push_back(dummy);

        // blank quartets pass to their side; deferred ones get the dummy in place of their odd taxon, and
        // those that become the same quartet are merged with the mean weight (Config.NORMALIZE_DUMMY_QUARTETS)
        struct Slot {
            std::array<int32_t, 4> key;
            double w;
            int count;
            int8_t part;
        };
        std::vector<Slot> slots;
        std::unordered_map<uint64_t, int> slot_of;
        for (size_t j = 0; j < nq; ++j) {
            const int32_t* x = &lq[4 * j];
            const int8_t s[4] = {cur[x[0]], cur[x[1]], cur[x[2]], cur[x[3]]};
            const int st = status4(s[0], s[1], s[2], s[3]);
            if (st == BLANK) {
                Sub& c = child[s[0] == LEFT ? 0 : 1];
                c.q.push_back(sp.q[j]);
                c.w.push_back(w[j]);
            } else if (st == DEFERRED) {
                const int8_t common = s[0] + s[1] + s[2] + s[3] < 0 ? LEFT : RIGHT;
                int odd = -1;
                for (int k = 0; k < 4; ++k) if (s[k] != common) odd = k;
                std::array<int32_t, 4> key = sp.q[j];
                key[odd] = dummy;
                java_sort(key);
                const uint64_t packed = static_cast<uint64_t>(key[0]) | static_cast<uint64_t>(key[1]) << 16 |
                                        static_cast<uint64_t>(key[2]) << 32 | static_cast<uint64_t>(key[3]) << 48;
                const auto [it, fresh] = slot_of.try_emplace(packed, static_cast<int>(slots.size()));
                if (fresh) {
                    slots.push_back({key, w[j], 1, common});
                } else {
                    Slot& sl = slots[it->second];
                    sl.w = (static_cast<double>(sl.count) * sl.w + w[j]) / static_cast<double>(sl.count + 1);
                    ++sl.count;
                }
            }
        }
        std::vector<int32_t> codes(slots.size());
        for (size_t k = 0; k < slots.size(); ++k) codes[k] = quartet_hash(slots[k].key);
        for (int k : java_hash_order(codes, 0, &approx_)) {
            Sub& c = child[slots[k].part == LEFT ? 0 : 1];
            c.q.push_back(slots[k].key);
            c.w.push_back(slots[k].w);
        }
        dummy_quartets_ += static_cast<long>(slots.size());
    }
    std::vector<std::array<int32_t, 4>>().swap(sp.q);
    std::vector<double>().swap(sp.w);

    SpeciesTree t[2];
    if (pool_ && child[0].q.size() >= 20000 && child[1].q.size() >= 20000) {
        auto task = pool_->submit([&] { t[1] = recurse(child[1], level); });
        t[0] = recurse(child[0], level);
        pool_->wait(task);
    } else {
        t[0] = recurse(child[0], level);
        t[1] = recurse(child[1], level);
    }
    return join(t[0], t[1], dummy);
}

// ------------------------------------------------------------------ input

std::string trim(const std::string& s) {
    size_t b = 0, e = s.size();
    while (b < e && std::isspace(static_cast<unsigned char>(s[b]))) ++b;
    while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1]))) --e;
    return s.substr(b, e - b);
}

bool parse_number(const std::string& s, double& out) {
    const std::string t = trim(s);
    if (t.empty()) return false;
    char* end = nullptr;
    out = std::strtod(t.c_str(), &end);
    return end == t.c_str() + t.size();
}

// FMRunner.populatePerInputLine and the Quartet(String) constructor
void add_line(const std::string& line, QuartetSet& qs, std::unordered_map<std::string, int>& id, const std::string& where) {
    if (std::count(line.begin(), line.end(), '(') != 3 || std::count(line.begin(), line.end(), ')') != 3)
        throw std::runtime_error(where + ": not a resolved weighted quartet ((a,b),(c,d)); w (wQFM cannot read stars from "
                                 "gene-tree polytomies): " + line);
    std::string s;
    for (char c : line) {
        if (c == ' ' || c == '(' || c == ')') continue;
        s += c == ';' ? ',' : c;
    }
    std::vector<std::string> tok;
    size_t b = 0;
    for (size_t e; (e = s.find(',', b)) != std::string::npos; b = e + 1) tok.push_back(s.substr(b, e - b));
    tok.push_back(s.substr(b));
    while (!tok.empty() && tok.back().empty()) tok.pop_back();   // String.split drops trailing empty strings
    double weight;
    if (tok.size() < 5 || !parse_number(tok[4], weight)) throw std::runtime_error(where + ": expected ((a,b),(c,d)); weight: " + line);
    std::array<int32_t, 4> t;
    for (int k = 0; k < 4; ++k) {
        const auto [it, fresh] = id.try_emplace(tok[k], static_cast<int>(qs.names.size()));
        if (fresh) qs.names.push_back(tok[k]);
        t[k] = it->second;
    }
    java_sort(t);
    qs.q.push_back(t);
    qs.w.push_back(weight);
}

}  // namespace

bool looks_like_quartets(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    std::string line;
    while (std::getline(in, line)) {
        if (line.find('(') == std::string::npos) continue;
        const size_t semi = line.rfind(';');
        double w;
        return semi != std::string::npos && parse_number(line.substr(semi + 1), w);
    }
    return false;
}

QuartetSet read_quartets(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot read " + path);
    QuartetSet qs;
    std::unordered_map<std::string, int> id;
    std::string line;
    for (long no = 1; std::getline(in, line); ++no) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) break;                 // FMRunner reads up to the first empty line
        add_line(line, qs, id, path + " line " + std::to_string(no));
    }
    if (qs.q.empty()) throw std::runtime_error("no quartets in " + path);
    return qs;
}

std::vector<uint32_t> quartet_counts(const Forest& f, int n, int threads, long* unresolved_out) {
    if (n < 4) throw std::runtime_error("quartet counting needs at least four taxa");
    std::vector<uint64_t> c3(n + 1), c4(n + 1);   // C(x, 3), C(x, 4)
    for (uint64_t x = 0; x <= static_cast<uint64_t>(n); ++x) {
        c3[x] = x < 3 ? 0 : x * (x - 1) * (x - 2) / 6;
        c4[x] = x < 4 ? 0 : x * (x - 1) * (x - 2) * (x - 3) / 24;
    }
    const uint64_t sets = c4[n];
    if (3 * sets > 1500000000ull)
        throw std::runtime_error("quartet mode: " + std::to_string(n) + " taxa have too many quartets to list (" +
                                 std::to_string(sets) + " four-taxon sets); use the default wQFM-TREE mode");
    std::vector<uint32_t> cnt(3 * sets, 0);
    std::atomic<long> unresolved{0};

    // thread k counts the four-taxon sets whose largest taxon is in [cut[k], cut[k+1]): disjoint counters
    threads = std::max(1, std::min(threads, n));
    std::vector<int> cut(threads + 1, n);
    cut[0] = 0;
    for (int k = 1, d = 0; k < threads; ++k) {
        const uint64_t target = sets * static_cast<uint64_t>(k) / static_cast<uint64_t>(threads);
        while (d < n && c4[d + 1] <= target) ++d;
        cut[k] = d;
    }
    std::vector<std::exception_ptr> err(threads);
    auto work = [&](int k) {
        try {
            std::vector<uint16_t> dist(static_cast<size_t>(n) * n);
            std::vector<int> present, depth, queue;
            long local_unresolved = 0;
            for (int g = 0; g < f.k; ++g) {
                const int off = f.tree_off[g], mg = f.tree_off[g + 1] - off;
                present.clear();
                for (int t = 0; t < n; ++t) if (f.leaf(g, t) >= 0) present.push_back(t);
                if (present.size() < 4 || present.back() < cut[k] || present[3] >= cut[k + 1]) continue;
                depth.assign(mg, -1);
                for (int s : present) {          // path lengths from leaf s (breadth first over the gene tree)
                    std::fill(depth.begin(), depth.end(), -1);
                    queue.assign(1, f.leaf(g, s) - off);
                    depth[queue[0]] = 0;
                    for (size_t h = 0; h < queue.size(); ++h) {
                        const int v = queue[h], gv = v + off;
                        auto visit = [&](int u) { if (depth[u] < 0) { depth[u] = depth[v] + 1; queue.push_back(u); } };
                        if (f.parent[gv] >= 0) visit(f.parent[gv] - off);
                        for (int i = f.child_off[gv]; i < f.child_off[gv + 1]; ++i) visit(f.children[i] - off);
                    }
                    for (int t : present) dist[static_cast<size_t>(s) * n + t] = static_cast<uint16_t>(depth[f.leaf(g, t) - off]);
                }
                const size_t np = present.size();
                for (size_t id = 3; id < np; ++id) {
                    const int d = present[id];
                    if (d < cut[k] || d >= cut[k + 1]) continue;
                    for (size_t ic = 2; ic < id; ++ic) {
                        const int c = present[ic];
                        const uint16_t* Dc = &dist[static_cast<size_t>(c) * n];
                        for (size_t ib = 1; ib < ic; ++ib) {
                            const int b = present[ib];
                            const uint16_t* Db = &dist[static_cast<size_t>(b) * n];
                            const uint64_t base = c4[d] + c3[c] + static_cast<uint64_t>(b) * (b - 1) / 2;
                            const int bc = Db[c], bd = Db[d], cd = Dc[d];
                            for (size_t ia = 0; ia < ib; ++ia) {
                                const int a = present[ia];
                                const uint16_t* Da = &dist[static_cast<size_t>(a) * n];
                                const int s1 = Da[b] + cd, s2 = Da[c] + bd, s3 = Da[d] + bc;   // ab|cd, ac|bd, ad|bc
                                int topo;
                                if (s1 < s2 && s1 < s3) topo = 0;
                                else if (s2 < s1 && s2 < s3) topo = 1;
                                else if (s3 < s1 && s3 < s2) topo = 2;
                                else { ++local_unresolved; continue; }
                                ++cnt[3 * (base + static_cast<uint64_t>(a)) + topo];
                            }
                        }
                    }
                }
            }
            unresolved += local_unresolved;
        } catch (...) {
            err[k] = std::current_exception();
        }
    };
    std::vector<std::thread> pool;
    for (int k = 1; k < threads; ++k) pool.emplace_back(work, k);
    work(0);
    for (auto& t : pool) t.join();
    for (auto& e : err) if (e) std::rethrow_exception(e);
    if (unresolved_out) *unresolved_out = unresolved;
    return cnt;
}

EmbeddedQuartets embedded_quartets(const Forest& f, const Taxa& taxa, int threads) {
    const int n = taxa.size();
    if (n < 4) throw std::runtime_error("quartet mode needs at least four taxa");
    EmbeddedQuartets out;
    std::vector<uint32_t> cnt = quartet_counts(f, n, threads, &out.unresolved);
    const auto& name = taxa.label;
    uint64_t r = 0;
    for (int d = 3; d < n; ++d)                  // co-lexicographic order: rank = C(d,4) + C(c,3) + C(b,2) + a
        for (int c = 2; c < d; ++c)
            for (int b = 1; b < c; ++b)
                for (int a = 0; a < b; ++a, ++r)
                    for (int topo = 0; topo < 3; ++topo) {
                        const uint32_t k = cnt[3 * r + topo];
                        if (!k) continue;
                        std::array<int32_t, 4> p = topo == 0 ? std::array<int32_t, 4>{a, b, c, d}
                                                  : topo == 1 ? std::array<int32_t, 4>{a, c, b, d}
                                                              : std::array<int32_t, 4>{a, d, b, c};
                        if (name[p[1]] < name[p[0]]) std::swap(p[0], p[1]);
                        if (name[p[3]] < name[p[2]]) std::swap(p[2], p[3]);
                        if (name[p[2]] < name[p[0]]) { std::swap(p[0], p[2]); std::swap(p[1], p[3]); }
                        out.q.push_back(p);
                        out.count.push_back(k);
                    }
    std::vector<uint32_t>().swap(cnt);

    // the order of wQFM's helper scripts: sorted by the text "((x,y),(z,w));" (each quartet occurs once)
    auto text_less = [&](const std::array<int32_t, 4>& x, const std::array<int32_t, 4>& y) {
        const std::string_view px[9] = {"((", name[x[0]], ",", name[x[1]], "),(", name[x[2]], ",", name[x[3]], "));"};
        const std::string_view py[9] = {"((", name[y[0]], ",", name[y[1]], "),(", name[y[2]], ",", name[y[3]], "));"};
        int i = 0, j = 0;
        size_t a = 0, b = 0;
        for (;;) {
            while (i < 9 && a == px[i].size()) { ++i; a = 0; }
            while (j < 9 && b == py[j].size()) { ++j; b = 0; }
            if (i == 9 || j == 9) return i == 9 && j < 9;
            const unsigned char cx = px[i][a], cy = py[j][b];
            if (cx != cy) return cx < cy;
            ++a;
            ++b;
        }
    };
    std::vector<uint32_t> order(out.q.size());
    std::iota(order.begin(), order.end(), 0u);
    std::sort(order.begin(), order.end(), [&](uint32_t x, uint32_t y) { return text_less(out.q[x], out.q[y]); });
    EmbeddedQuartets sorted;
    sorted.unresolved = out.unresolved;
    sorted.q.reserve(order.size());
    sorted.count.reserve(order.size());
    for (uint32_t i : order) {
        sorted.q.push_back(out.q[i]);
        sorted.count.push_back(out.count[i]);
    }
    return sorted;
}

void write_quartets(const std::string& path, const EmbeddedQuartets& e, const Taxa& taxa) {
    std::ofstream o(path);
    if (!o) throw std::runtime_error("cannot write " + path);
    for (size_t i = 0; i < e.q.size(); ++i) {
        const auto& p = e.q[i];
        o << "((" << taxa.label[p[0]] << ',' << taxa.label[p[1]] << "),(" << taxa.label[p[2]] << ',' << taxa.label[p[3]]
          << ")); " << e.count[i] << '\n';
    }
    if (!o) throw std::runtime_error("error writing " + path);
}

QuartetSet quartet_set(const EmbeddedQuartets& e, const Taxa& taxa) {
    QuartetSet qs;
    std::vector<int32_t> id(taxa.size(), -1);    // numbered in order of first appearance, as wQFM reads the file
    qs.q.reserve(e.q.size());
    qs.w.reserve(e.q.size());
    for (size_t i = 0; i < e.q.size(); ++i) {
        std::array<int32_t, 4> t;
        for (int k = 0; k < 4; ++k) {
            const int32_t x = e.q[i][k];
            if (id[x] < 0) {
                id[x] = static_cast<int32_t>(qs.names.size());
                qs.names.push_back(taxa.label[x]);
            }
            t[k] = id[x];
        }
        java_sort(t);
        qs.q.push_back(t);
        qs.w.push_back(static_cast<double>(e.count[i]));
    }
    return qs;
}

std::string qfm_tree(const QuartetSet& qs, const QfmOptions& opt, QfmStats* stats) {
    const int n = static_cast<int>(qs.names.size());
    if (2 * n + 2 >= 65536) throw std::runtime_error("quartet mode supports up to 32766 taxa");
    Sub top;
    top.q = qs.q;
    top.w = qs.w;
    // level 0: taxa_list_int is the key set of the relevant-quartets HashMap, filled quartet by quartet
    std::vector<char> seen(n, 0);
    for (const auto& t : qs.q)
        for (int32_t x : t)
            if (!seen[x]) { seen[x] = 1; top.taxa.push_back(x); }
    Qfm search(n, opt);
    {
        const std::vector<int> order = java_hash_order(top.taxa, 0, &search.approx_);
        std::vector<int32_t> taxa(order.size());
        for (size_t k = 0; k < order.size(); ++k) taxa[k] = top.taxa[order[k]];
        top.taxa = taxa;
    }
    const SpeciesTree tree = search.recurse(top, 0);
    if (stats) *stats = search.stats();
    Taxa labels;
    for (const auto& s : qs.names) labels.add(s);
    return tree.newick(labels);
}

}  // namespace wqfm
