#include "wqfm.hpp"

#include "wscorer.hpp"
#include "exact.hpp"
#include "similarity.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <random>
#include <stdexcept>

namespace wqfm {

int SpeciesTree::add(int t, int d) {
    adj.emplace_back();
    taxon.push_back(t);
    dummy.push_back(d);
    return static_cast<int>(adj.size()) - 1;
}

std::string SpeciesTree::newick(const Taxa& taxa) const {
    auto is_leaf = [&](int v) { return taxon[v] >= 0 || dummy[v] >= 0; };
    int root = 0;
    while (root < static_cast<int>(adj.size()) && is_leaf(root)) ++root;
    if (root == static_cast<int>(adj.size())) throw std::logic_error("species tree has no internal node");

    struct Frame { int v, parent; size_t next; };
    std::string out = "(";
    std::vector<Frame> st{{root, -1, 0}};
    while (!st.empty()) {
        Frame& f = st.back();
        while (f.next < adj[f.v].size() && adj[f.v][f.next] == f.parent) ++f.next;
        if (f.next == adj[f.v].size()) {
            out += ')';
            st.pop_back();
            continue;
        }
        const int c = adj[f.v][f.next++], from = f.v;
        if (out.back() != '(') out += ',';
        if (is_leaf(c)) {
            out += taxon[c] >= 0 ? taxa.label[taxon[c]] : "#dummy" + std::to_string(dummy[c]);
        } else {
            out += '(';
            st.push_back({c, from, 0});   // invalidates f
        }
    }
    return out + ";";
}

namespace {

using Clock = std::chrono::steady_clock;

double since(Clock::time_point t) { return std::chrono::duration<double>(Clock::now() - t).count(); }

SpeciesTree star(const Subproblem& sp) {
    SpeciesTree t;
    const int c = t.add(-1, -1);
    auto leaf = [&](int taxon, int dummy) {
        const int v = t.add(taxon, dummy);
        t.adj[c].push_back(v);
        t.adj[v].push_back(c);
    };
    for (int r : sp.reals) leaf(r, -1);
    for (int d : sp.dummies) leaf(-1, d);
    return t;
}

// Replace dummy leaf x0 of t0 and dummy leaf x1 of t1 by one edge between their neighbours.
SpeciesTree join(const SpeciesTree& t0, int x0, const SpeciesTree& t1, int x1) {
    auto find = [](const SpeciesTree& t, int x) {
        for (size_t v = 0; v < t.adj.size(); ++v)
            if (t.dummy[v] == x) return static_cast<int>(v);
        throw std::logic_error("dummy leaf not found while joining subtrees");
    };
    const int p0 = find(t0, x0), p1 = find(t1, x1);
    if (t0.adj[p0].size() != 1 || t1.adj[p1].size() != 1) throw std::logic_error("dummy taxon is not a leaf");
    SpeciesTree out;
    std::vector<int> m0(t0.adj.size(), -1), m1(t1.adj.size(), -1);
    for (size_t v = 0; v < t1.adj.size(); ++v) if (static_cast<int>(v) != p1) m1[v] = out.add(t1.taxon[v], t1.dummy[v]);
    for (size_t v = 0; v < t0.adj.size(); ++v) if (static_cast<int>(v) != p0) m0[v] = out.add(t0.taxon[v], t0.dummy[v]);
    for (size_t v = 0; v < t1.adj.size(); ++v)
        if (m1[v] >= 0) for (int w : t1.adj[v]) if (w != p1) out.adj[m1[v]].push_back(m1[w]);
    for (size_t v = 0; v < t0.adj.size(); ++v)
        if (m0[v] >= 0) for (int w : t0.adj[v]) if (w != p0) out.adj[m0[v]].push_back(m0[w]);
    const int q0 = m0[t0.adj[p0][0]], q1 = m1[t1.adj[p1][0]];
    out.adj[q1].push_back(q0);
    out.adj[q0].push_back(q1);
    return out;
}

}  // namespace

Search::Search(const Forest& f, const ConsensusPartitioner& cons, Trace* trace, const Replay* replay,
               const SearchOptions& opt)
    : F_(f), cons_(cons), trace_(trace), replay_(replay), compress_(opt.compress), relative_eps_(opt.relative_eps),
      fm_patience_(opt.fm_patience), fm_skip_flips_(opt.fm_skip_flips), progress_secs_(opt.progress_secs), t_start_(std::chrono::steady_clock::now()), sublog_(opt.subproblem_log),
      kappa_(opt.kappa), power_(opt.power), gamma_(opt.dummy_gamma), tqmc_(opt.tqmc), tqmc_search_(opt.tqmc && opt.tqmc_search),
      tqmc_dscale_(opt.tqmc_dscale), fm_alpha_(opt.tqmc ? opt.tqmc_alpha : std::nan("")),
      fm_skip_weak_(opt.fm_skip_weak), weak_alpha_(opt.weak_alpha), weighting_(opt.weighting), smin_(opt.support_min), smax_(opt.support_max) {
    if ((tqmc_search_ || weak_alpha_) && (trace || replay)) throw std::runtime_error("the search over alpha cannot be traced or replayed");
    if (sublog_)
        std::fprintf(sublog_, "# reals\tdummies\tinitial_score\tfinal_score\tfm_passes\tchanged\tinitial_T\tfinal_T%s\n",
                     opt.sv_search ? "\talpha" : "");
    init_exact_ = opt.init_exact;
    init_local_ = opt.init_local;
    init_verify_ = opt.init_verify;
    init_starts_ = opt.init_starts;
    init_kicks_ = opt.init_kicks;
    init_randoms_ = opt.init_randoms;
    init_small_ = opt.init_small;
    init_seed_ = opt.init_seed;
    qcounts_ = opt.quartet_counts;
    exact_log_ = opt.exact_log;
    exact_no_fm_ = opt.exact_no_fm;
    cons_fm_ = opt.cons_fm;
    cons_alt_ = opt.cons_alt;
    if (exact_no_fm_ && init_exact_ <= 0) throw std::runtime_error("--exact-no-fm needs --init-exact");
    if (init_exact_ > 0 || init_local_ > 0 || init_starts_ > 0 || cons_fm_ > 0) {
        if (opt.weighting || opt.kappa != 1 || opt.power != 0 || opt.dummy_gamma != 0 || opt.tqmc || opt.fm_skip_weak || opt.weak_alpha)
            throw std::runtime_error("--init-exact, --init-starts and --cons-fm need the default objective (unweighted, no experimental objective)");
        if (trace || replay) throw std::runtime_error("--init-exact, --init-starts and --cons-fm cannot be traced or replayed");
        if (init_exact_ > 31 || init_verify_ > 31) throw std::runtime_error("--init-exact, --init-verify: at most 31 units");
        if (init_local_ > 96) throw std::runtime_error("--init-local: at most 96 units");
        if ((init_exact_ > 0 || init_local_ > 0) && !qcounts_) throw std::logic_error("--init-exact/--init-local need the quartet counts");
        if (exact_log_)
            std::fprintf(exact_log_, "# reals\tdummies\tmethod\tfm_score\tbest_score\treplaced\tseconds\tbest_from\tverified_best\tcandidates\n");
    }
    sim_ = opt.sim;
    no_fm_ = opt.no_fm;
    sim_log_ = opt.sim_log;
    sim_ratio_ = opt.sim_ratio;
    sim_always_ = opt.sim_always;
    sim_single_ = opt.sim_single;
    if (sim_single_ && (!sim_ || sim_ratio_ || sim_always_))
        throw std::runtime_error("--sim-single needs --sim-starts with a matrix (and no --sim-ratio or --sim-always)");
    if (sim_always_ && (!sim_ || sim_ratio_)) throw std::runtime_error("--sim-always needs --sim-starts (and no --sim-ratio)");
    if (sim_ratio_ && (!sim_ || !no_fm_)) throw std::runtime_error("--sim-ratio needs --sim-starts and --no-fm");
    if (sim_ratio_ && (kappa_ != 1 || opt.dummy_gamma != 0 || opt.weighting))
        throw std::runtime_error("--sim-ratio needs the default objective (unweighted, --kappa 1, --dummy-gamma 0)");
    sv_search_ = opt.sv_search;
    sv_max_ = opt.sv_alpha_max;
    if (sv_search_) {
        if (opt.weighting || opt.kappa != 1 || opt.power != 0 || opt.dummy_gamma != 0 || opt.init_kappa >= 0 || opt.tqmc ||
            opt.fm_skip_weak || opt.weak_alpha || sim_ratio_ || sim_always_ || sim_single_ || init_exact_ > 0 || init_local_ > 0 ||
            init_starts_ > 0 || cons_fm_ > 0)
            throw std::runtime_error("--sv-alpha-search needs the default objective (unweighted) and no other start or search option");
        if (no_fm_ != (sim_ != nullptr))
            throw std::runtime_error("--sv-alpha-search: with --sim-starts it needs --no-fm (simB); without, no --no-fm");
        if (trace || replay) throw std::runtime_error("the search over alpha cannot be traced or replayed");
        if (!(sv_max_ > 0.1)) throw std::runtime_error("--sv-alpha-max must exceed 0.1");
    }
    if (sim_ || no_fm_) {
        if (opt.power != 0 || opt.tqmc || opt.fm_skip_weak || opt.weak_alpha)
            throw std::runtime_error("--sim-starts and --no-fm need an objective the scorer computes directly (no --power, --tqmc-alpha, "
                                     "--fm-skip-weak, --weak-alpha)");
        if (trace || replay) throw std::runtime_error("--sim-starts and --no-fm cannot be traced or replayed");
        if (no_fm_ && (cons_fm_ > 0 || init_local_ > 0 || init_starts_ > 0 || (init_exact_ > 0 && !exact_no_fm_)))
            throw std::runtime_error("--no-fm: --cons-fm, --init-local, --init-starts and --init-exact without --exact-no-fm run FM");
        if (sim_log_)
            std::fprintf(sim_log_, "# reals\tdummies\tcons_score\tbest_score\treplaced\tfrom\tcandidates\tseconds\t"
                                   "nj_dist\tnj_quartet\tmds_dist\tmds_quartet\tgene\n");
    }
    next_report_ns_ = static_cast<long long>(opt.progress_secs * 1e9);
    if (opt.threads > 1) threads_ = std::make_unique<ThreadPool>(opt.threads);
    tasks_ = opt.threads > 1 && !trace && !replay;
    pool_.reserve(2 * static_cast<size_t>(f.n) + 16);   // two dummies per divide step, at most n steps
}

SearchStats Search::stats() const {
    std::lock_guard<std::mutex> lk(mu_);
    SearchStats st;
    st.subproblems = subproblems_;
    st.passes = passes_;
    st.moves = moves_;
    st.tqmc_unresolved = tqmc_unresolved_;
    st.weak = weak_;
    st.exact = exact_;
    st.exact_better = exact_better_;
    st.starts = starts_;
    st.starts_better = starts_better_;
    st.local = local_;
    st.local_better = local_better_;
    st.cons = consfm_;
    st.cons_better = consfm_better_;
    st.sim = sim_n_;
    st.sim_better = sim_better_;
    st.t_setup = t_setup_;
    st.t_initial = t_initial_;
    st.t_fm = t_fm_;
    st.threads = threads_ ? threads_->threads() : 1;
    return st;
}

void Search::add_time(double& total, double secs) {
    std::lock_guard<std::mutex> lk(mu_);
    total += secs;
}

// A fresh scorer per subproblem, freed when the subproblem is done. Reusing them saved no measurable
// time, but a reused scorer kept the buffers of the largest forest it had ever held, so with several
// threads peak memory grew by up to 60% and depended on scheduling.
std::unique_ptr<IScorer> Search::acquire() {
    std::unique_ptr<IScorer> sc;
    if (weighting_) {
        WScorer::Options o;
        o.support = weighting_ & 1;
        o.length = weighting_ & 2;
        o.smin = smin_;
        o.smax = smax_;
        sc = std::make_unique<WScorer>(F_, compress_, o);
    } else {
        sc = std::make_unique<Scorer>(F_, compress_);
    }
    sc->set_kappa(power_ == 0 && !tqmc_ ? kappa_ : 1.0);   // a normalised objective combines kappa 0 and 1 itself
    sc->set_dummy_gamma(gamma_);
    return sc;
}

int Search::side0_units(IScorer& sc) const {
    int a = 0;
    for (int i = 0; i < sc.reals(); ++i) a += sc.part_real(i) == 0;
    for (int j = 0; j < sc.dummies(); ++j) a += sc.part_dummy(j) == 0;
    return a;
}

double Search::objective_value(IScorer& sc, double alpha) {
    if (!std::isnan(alpha)) {
        sc.set_kappa(0);
        const double s0 = sc.score();
        sc.set_kappa(1);
        const int a = side0_units(sc), n = sc.reals() + sc.dummies();
        return tqmc_objective(s0, s0 - sc.score(), a, n - a, F_.k, alpha, tqmc_dscale_);
    }
    if (power_ == 0) return sc.score();
    sc.set_kappa(0);
    const double s0 = sc.score();
    sc.set_kappa(1);
    const double T = s0 - sc.score();
    return T > 0 ? (s0 - kappa_ * T) / std::pow(T, power_) : 0.0;
}

// The objective (2F - kappa T) / T^power and every unit's gain. With power 0 the scorer computes it
// directly; otherwise two passes give 2F (kappa 0) and 2F - T (kappa 1), hence F, T and their changes.
double Search::objective_gains(IScorer& sc, std::vector<double>& gr, std::vector<double>& gd, double alpha) {
    if (!std::isnan(alpha)) {                 // a unit that moves changes the unit counts by one
        std::vector<double> fr, fd;
        sc.set_kappa(0);
        const double s0 = sc.gains(fr, fd);
        sc.set_kappa(1);
        const double s1 = sc.gains(gr, gd);
        const int a = side0_units(sc), n = sc.reals() + sc.dummies();
        auto obj = [&](double f2, double t, int a1) { return tqmc_objective(f2, t, a1, n - a1, F_.k, alpha, tqmc_dscale_); };
        const double T = s0 - s1, cur = obj(s0, T, a);
        for (size_t i = 0; i < gr.size(); ++i)
            gr[i] = obj(s0 + fr[i], T + fr[i] - gr[i], sc.part_real(static_cast<int>(i)) == 0 ? a - 1 : a + 1) - cur;
        for (size_t j = 0; j < gd.size(); ++j)
            gd[j] = obj(s0 + fd[j], T + fd[j] - gd[j], sc.part_dummy(static_cast<int>(j)) == 0 ? a - 1 : a + 1) - cur;
        return cur;
    }
    if (power_ == 0) return sc.gains(gr, gd);
    std::vector<double> fr, fd;
    sc.set_kappa(0);
    const double s0 = sc.gains(fr, fd);
    sc.set_kappa(1);
    const double s1 = sc.gains(gr, gd);
    auto obj = [&](double f2, double t) { return t > 0 ? (f2 - kappa_ * t) / std::pow(t, power_) : 0.0; };
    const double T = s0 - s1, cur = obj(s0, T);
    for (size_t i = 0; i < gr.size(); ++i) gr[i] = obj(s0 + fr[i], T + fr[i] - gr[i]) - cur;
    for (size_t j = 0; j < gd.size(); ++j) gd[j] = obj(s0 + fd[j], T + fd[j] - gd[j]) - cur;
    return cur;
}

void Search::release(std::unique_ptr<IScorer> sc) {
    sc.reset();
}

SpeciesTree Search::run() {
    Subproblem top;
    for (int t = 0; t < F_.n; ++t) top.reals.push_back(t);
    std::unique_ptr<IScorer> sc = prepare(top, nullptr, 0);
    return recurse(top, std::move(sc));
}

std::unique_ptr<IScorer> Search::prepare(Subproblem& sp, const IScorer* parent, int side) {
    std::unique_ptr<IScorer> sc = acquire();
    sc->set_pool(threads_.get());
    auto t0 = Clock::now();
    if (parent && compress_) sc->setup_child(sp, *parent, side);
    else sc->setup(sp, pool_);
    add_time(t_setup_, since(t0));
    t0 = Clock::now();
    if (sim_single_) {                         // one similarity split, no consensus start, nothing scored
        std::vector<int8_t> side;
        if (sim_->single(sp, pool_, side)) {
            const size_t R = sp.reals.size();
            sp.part_r.assign(side.begin(), side.begin() + static_cast<std::ptrdiff_t>(R));
            sp.part_d.assign(side.begin() + static_cast<std::ptrdiff_t>(R), side.end());
            ++sim_n_;
            ++sim_better_;
            if (sim_log_) {
                sc->set_partition(sp.part_r, sp.part_d);
                const double v = sc->score();
                std::lock_guard<std::mutex> lk(log_mu_);
                std::fprintf(sim_log_, "%zu\t%zu\tnan\t%.17g\t1\t%d\t1\t%.3f\tnan\tnan\tnan\tnan\tnan\n", R, sp.dummies.size(), v,
                             static_cast<int>(SimilarityStarts::NJ_DIST), since(t0));
            }
        } else {
            cons_.make(sp, true, *sc, pool_, trace_, replay_);
        }
    } else {
        cons_.make(sp, true, *sc, pool_, trace_, replay_);   // Java passes allowSingleton = true
        if (sim_ || no_fm_) sim_start(sp, *sc);
    }
    add_time(t_initial_, since(t0));
    return sc;
}

// A subproblem with more than 3 units is split in two, so a binary tree on n taxa has n - 3 of them:
// the count is a good measure of progress (the large ones come first, so time is not linear in it).
void Search::report_progress() {
    if (progress_secs_ <= 0) return;
    const long long now = std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t_start_).count();
    long long due = next_report_ns_.load();
    if (now < due || !next_report_ns_.compare_exchange_strong(due, now + static_cast<long long>(progress_secs_ * 1e9))) return;
    const long total = std::max(1, F_.n - 3);
    const long done = std::min(subproblems_.load(), total);
    std::fprintf(stderr, "[%7.1f s] search: %ld of ~%ld subproblems (%.0f%%), %ld FM passes, %ld moves\n",
                 now / 1e9, done, total, 100.0 * done / total, passes_.load(), moves_.load());
}

SpeciesTree Search::recurse(Subproblem& sp, std::unique_ptr<IScorer> sc) {
    ++subproblems_;
    report_progress();
    const Replay::Sub* rs = nullptr;
    if (trace_ || replay_) {
        const std::string key = sub_key(sp, pool_);
        if (trace_) {
            trace_->line("S " + key);
            trace_->line("I " + part_bits(sp.part_r, sp.part_d));
        }
        if (replay_) {
            auto it = replay_->subs.find(key);
            if (it != replay_->subs.end()) rs = &it->second;
        }
    }

    const auto t0 = Clock::now();
    sc->set_partition(sp.part_r, sp.part_d);
    double initial_score = 0, initial_T = 0;
    std::vector<int8_t> init_r, init_d;
    auto total = [](IScorer& s) {              // T: the weight of the quartets with two units on each side
        const double k = s.kappa();
        s.set_kappa(0);
        const double s0 = s.score();
        s.set_kappa(1);
        const double t = s0 - s.score();
        s.set_kappa(k);
        return t;
    };
    if (sublog_) {
        initial_score = objective_value(*sc, fm_alpha_);
        initial_T = total(*sc);
        init_r = sp.part_r;
        init_d = sp.part_d;
    }
    size_t pass = 0;
    auto weak = [&] {                          // no side with one unit (FM must move it) and objective <= 0
        const int a = side0_units(*sc), n = sc->reals() + sc->dummies();
        return a > 1 && n - a > 1 && objective_value(*sc, fm_alpha_) <= 0;
    };
    bool skip = (exact_no_fm_ && static_cast<int>(sp.size()) <= init_exact_) || no_fm_;   // the best of all bipartitions / the start instead
    if (fm_skip_weak_) {
        const int a = side0_units(*sc), n = sc->reals() + sc->dummies();
        if (a == 1 || n - a == 1) {            // a one-unit side scores 0: every candidate with 2+ units per side scored <= 0
            cons_.make(sp, false, *sc, pool_, nullptr, nullptr);
            sc->set_partition(sp.part_r, sp.part_d);
        }
        skip = weak();
        if (skip) ++weak_;
    }
    if (tqmc_search_) {
        if (!search_alpha(sp, *sc, 0, 6, pass)) ++tqmc_unresolved_;
    } else if (sv_search_ && !no_fm_) {
        if (!search_sv_alpha(sp, *sc, 0, sv_max_, pass)) ++tqmc_unresolved_;
    } else if (!skip) for (int itr = 0;;) {    // QFM2.recurse: while(oneInteration) if(++itr > 5) break
        const Replay::Pass* rp = nullptr;
        if (rs) {
            if (pass >= rs->passes.size()) throw std::runtime_error("replay: more FM passes than in the Java trace");
            rp = &rs->passes[pass];
        }
        ++pass;
        if (!fm_pass(sp, *sc, rp, fm_alpha_)) break;
        if (++itr > 5) break;
    }
    if (weak_alpha_ && weak()) {
        ++weak_;
        std::vector<int8_t> r(sp.reals.size()), d(sp.dummies.size());
        for (size_t i = 0; i < r.size(); ++i) r[i] = static_cast<int8_t>(sc->part_real(static_cast<int>(i)));
        for (size_t j = 0; j < d.size(); ++j) d[j] = static_cast<int8_t>(sc->part_dummy(static_cast<int>(j)));
        if (!search_alpha(sp, *sc, 0, 3, pass)) {
            ++tqmc_unresolved_;
            sc->set_partition(r, d);
        }
    }
    if (init_exact_ > 0 || init_local_ > 0 || init_starts_ > 0 || cons_fm_ > 0) best_start(sp, *sc, pass);
    add_time(t_fm_, since(t0));
    for (size_t i = 0; i < sp.reals.size(); ++i) sp.part_r[i] = static_cast<int8_t>(sc->part_real(static_cast<int>(i)));
    for (size_t j = 0; j < sp.dummies.size(); ++j) sp.part_d[j] = static_cast<int8_t>(sc->part_dummy(static_cast<int>(j)));
    if (trace_) trace_->line("F " + part_bits(sp.part_r, sp.part_d));
    if (sublog_) {
        const double final_score = objective_value(*sc, fm_alpha_);
        bool same = true, flipped = true;         // the same bipartition, or its sides swapped
        for (size_t i = 0; i < init_r.size(); ++i) { same &= init_r[i] == sp.part_r[i]; flipped &= init_r[i] != sp.part_r[i]; }
        for (size_t j = 0; j < init_d.size(); ++j) { same &= init_d[j] == sp.part_d[j]; flipped &= init_d[j] != sp.part_d[j]; }
        std::lock_guard<std::mutex> lk(log_mu_);
        std::fprintf(sublog_, "%zu\t%zu\t%.17g\t%.17g\t%zu\t%d\t%.17g\t%.17g", sp.reals.size(), sp.dummies.size(),
                     initial_score, final_score, pass, same || flipped ? 0 : 1, initial_T, total(*sc));
        if (sv_search_) std::fprintf(sublog_, "\t%.4g", sp.sv_alpha);
        std::fputc('\n', sublog_);
    }

    // divide: each side gets a new dummy taxon standing for the other side
    std::vector<int> rts[2], dts[2];
    for (size_t i = 0; i < sp.reals.size(); ++i) rts[sp.part_r[i]].push_back(sp.reals[i]);
    for (size_t j = 0; j < sp.dummies.size(); ++j) dts[sp.part_d[j]].push_back(sp.dummies[j]);
    Subproblem child[2];
    std::unique_ptr<IScorer> child_sc[2];
    int fresh[2];
    for (int s = 0; s < 2; ++s) {
        fresh[s] = pool_.add(rts[1 - s], dts[1 - s]);
        child[s].reals = rts[s];
        child[s].dummies = dts[s];
        child[s].dummies.push_back(fresh[s]);
        if (child[s].size() > 3) child_sc[s] = prepare(child[s], sc.get(), s);
    }
    release(std::move(sc));                      // done with this subproblem's scorer

    // fork-join: child 1 as a task (picked up by an idle thread), child 0 here
    SpeciesTree t[2];
    std::shared_ptr<ThreadPool::Task> task;
    if (tasks_ && child[0].size() > 3 && child[1].size() > 3)
        task = threads_->submit([this, &child, &child_sc, &t] { t[1] = recurse(child[1], std::move(child_sc[1])); });
    try {
        t[0] = child[0].size() > 3 ? recurse(child[0], std::move(child_sc[0])) : star(child[0]);
    } catch (...) {
        if (task) {                              // the task refers to this frame: let it finish first
            try { threads_->wait(task); } catch (...) {}
        }
        throw;
    }
    if (task) threads_->wait(task);
    else t[1] = child[1].size() > 3 ? recurse(child[1], std::move(child_sc[1])) : star(child[1]);
    return join(t[0], fresh[0], t[1], fresh[1]);
}

// TREE-QMC's search over alpha (Graph::get_cut): bisect alpha in [lower, upper] ([0, 6] in TREE-QMC) down to a
// width of 0.1 and keep the bipartition of the largest alpha whose cut weight, 4S + (2 - 2 alpha) V + (2 - alpha) D,
// is positive with at least 2 units per side. Each alpha gets its own initial bipartition (the consensus
// candidates compared at that alpha) and FM passes (counted in passes). Returns false if no alpha qualifies
// (TREE-QMC leaves the subproblem unresolved); the bipartition is then the one of the smallest alpha tried.
bool Search::search_alpha(Subproblem& sp, IScorer& sc, double lower, double upper, size_t& passes) {
    const int n = sc.reals() + sc.dummies();
    std::vector<int8_t> keep_r, keep_d;
    bool found = false;
    while (lower + 0.1 < upper) {
        const double alpha = (lower + upper) / 2;
        cons_.make(sp, true, sc, pool_, nullptr, nullptr, alpha);
        sc.set_partition(sp.part_r, sp.part_d);
        for (int itr = 0;;) {
            ++passes;
            if (!fm_pass(sp, sc, nullptr, alpha)) break;
            if (++itr > 5) break;
        }
        sc.set_kappa(0);
        const double s0 = sc.score();
        sc.set_kappa(1);
        const double T = s0 - sc.score();
        const int a = side0_units(sc);
        const double w = tqmc_objective(s0, T, a, n - a, F_.k, alpha, tqmc_dscale_);
        const double mag = tqmc_objective(s0, T, a, n - a, F_.k, 0, tqmc_dscale_);   // 4S + 2V + 2D
        if (w > 1e-9 * mag && a > 1 && n - a > 1) {
            lower = alpha;
            found = true;
            keep_r.resize(sp.reals.size());
            keep_d.resize(sp.dummies.size());
            for (size_t i = 0; i < keep_r.size(); ++i) keep_r[i] = static_cast<int8_t>(sc.part_real(static_cast<int>(i)));
            for (size_t j = 0; j < keep_d.size(); ++j) keep_d[j] = static_cast<int8_t>(sc.part_dummy(static_cast<int>(j)));
        } else {
            upper = alpha;
        }
    }
    if (found) sc.set_partition(keep_r, keep_d);
    sc.set_kappa(power_ == 0 && !tqmc_ ? kappa_ : 1.0);   // as acquire() left it
    return found;
}

// sv_search without no_fm: search_alpha's bisection with satisfied - alpha violated (kappa = 2 alpha / (1 + alpha), so
// 2F - kappa T > 0 iff S + U/2 > alpha (V + U/2)): each alpha in [lower, upper] gets the consensus start chosen at that
// alpha and FM passes at that alpha; the bipartition of the largest alpha whose objective is positive with 2+ units per
// side is kept (sp.sv_alpha). Returns false if no alpha qualifies; the bipartition is then the smallest alpha's.
bool Search::search_sv_alpha(Subproblem& sp, IScorer& sc, double lower, double upper, size_t& passes) {
    const int n = sc.reals() + sc.dummies();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<int8_t> keep_r, keep_d;
    bool found = false;
    sp.sv_alpha = nan;
    while (lower + 0.1 < upper) {
        const double alpha = (lower + upper) / 2, K = 2 * alpha / (1 + alpha);
        sc.set_kappa(K);
        cons_.make(sp, true, sc, pool_, nullptr, nullptr);
        sc.set_partition(sp.part_r, sp.part_d);
        for (int itr = 0;;) {
            ++passes;
            if (!fm_pass(sp, sc, nullptr, nan)) break;
            if (++itr > 5) break;
        }
        sc.set_kappa(0);
        const double s0 = sc.score();             // 2F
        sc.set_kappa(1);
        const double T = s0 - sc.score();
        const int a = side0_units(sc);
        if (s0 - K * T > 1e-9 * T && T > 0 && a > 1 && n - a > 1) {
            lower = alpha;
            found = true;
            sp.sv_alpha = alpha;
            keep_r.resize(sp.reals.size());
            keep_d.resize(sp.dummies.size());
            for (size_t i = 0; i < keep_r.size(); ++i) keep_r[i] = static_cast<int8_t>(sc.part_real(static_cast<int>(i)));
            for (size_t j = 0; j < keep_d.size(); ++j) keep_d[j] = static_cast<int8_t>(sc.part_dummy(static_cast<int>(j)));
        } else {
            upper = alpha;
        }
    }
    if (found) sc.set_partition(keep_r, keep_d);
    sc.set_kappa(kappa_);
    return found;
}

// init_exact / init_local / init_starts (SearchOptions): replace FM's bipartition by a higher-scoring one if one
// is found. Starting FM there instead would end there, so this measures how far changing only the initial
// bipartition can go (with ties resolved towards the default). exact_no_fm: FM did not run, so up to init_exact
// units the best of all bipartitions replaces the initial one (unless that is one of the best). cons_fm: FM from
// more consensus candidates in larger subproblems (method C).
void Search::best_start(Subproblem& sp, IScorer& sc, size_t& passes) {
    const int R = static_cast<int>(sp.reals.size()), D = static_cast<int>(sp.dummies.size()), m = R + D;
    const auto t0 = Clock::now();
    std::vector<int8_t> cur_r(R), cur_d(D);
    for (int i = 0; i < R; ++i) cur_r[i] = static_cast<int8_t>(sc.part_real(i));
    for (int j = 0; j < D; ++j) cur_d[j] = static_cast<int8_t>(sc.part_dummy(j));
    const double fm = sc.score();
    const double tol = std::max(1e-6, 1e-9 * std::fabs(fm));
    double best = fm, verified = std::nan("");
    int from = -1, ncand = -1;
    bool replaced = false;
    std::vector<int8_t> best_r = cur_r, best_d = cur_d;

    uint64_t h = 1469598103934665603ull ^ init_seed_;   // FNV-1a over the subproblem's taxa, unit by unit
    auto mix = [&](uint64_t x) { h ^= x; h *= 1099511628211ull; };
    for (int t : sp.reals) mix(static_cast<uint64_t>(t));
    for (int id : sp.dummies) { mix(~0ull); for (int t : pool_[id].flat) mix(static_cast<uint64_t>(t)); }

    char method;
    if (m <= init_exact_ || m <= init_local_) {
        // X: no FM ran (exact_no_fm), cur is the initial bipartition; a one-unit side is always replaced
        method = m <= init_exact_ ? (exact_no_fm_ ? 'X' : 'E') : 'L';
        ++(method == 'L' ? local_ : exact_);
        int cnt[2] = {0, 0};
        for (int8_t x : cur_r) ++cnt[x];
        for (int8_t x : cur_d) ++cnt[x];
        const bool force = method == 'X' && (cnt[0] < 2 || cnt[1] < 2);
        std::vector<int> unit(F_.n, -1);
        std::vector<double> weight(F_.n, 0.0), coeff(F_.n, 0.0);
        for (int i = 0; i < R; ++i) { unit[sp.reals[i]] = i; weight[sp.reals[i]] = 1.0; }
        for (int j = 0; j < D; ++j) {
            pool_.coeffs(sp.dummies[j], 1.0, coeff);
            for (int t : pool_[sp.dummies[j]].flat) { unit[t] = R + j; weight[t] = 1.0 / coeff[t]; }
        }
        for (int t = 0; t < F_.n; ++t) if (unit[t] < 0) throw std::logic_error("--init-exact: a taxon in no unit");
        const UnitQuartets uq(*qcounts_, F_.n, unit, weight, m);
        std::vector<int8_t> side(m);
        for (int i = 0; i < R; ++i) side[i] = cur_r[i];
        for (int j = 0; j < D; ++j) side[R + j] = cur_d[j];
        const double check = uq.score(side);
        if (std::fabs(check - fm) > std::max(1e-6, 1e-9 * std::fabs(fm)))
            throw std::logic_error("--init-exact: quartet-table score " + std::to_string(check) + " != scorer " + std::to_string(fm));
        double b;
        if (method != 'L') {
            b = uq.best(side, threads_.get());
        } else {
            std::vector<std::vector<int8_t>> starts{side};
            std::vector<int8_t> cands;
            Subproblem copy = sp;
            cons_.make(copy, true, sc, pool_, nullptr, nullptr, std::nan(""), &cands);
            for (size_t o = 0; o + m <= cands.size(); o += m) starts.emplace_back(cands.begin() + o, cands.begin() + o + m);
            UnitQuartets::LocalOptions lo;
            lo.kicks = init_kicks_;
            lo.randoms = init_randoms_;
            lo.small = init_small_;
            lo.seed = h;
            b = uq.local_best(side, starts, lo, &from);
            if (m <= init_verify_) {
                std::vector<int8_t> ex;
                verified = uq.best(ex, threads_.get());
            }
        }
        if (b > fm + tol || force) {
            best = b;
            replaced = true;
            for (int i = 0; i < R; ++i) best_r[i] = side[i];
            for (int j = 0; j < D; ++j) best_d[j] = side[R + j];
        }
    } else if (cons_fm_ > 0) {
        // FM from the best-scoring other candidates (FM from the initial bipartition, sp.part_r / part_d, is done)
        method = 'C';
        ++consfm_;
        std::vector<int8_t> sides;
        std::vector<double> scores;
        std::vector<int> kinds;
        cons_.alternatives(sp, sc, pool_, cons_alt_, sides, scores, kinds);
        ncand = static_cast<int>(kinds.size());
        auto key = [&](const int8_t* s) {          // unit 0 on side 0
            std::string k(m, '0');
            for (int u = 0; u < m; ++u) k[u] = static_cast<char>('0' + (s[u] ^ s[0]));
            return k;
        };
        std::vector<int8_t> init(sp.part_r);
        init.insert(init.end(), sp.part_d.begin(), sp.part_d.end());
        const std::string k0 = key(init.data());
        std::vector<int> idx(ncand);
        for (int q = 0; q < ncand; ++q) idx[q] = q;
        std::stable_sort(idx.begin(), idx.end(), [&](int a, int b) { return scores[a] > scores[b]; });
        int runs = 1;
        for (int q : idx) {
            if (runs >= cons_fm_) break;
            const int8_t* s = &sides[static_cast<size_t>(q) * m];
            if (key(s) == k0) continue;
            ++runs;
            sc.set_partition(std::vector<int8_t>(s, s + R), std::vector<int8_t>(s + R, s + m));
            for (int itr = 0;;) {
                ++passes;
                if (!fm_pass(sp, sc, nullptr, std::nan(""))) break;
                if (++itr > 5) break;
            }
            const double v = sc.score();
            if (v > best + tol) {
                best = v;
                from = kinds[q];
                replaced = true;
                for (int i = 0; i < R; ++i) best_r[i] = static_cast<int8_t>(sc.part_real(i));
                for (int j = 0; j < D; ++j) best_d[j] = static_cast<int8_t>(sc.part_dummy(j));
            }
        }
    } else if (init_starts_ > 0) {
        method = 'K';
        ++starts_;
        std::mt19937_64 rng(h);
        const int kmax = std::max(2, m / 10);
        for (int s = 0; s < init_starts_; ++s) {      // FM from the best so far with 2..kmax random units moved
            std::vector<int8_t> r = best_r, d = best_d;
            int cnt[2] = {0, 0};
            for (int8_t x : r) ++cnt[x];
            for (int8_t x : d) ++cnt[x];
            const int k = 2 + static_cast<int>(rng() % static_cast<uint64_t>(kmax - 1));
            for (int j = 0; j < k; ++j) {
                const int u = static_cast<int>(rng() % static_cast<uint64_t>(m));
                int8_t& x = u < R ? r[u] : d[u - R];
                if (cnt[x] <= 2) continue;
                --cnt[x];
                x = static_cast<int8_t>(1 - x);
                ++cnt[x];
            }
            sc.set_partition(r, d);
            for (int itr = 0;;) {
                ++passes;
                if (!fm_pass(sp, sc, nullptr, std::nan(""))) break;
                if (++itr > 5) break;
            }
            const double v = sc.score();
            if (v > best + tol) {
                best = v;
                from = 3;
                replaced = true;
                for (int i = 0; i < R; ++i) best_r[i] = static_cast<int8_t>(sc.part_real(i));
                for (int j = 0; j < D; ++j) best_d[j] = static_cast<int8_t>(sc.part_dummy(j));
            }
        }
    } else {
        return;
    }
    sc.set_partition(replaced ? best_r : cur_r, replaced ? best_d : cur_d);
    if (replaced) {
        const double v = sc.score();
        if (std::fabs(v - best) > std::max(1e-6, 1e-9 * std::fabs(best)))
            throw std::logic_error("best start: the scorer gives " + std::to_string(v) + ", expected " + std::to_string(best));
        ++(method == 'E' || method == 'X' ? exact_better_ : method == 'L' ? local_better_ : method == 'C' ? consfm_better_ : starts_better_);
    }
    if (exact_log_) {
        std::lock_guard<std::mutex> lk(log_mu_);
        std::fprintf(exact_log_, "%d\t%d\t%c\t%.17g\t%.17g\t%d\t%.3f\t%d\t%.17g\t%d\n", R, D, method, fm, best, replaced ? 1 : 0,
                     since(t0), replaced ? from : -1, verified, ncand);
    }
}

// sim / no_fm (SearchOptions), after the consensus initial bipartition: with no_fm a one-unit side is not allowed
// (FM would move it), so the best consensus candidate with 2+ units per side replaces it; with sim, the best-scoring
// similarity candidate replaces the start if it scores higher (ties: the consensus one), or always with sim_always.
void Search::sim_start(Subproblem& sp, IScorer& sc) {
    const int R = static_cast<int>(sp.reals.size()), D = static_cast<int>(sp.dummies.size()), m = R + D;
    const auto t0 = Clock::now();
    if (no_fm_) {
        int a = 0;
        for (int8_t x : sp.part_r) a += x;
        for (int8_t x : sp.part_d) a += x;
        if (a < 2 || m - a < 2) cons_.make(sp, false, sc, pool_, nullptr, nullptr);
    }
    if (!sim_) return;
    ++sim_n_;
    if (sim_ratio_ || sv_search_) {
        // the consensus candidates with 2+ units per side, then the similarity ones, all judged by the ratio (sv_search:
        // by satisfied - alpha violated at the alpha the bisection keeps; the log then shows satisfied - violated)
        std::vector<int8_t> all, sides;
        std::vector<int> kinds;
        cons_.make(sp, false, sc, pool_, nullptr, nullptr, std::numeric_limits<double>::quiet_NaN(), &all);
        const size_t ncons = m ? all.size() / m : 0;
        sim_->candidates(sp, pool_, &sc.forest(), sides, kinds);
        all.insert(all.end(), sides.begin(), sides.end());
        const size_t count = m ? all.size() / m : 0;
        if (!count) return;                       // keep the consensus start
        std::vector<double> s0, s1;               // 2F and 2F - T of each candidate
        sc.set_kappa(0);
        score_sides(sc, R, D, all, s0);
        sc.set_kappa(1);
        score_sides(sc, R, D, all, s1);
        auto ratio = [&](size_t q) {
            const double f2 = s0[q], T = s0[q] - s1[q];
            if (sim_ratio_ == 3) {
                int a = 0;
                for (int u = 0; u < m; ++u) a += all[q * m + u] == 0;
                return tqmc_objective(f2, T, a, m - a, F_.k, -1.0, tqmc_dscale_);
            }
            if (!(T > 0)) return -std::numeric_limits<double>::infinity();
            return sim_ratio_ == 1 ? f2 / 2 / T : (f2 - T) / std::sqrt(T);
        };
        const double nan = std::nan("");
        double src[SimilarityStarts::kSources];
        for (double& x : src) x = nan;
        auto value = [&](size_t q) { return sv_search_ ? s1[q] : ratio(q); };
        size_t best = 0;
        double bv = value(0), cons_best = ncons ? bv : nan;
        for (size_t q = 0; q < count; ++q) {
            const double v = q ? value(q) : bv;
            if (q < ncons) { if (v > cons_best) cons_best = v; }
            else
                for (int b = 0; b < SimilarityStarts::kSources; ++b)
                    if ((kinds[q - ncons] >> b & 1) && (std::isnan(src[b]) || v > src[b])) src[b] = v;
            if (v > bv) { bv = v; best = q; }
        }
        if (sv_search_) {
            // search_sv_alpha's bisection, the candidates compared exactly at each alpha (first best wins)
            double lower = 0, upper = sv_max_;
            bool found = false;
            sp.sv_alpha = nan;
            while (lower + 0.1 < upper) {
                const double alpha = (lower + upper) / 2, K = 2 * alpha / (1 + alpha);
                size_t b = 0;
                double w = s0[0] - K * (s0[0] - s1[0]);
                for (size_t q = 1; q < count; ++q) {
                    const double x = s0[q] - K * (s0[q] - s1[q]);
                    if (x > w) { w = x; b = q; }
                }
                const double T = s0[b] - s1[b];
                if (w > 1e-9 * T && T > 0) {
                    lower = alpha;
                    found = true;
                    best = b;
                    sp.sv_alpha = alpha;
                } else {
                    upper = alpha;
                    if (!found) best = b;              // none positive yet: the smallest alpha tried so far
                }
            }
            if (!found) ++tqmc_unresolved_;
            bv = s1[best];
        }
        const int8_t* bs = &all[best * m];
        sp.part_r.assign(bs, bs + R);
        sp.part_d.assign(bs + R, bs + m);
        sc.set_partition(sp.part_r, sp.part_d);
        sc.set_kappa(0);
        const double v0 = sc.score();
        sc.set_kappa(1);
        const double v = sc.score();
        if (std::fabs(v - s1[best]) > std::max(1e-6, 1e-9 * std::fabs(v)) || std::fabs(v0 - s0[best]) > std::max(1e-6, 1e-9 * std::fabs(v0)))
            throw std::logic_error("similarity ratio: the scorer gives " + std::to_string(v0) + ", " + std::to_string(v) + "; the batch " +
                                   std::to_string(s0[best]) + ", " + std::to_string(s1[best]));
        const bool replaced = best >= ncons;
        if (replaced) ++sim_better_;
        if (sim_log_) {
            std::lock_guard<std::mutex> lk(log_mu_);
            std::fprintf(sim_log_, "%d\t%d\t%.17g\t%.17g\t%d\t%d\t%zu\t%.3f\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\n", R, D, cons_best,
                         bv, replaced ? 1 : 0, replaced ? kinds[best - ncons] : 0, count, since(t0), src[0], src[1], src[2], src[3],
                         src[4]);
        }
        return;
    }
    sc.set_partition(sp.part_r, sp.part_d);
    const double base = sc.score();
    std::vector<int8_t> sides;
    std::vector<int> kinds;
    std::vector<double> scores;
    sim_->candidates(sp, pool_, &sc.forest(), sides, kinds);
    score_sides(sc, R, D, sides, scores);
    int best = -1;
    double src[SimilarityStarts::kSources];
    for (double& x : src) x = std::nan("");
    for (int q = 0; q < static_cast<int>(scores.size()); ++q) {
        if (best < 0 || scores[q] > scores[best]) best = q;
        for (int b = 0; b < SimilarityStarts::kSources; ++b)
            if ((kinds[q] >> b & 1) && (std::isnan(src[b]) || scores[q] > src[b])) src[b] = scores[q];
    }
    const double tol = std::max(1e-6, 1e-9 * std::fabs(base));
    const bool replaced = best >= 0 && (sim_always_ || scores[best] > base + tol);
    if (replaced) {
        const int8_t* s = &sides[static_cast<size_t>(best) * m];
        sp.part_r.assign(s, s + R);
        sp.part_d.assign(s + R, s + m);
        sc.set_partition(sp.part_r, sp.part_d);
        const double v = sc.score();
        if (std::fabs(v - scores[best]) > std::max(1e-6, 1e-9 * std::fabs(v)))
            throw std::logic_error("similarity start: the scorer gives " + std::to_string(v) + ", the batch " + std::to_string(scores[best]));
        ++sim_better_;
    }
    if (sim_log_) {
        std::lock_guard<std::mutex> lk(log_mu_);
        std::fprintf(sim_log_, "%d\t%d\t%.17g\t%.17g\t%d\t%d\t%zu\t%.3f\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\n", R, D, base,
                     replaced ? scores[best] : base, replaced ? 1 : 0, replaced ? kinds[best] : 0, kinds.size(), since(t0),
                     src[0], src[1], src[2], src[3], src[4]);
    }
}

// One FM pass (QFM2.oneInteration + swapMax): repeatedly move the unlocked unit with the largest gain
// out of a side with more than 2 units, then keep the prefix with the largest cumulative gain.
bool Search::fm_pass(Subproblem& sp, IScorer& sc, const Replay::Pass* rp, double alpha) {
    const int R = static_cast<int>(sp.reals.size()), D = static_cast<int>(sp.dummies.size());
    int cnt[2] = {0, 0};
    for (int i = 0; i < R; ++i) ++cnt[sc.part_real(i)];
    for (int j = 0; j < D; ++j) ++cnt[sc.part_dummy(j)];
    const bool singleton = cnt[0] == 1 || cnt[1] == 1;
    std::vector<char> lock_r(R, 0), lock_d(D, 0);
    struct Move { bool dummy; int index; };
    std::vector<Move> swaps;
    std::vector<double> gr, gd;
    double cg = 0, max_cg = 0, moved = 0;   // moved: sum of |gain| of the moves so far
    int max_idx = -1;

    for (size_t step = 0;; ++step) {
        objective_gains(sc, gr, gd, alpha);
        int best = -1;
        double bg = 0;
        bool dum = false;
        for (int i = 0; i < R; ++i) {
            if (lock_r[i] || cnt[sc.part_real(i)] <= 2) continue;
            if (best == -1 || bg < gr[i]) { best = i; bg = gr[i]; }
        }
        for (int j = 0; j < D; ++j) {
            if (lock_d[j] || cnt[sc.part_dummy(j)] <= 2) continue;
            if (best == -1 || bg < gd[j]) { best = j; bg = gd[j]; dum = true; }
        }
        const int own = best;
        const bool own_dum = dum;
        const double own_gain = bg;
        if (rp) {                              // follow Java's move, keep ours for the trace
            if (step < rp->moves.size()) {
                const Replay::Move& m = rp->moves[step];
                dum = m.dummy != 0;
                best = m.index;
                if (best < 0 || best >= (dum ? D : R) || (dum ? lock_d[best] : lock_r[best]))
                    throw std::runtime_error("replay: invalid move in the Java trace");
                bg = dum ? gd[best] : gr[best];
            } else {
                best = -1;
            }
        }
        if (best == -1) break;

        const int p = dum ? sc.part_dummy(best) : sc.part_real(best);
        if (dum) { sc.swap_dummy(best); lock_d[best] = 1; }
        else { sc.swap_real(best); lock_r[best] = 1; }
        --cnt[p];
        ++cnt[1 - p];
        swaps.push_back({dum, best});
        cg += bg;
        moved += std::fabs(bg);
        ++moves_;
        if (trace_) {
            std::string s = "M " + std::to_string(dum ? 1 : 0) + " " + std::to_string(best) + " " + Trace::num(bg) + " " + Trace::num(cg);
            if (rp) s += " " + std::to_string(own_dum ? 1 : 0) + " " + std::to_string(own) + " " + Trace::num(own_gain);
            trace_->line(s);
        }
        if (singleton && max_idx == -1) { max_cg = cg; max_idx = static_cast<int>(swaps.size()) - 1; }
        const double eps = relative_eps_ ? 1e-5 + 1e-12 * moved : 1e-5;
        if (cg > max_cg && std::fabs(max_cg - cg) > eps) { max_cg = cg; max_idx = static_cast<int>(swaps.size()) - 1; }
        if (!rp && fm_patience_ > 0 && static_cast<int>(swaps.size()) - 1 - max_idx >= fm_patience_) break;
    }
    if (rp) max_idx = rp->max_cg;
    else if (fm_skip_flips_ && max_idx == R + D - 1) max_idx = -1;   // every unit moved: the same bipartition
    if (trace_) trace_->line("E " + std::to_string(max_idx));
    ++passes_;

    auto undo = [&](const Move& m) { m.dummy ? sc.swap_dummy(m.index) : sc.swap_real(m.index); };
    if (max_idx == -1) {
        if (static_cast<int>(swaps.size()) != R + D)
            for (int i = static_cast<int>(swaps.size()) - 1; i >= 0; --i) undo(swaps[i]);
        return false;
    }
    for (int i = static_cast<int>(swaps.size()) - 1; i > max_idx; --i) undo(swaps[i]);
    return true;
}

}  // namespace wqfm
