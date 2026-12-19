#ifndef HEIPROMAP_ML_BISECTOR_H
#define HEIPROMAP_ML_BISECTOR_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <deque>
#include <functional>
#include <limits>
#include <memory>
#include <numeric>
#include <queue>
#include <random>
#include <utility>
#include <vector>
#include <omp.h>

#include "../coarsening/gpu_heipa_matching.h"
#include "../datastructures/csr_graph.h"
#include "../datastructures/partition_manager.h"
#include "../definitions.h"
#include "../utility/mapping.h"

namespace HeiProMap {
    /**
     * Port of the initial partitioning of IntegratedMapping / KaHIP ("fastmap" configuration):
     * recursive bisection where every bisection is a multilevel run (perform_recursive_partitioning_internal):
     *   - coarsening with GPA matching (rating w^2 / (c(u) c(v))), stop at 200 vertices or contraction rate < 1.1,
     *     maximum vertex weight 1.5 * work_load / 200
     *   - coarsest graph: bipartition_tries BFS region growing attempts, each followed by 2-way FM
     *     (search limit bipartition_post_fm_limits); the smallest cut wins (ties: smaller overload)
     *   - uncoarsening: 2-way FM (search limit bipartition_post_ml_limits) repeated while it improves, with the
     *     soft/hard rebalancing steps of the quotient graph refinement
     * Imbalance of a bisection as in KaHIP: random in [1%, 2%) for fewer than 64 blocks, 1% otherwise, 3% for k = 2,
     * 0.4% for the upper levels of a hierarchy (multisection).
     */
    class MlBisector {
    private:
        using idx_t = uint32_t;
        static constexpr idx_t NONE = (idx_t) -1;
        static constexpr size_t NOEDGE = (size_t) -1;

        struct LG {
            idx_t n = 0;
            std::vector<size_t> xadj;
            std::vector<idx_t> adj;
            std::vector<s64> ew;
            std::vector<s64> vw;
        };

        struct Params {
            s64 upper = 0;        // upper_bound_partition of the bisection
            s64 tw0 = 0, tw1 = 0; // target weights (initial_bipartitioning)
            s64 grow_target = 0;
            s64 work_load = 0;
            bool ip = false;      // initial_bipartitioning (odd number of blocks)
            bool soft = false;    // softrebalance
            u64 tries = 4;
            double post_ml_limit = 5, post_fm_limit = 25;
        };

        struct FmCfg {
            bool ip, rebalance, soft;
            double limit;
            s64 upper, tw0, tw1;
        };

        std::mt19937_64 &rng;
        Params P;

        // ---------------------------------------------------------------- GPA matching
        struct Path {
            idx_t head, tail;
            size_t length = 0;
            bool active = true;
            bool cycle() const { return head == tail && length > 0; }
        };

        struct PathSet {
            std::vector<Path> paths;
            std::vector<idx_t> vtp, next, prev;
            std::vector<size_t> next_e, prev_e;
            explicit PathSet(const idx_t n) : paths(n), vtp(n), next(n), prev(n), next_e(n, NOEDGE), prev_e(n, NOEDGE) {
                for (idx_t v = 0; v < n; ++v) { paths[v].head = v; paths[v].tail = v; vtp[v] = v; next[v] = v; prev[v] = v; }
            }
            bool endpoint(const idx_t v) const { return next[v] == v || prev[v] == v; }

            template<class F>
            void add_if_applicable(const F &g, const idx_t source, const size_t e) {
                const idx_t target = g.adj[e];
                const idx_t sp = vtp[source], tp = vtp[target];
                Path &s = paths[sp];
                Path &t = paths[tp];
                if (!endpoint(source) || !endpoint(target)) { return; }
                if (s.cycle() || t.cycle()) { return; }
                if (sp != tp) {
                    s.length = s.length + t.length + 1;
                    if (s.head == source && t.head == target) { vtp[t.tail] = sp; s.head = t.tail; }
                    else if (s.head == source && t.tail == target) { vtp[t.head] = sp; s.head = t.head; }
                    else if (s.tail == source && t.head == target) { vtp[t.tail] = sp; s.tail = t.tail; }
                    else if (s.tail == source && t.tail == target) { vtp[t.head] = sp; s.tail = t.head; }
                    if (next[source] == source) { next[source] = target; next_e[source] = e; }
                    else { prev[source] = target; prev_e[source] = e; }
                    if (next[target] == target) { next[target] = source; next_e[target] = e; }
                    else { prev[target] = source; prev_e[target] = e; }
                    t.active = false;
                } else if (s.length % 2 == 1) {
                    s.length += 1;
                    if (next[s.head] == s.head) { next[s.head] = s.tail; next_e[s.head] = e; }
                    else { prev[s.head] = s.tail; prev_e[s.head] = e; }
                    if (next[s.tail] == s.tail) { next[s.tail] = s.head; next_e[s.tail] = e; }
                    else { prev[s.tail] = s.head; prev_e[s.tail] = e; }
                    s.tail = s.head;
                }
            }
        };

        static void unpack_path(const Path &p, const PathSet &ps, std::deque<size_t> &out) {
            const idx_t head = p.head;
            idx_t prev = p.tail;
            idx_t next;
            idx_t current = prev;
            if (prev == head) {
                current = ps.next[prev];
                out.push_back(ps.next_e[prev]);
            }
            while (current != head) {
                if (ps.next[current] == prev) {
                    next = ps.prev[current];
                    out.push_back(ps.prev_e[current]);
                } else {
                    next = ps.next[current];
                    out.push_back(ps.next_e[current]);
                }
                prev = current;
                current = next;
            }
        }

        static double max_weight_matching(const std::vector<double> &rating, const std::deque<size_t> &path,
                                          std::vector<size_t> &matched) {
            const size_t k = path.size();
            if (k == 0) { return 0.0; }
            if (k == 1) { matched.push_back(path[0]); return rating[path[0]]; }
            std::vector<double> r(k, 0.0);
            std::vector<char> decision(k, 0);
            r[0] = rating[path[0]];
            r[1] = rating[path[1]];
            decision[0] = 1;
            if (r[0] < r[1]) { decision[1] = 1; }
            for (size_t i = 2; i < k; ++i) {
                const double cur = rating[path[i]];
                if (cur + r[i - 2] > r[i - 1]) { decision[i] = 1; r[i] = cur + r[i - 2]; }
                else { decision[i] = 0; r[i] = r[i - 1]; }
            }
            const double final_rating = decision[k - 1] ? r[k - 1] : r[k - 2];
            for (long i = (long) k - 1; i >= 0;) {
                if (decision[i]) { matched.push_back(path[i]); i -= 2; } else { i -= 1; }
            }
            return final_rating;
        }

        // views of the two graph types for the matching
        struct LGView {
            const LG &g; idx_t n;
            struct X { const LG *g; size_t operator[](size_t i) const { return g->xadj[i]; } } xadj;
            struct A { const LG *g; idx_t operator[](size_t e) const { return g->adj[e]; } size_t size() const { return g->adj.size(); } } adj;
            struct E { const LG *g; s64 operator[](size_t e) const { return g->ew[e]; } } ew;
            struct W { const LG *g; s64 operator[](size_t u) const { return g->vw[u]; } } vw;
            explicit LGView(const LG &l) : g(l), n(l.n), xadj{&l}, adj{&l}, ew{&l}, vw{&l} {}
        };
        struct CSRView {
            const CSRGraph &g; idx_t n;
            struct X { const CSRGraph *g; size_t operator[](size_t i) const { return g->neighborhoods[i]; } } xadj;
            struct A { const CSRGraph *g; idx_t operator[](size_t e) const { return (idx_t) g->edges_v[e]; } size_t size() const { return (size_t) g->m; } } adj;
            struct E { const CSRGraph *g; s64 operator[](size_t e) const { return (s64) g->edges_w[e]; } } ew;
            struct W { const CSRGraph *g; s64 operator[](size_t u) const { return (s64) g->v_weights[u]; } } vw;
            explicit CSRView(const CSRGraph &c) : g(c), n((idx_t) c.n), xadj{&c}, adj{&c}, ew{&c}, vw{&c} {}
        };

        // GPA matching: returns match[u] (u itself when unmatched)
        template<class F>
        std::vector<idx_t> gpa_match(const F &f, const s64 max_vw) {
            const size_t m = f.adj.size();
            std::vector<idx_t> src(m);
            std::vector<double> rating(m);
            std::vector<size_t> perm(m);
            for (idx_t u = 0; u < f.n; ++u) {
                for (size_t e = f.xadj[u]; e < f.xadj[u + 1]; ++e) {
                    src[e] = u;
                    perm[e] = e;
                    rating[e] = (double) f.ew[e] * (double) f.ew[e] / ((double) f.vw[u] * (double) f.vw[f.adj[e]]);
                }
            }
            std::sort(perm.begin(), perm.end(), [&](const size_t a, const size_t b) { return rating[a] > rating[b]; });

            PathSet ps(f.n);
            for (size_t i = 0; i < m; ++i) {
                const size_t e = perm[i];
                const idx_t source = src[e], target = f.adj[e];
                if (target < source) { continue; }
                if (rating[e] == 0.0) { continue; }
                if (f.vw[source] + f.vw[target] > max_vw) { continue; }
                ps.add_if_applicable(f, source, e);
            }

            std::vector<idx_t> match(f.n);
            std::iota(match.begin(), match.end(), 0);
            auto apply = [&](const std::vector<size_t> &edges) {
                for (const size_t e : edges) { match[src[e]] = f.adj[e]; match[f.adj[e]] = src[e]; }
            };
            for (idx_t n = 0; n < f.n; ++n) {
                const Path &p = ps.paths[ps.vtp[n]];
                if (!p.active || p.tail != n || p.length == 0) { continue; }
                if (p.head == p.tail) {
                    std::deque<size_t> cyc;
                    unpack_path(p, ps, cyc);
                    const size_t first = cyc.front();
                    cyc.pop_front();
                    std::vector<size_t> a, b;
                    const double ra = max_weight_matching(rating, cyc, a);
                    cyc.push_front(first);
                    cyc.pop_back();
                    const double rb = max_weight_matching(rating, cyc, b);
                    if (ra > rb) { apply(a); } else { apply(b); }
                } else {
                    if (p.length == 1) {
                        size_t e;
                        if (ps.next[p.tail] == p.head) { e = ps.next_e[p.tail]; } else { e = ps.prev_e[p.tail]; }
                        match[src[e]] = f.adj[e];
                        match[f.adj[e]] = src[e];
                        continue;
                    }
                    std::deque<size_t> path;
                    unpack_path(p, ps, path);
                    std::vector<size_t> a;
                    max_weight_matching(rating, path, a);
                    apply(a);
                }
            }
            return match;
        }

        // GPA matching + contraction, returns the coarse graph, map[fine] = coarse
        // bisections with at least this many vertices match with the parallel matcher of the coarsening, if threads are free
        static constexpr size_t PAR_MATCH_MIN_N = 8192;

        // parallel matching (GPU-HeiPa matcher with two-hop stages) of f; fills map and returns the coarse size
        static idx_t parallel_match(const LG &f, const s64 max_vw, const u64 threads, const u64 seed, std::vector<idx_t> &map) {
            CSRGraph cs((vertex_t) f.n, (vertex_t) f.adj.size(), 0);
            s64 tw = 0;
            for (idx_t v = 0; v < f.n; ++v) { cs.v_weights[v] = f.vw[v]; tw += f.vw[v]; cs.neighborhoods[v] = f.xadj[v]; }
            cs.g_weight = tw;
            cs.neighborhoods[f.n] = f.adj.size();
            #pragma omp parallel for num_threads(threads) schedule(static)
            for (size_t i = 0; i < f.adj.size(); ++i) { cs.edges_v[i] = f.adj[i]; cs.edges_w[i] = f.ew[i]; }
            PartitionManager pm;
            pm.initialize((vertex_t) f.n, 1, tw);
            HeavyEdgeMatchingConfiguration config;
            config.rating_function = EdgeRatingFunction::EXPANSIONSTARSTAR; // w^2 / (c(u) c(v)), the rating of GPA
            GpuHeiPaMatching matcher;
            Mapping mapping;
            matcher.match(cs, pm, mapping, config, (weight_t) std::max<s64>(max_vw, 1), threads, seed);
            map.assign(f.n, NONE);
            for (idx_t u = 0; u < f.n; ++u) { map[u] = (idx_t) mapping.get(u); }
            return (idx_t) mapping.get_coarse_n();
        }

        // the contraction of coarsen() for many threads: same coarse graph (edges in the order they are first seen)
        static void contract_parallel(const LG &f, const std::vector<idx_t> &map, const std::vector<idx_t> &first,
                                      const std::vector<idx_t> &second, const idx_t nc, const u64 threads, LG &c) {
            std::vector<size_t> over(nc + 1, 0);
            for (idx_t cv = 0; cv < nc; ++cv) {
                size_t d = f.xadj[first[cv] + 1] - f.xadj[first[cv]];
                if (second[cv] != NONE) { d += f.xadj[second[cv] + 1] - f.xadj[second[cv]]; }
                over[cv + 1] = over[cv] + d;
            }
            std::vector<idx_t> tadj(over[nc]);
            std::vector<s64> tew(over[nc]);
            std::vector<size_t> size(nc, 0);
            c.vw.assign(nc, 0);
            #pragma omp parallel num_threads(threads)
            {
                std::vector<size_t> pos(nc, NOEDGE); // a thread visits its coarse vertices in increasing order
                #pragma omp for schedule(dynamic, 256)
                for (idx_t cv = 0; cv < nc; ++cv) {
                    const size_t start = over[cv];
                    size_t w = start;
                    for (const idx_t u : {first[cv], second[cv]}) {
                        if (u == NONE) { continue; }
                        c.vw[cv] += f.vw[u];
                        for (size_t e = f.xadj[u]; e < f.xadj[u + 1]; ++e) {
                            const idx_t cw = map[f.adj[e]];
                            if (cw == cv) { continue; }
                            if (pos[cw] == NOEDGE || pos[cw] < start) {
                                pos[cw] = w;
                                tadj[w] = cw;
                                tew[w] = f.ew[e];
                                ++w;
                            } else {
                                tew[pos[cw]] += f.ew[e];
                            }
                        }
                    }
                    size[cv] = w - start;
                }
            }
            c.xadj.assign(nc + 1, 0);
            for (idx_t cv = 0; cv < nc; ++cv) { c.xadj[cv + 1] = c.xadj[cv] + size[cv]; }
            c.adj.resize(c.xadj[nc]);
            c.ew.resize(c.xadj[nc]);
            #pragma omp parallel for num_threads(threads) schedule(dynamic, 256)
            for (idx_t cv = 0; cv < nc; ++cv) {
                std::copy(tadj.begin() + over[cv], tadj.begin() + over[cv] + size[cv], c.adj.begin() + c.xadj[cv]);
                std::copy(tew.begin() + over[cv], tew.begin() + over[cv] + size[cv], c.ew.begin() + c.xadj[cv]);
            }
        }

        LG coarsen(const LG &f, std::vector<idx_t> &map, const s64 max_vw, const u64 match_threads = 1) {
            idx_t nc = 0;
            if (match_threads > 1 && f.n >= PAR_MATCH_MIN_N) {
                nc = parallel_match(f, max_vw, match_threads, rng(), map);
            } else {
                const std::vector<idx_t> match = gpa_match(LGView(f), max_vw);
                map.assign(f.n, NONE);
                for (idx_t u = 0; u < f.n; ++u) {
                    if (u < match[u]) { map[u] = nc; map[match[u]] = nc; ++nc; }
                    else if (u == match[u]) { map[u] = nc; ++nc; }
                }
            }
            const size_t m = f.adj.size();
            std::vector<idx_t> first(nc, NONE), second(nc, NONE);
            for (idx_t u = 0; u < f.n; ++u) {
                if (first[map[u]] == NONE) { first[map[u]] = u; } else { second[map[u]] = u; }
            }
            LG c;
            c.n = nc;
            if (match_threads > 1 && f.n >= PAR_MATCH_MIN_N) {
                contract_parallel(f, map, first, second, nc, match_threads, c);
                return c;
            }
            c.xadj.assign(nc + 1, 0);
            c.vw.assign(nc, 0);
            c.adj.reserve(m / 2 + 16);
            c.ew.reserve(m / 2 + 16);
            std::vector<size_t> pos(nc, NOEDGE);
            for (idx_t cv = 0; cv < nc; ++cv) {
                const size_t start = c.adj.size();
                for (const idx_t u : {first[cv], second[cv]}) {
                    if (u == NONE) { continue; }
                    c.vw[cv] += f.vw[u];
                    for (size_t e = f.xadj[u]; e < f.xadj[u + 1]; ++e) {
                        const idx_t cw = map[f.adj[e]];
                        if (cw == cv) { continue; }
                        if (pos[cw] == NOEDGE || pos[cw] < start) {
                            pos[cw] = c.adj.size();
                            c.adj.push_back(cw);
                            c.ew.push_back(f.ew[e]);
                        } else {
                            c.ew[pos[cw]] += f.ew[e];
                        }
                    }
                }
                c.xadj[cv + 1] = c.adj.size();
            }
            return c;
        }

        // ---------------------------------------------------------------- 2-way FM (two_way_fm.cpp)
        struct Heap {
            std::priority_queue<std::pair<s64, idx_t>> pq;
            size_t count = 0;
        };

        // one FM run; side[] / w[] / cut are updated; returns true when the cut strictly improved
        bool fm_run(const LG &g, std::vector<char> &side, s64 (&w)[2], s64 &cut, const FmCfg &cfg) {
            const idx_t n = g.n;
            std::vector<s64> gain(n);
            std::vector<s64> ext(n);
            std::vector<char> inq(n, 0), moved(n, 0);
            Heap q[2];
            size_t bnd[2] = {0, 0};
            for (idx_t u = 0; u < n; ++u) {
                s64 in = 0, ex = 0;
                for (size_t e = g.xadj[u]; e < g.xadj[u + 1]; ++e) {
                    if (side[g.adj[e]] == side[u]) { in += g.ew[e]; } else { ex += g.ew[e]; }
                }
                ext[u] = ex;
                gain[u] = ex - in;
                if (ex > 0) { ++bnd[(int) side[u]]; }
            }
            if (bnd[0] == 0 || bnd[1] == 0) { return false; }
            for (idx_t u = 0; u < n; ++u) {
                if (ext[u] > 0) { inq[u] = 1; q[(int) side[u]].pq.push({gain[u], u}); ++q[(int) side[u]].count; }
            }
            auto clean = [&](const int s) {
                while (!q[s].pq.empty()) {
                    const auto t = q[s].pq.top();
                    if (inq[t.second] && gain[t.second] == t.first && side[t.second] == s) { break; }
                    q[s].pq.pop();
                }
            };

            size_t n_nodes = 0;
            for (idx_t u = 0; u < n; ++u) { (void) u; ++n_nodes; }
            const long max_swaps = (long) n_nodes;
            long step_limit = (long) ((cfg.limit / 100.0) * (double) max_swaps);
            step_limit = std::max<long>(step_limit, 15);
            long min_cut_index = -1;

            // accept rule state
            s64 best_cut_rule = cut;
            s64 difference = std::llabs(w[0] - w[1]);
            s64 cur_over0 = std::max<s64>(w[0] - cfg.tw0, 0), cur_over1 = std::max<s64>(w[1] - cfg.tw1, 0);
            bool rebalance = cfg.rebalance;

            s64 best_cut = cut;
            bool changed = false;
            std::vector<idx_t> moves;
            long swaps = 0;
            for (swaps = 0; swaps < max_swaps; ++swaps) {
                if (swaps - min_cut_index > step_limit) { break; }
                clean(0); clean(1);
                const bool e0 = q[0].count == 0, e1 = q[1].count == 0;
                if (e0 && e1) { break; }

                // queue selection
                int from;
                auto diffusion = [&]() { return w[0] > w[1] ? 0 : 1; };
                auto topgain_diffusion = [&]() {
                    if (e0) { return 1; }
                    if (e1) { return 0; }
                    const s64 g0 = q[0].pq.top().first, g1 = q[1].pq.top().first;
                    if (g0 == g1) { return diffusion(); }
                    return g0 > g1 ? 0 : 1;
                };
                if (cfg.soft || cfg.rebalance || cfg.ip) {
                    if (cfg.ip) {
                        const s64 o0 = std::max<s64>(w[0] - cfg.tw0, 0), o1 = std::max<s64>(w[1] - cfg.tw1, 0);
                        if (o0 == 0 && o1 == 0) { from = topgain_diffusion(); } else { from = o0 > o1 ? 0 : 1; }
                    } else {
                        from = diffusion();
                    }
                } else {
                    if (e0) { from = 1; } else if (e1) { from = 0; }
                    else { from = q[0].pq.top().first > q[1].pq.top().first ? 0 : 1; }
                }
                if (q[from].count == 0) { break; }
                const s64 gn = q[from].pq.top().first;
                const idx_t v = q[from].pq.top().second;
                q[from].pq.pop();
                inq[v] = 0;
                --q[from].count;
                const int to = 1 - from;

                // move v
                side[v] = (char) to;
                w[from] -= g.vw[v];
                w[to] += g.vw[v];
                moved[v] = 1;
                // v is now on side `to`; its neighbors' gains change
                for (size_t e = g.xadj[v]; e < g.xadj[v + 1]; ++e) {
                    const idx_t u = g.adj[e];
                    const s64 we = g.ew[e];
                    if (side[u] == to) { gain[u] -= 2 * we; ext[u] -= we; }
                    else { gain[u] += 2 * we; ext[u] += we; }
                    if (inq[u]) {
                        if (ext[u] == 0) { inq[u] = 0; --q[(int) side[u]].count; }
                        else { q[(int) side[u]].pq.push({gain[u], u}); }
                    } else if (ext[u] > 0 && !moved[u]) {
                        inq[u] = 1; ++q[(int) side[u]].count; q[(int) side[u]].pq.push({gain[u], u});
                    }
                }
                // gain / ext of v itself (for the rollback consistency only)
                gain[v] = -gn;
                cut -= gn;

                // acceptance
                bool accept = false;
                if (cfg.ip) {
                    const s64 a0 = std::max<s64>(w[0] - cfg.tw0, 0), a1 = std::max<s64>(w[1] - cfg.tw1, 0);
                    bool better = cut <= best_cut_rule && a0 == 0 && a1 == 0;
                    if (a0 == 0 && a1 == 0) { rebalance = false; }
                    if (rebalance) {
                        if (a0 + a1 < cur_over0 + cur_over1 || (a0 + a1 <= cur_over0 + cur_over1 && cut < best_cut_rule)) {
                            best_cut_rule = cut; cur_over0 = a0; cur_over1 = a1; accept = true;
                        }
                    } else if ((better || (a0 + a1 < cur_over0 + cur_over1 && cut == best_cut_rule)) && w[0] > 0 && w[1] > 0) {
                        best_cut_rule = cut; cur_over0 = a0; cur_over1 = a1; accept = true;
                    }
                } else {
                    const s64 cur_diff = std::llabs(w[0] - w[1]);
                    bool better = cfg.soft ? cut <= best_cut_rule : cut < best_cut_rule;
                    better = better && w[0] < cfg.upper && w[1] < cfg.upper;
                    if ((better || (cur_diff < difference && cut == best_cut_rule)) && w[0] > 0 && w[1] > 0) {
                        best_cut_rule = cut; difference = cur_diff; rebalance = false; accept = true;
                    } else if (rebalance) {
                        if (cur_diff < difference || (cur_diff <= difference && cut < best_cut_rule)) {
                            best_cut_rule = cut; difference = cur_diff; accept = true;
                        }
                    }
                }
                if (accept) {
                    if (cut < best_cut) { changed = true; }
                    best_cut = cut;
                    min_cut_index = swaps;
                }
                moves.push_back(v);
            }
            for (long i = (long) moves.size() - 1; i > min_cut_index; --i) {
                const idx_t v = moves[(size_t) i];
                const int from = side[v], to = 1 - from;
                side[v] = (char) to;
                w[from] -= g.vw[v];
                w[to] += g.vw[v];
            }
            cut = best_cut;
            return changed;
        }

        // quotient_graph_refinement for a bisection (active block scheduler: repeat while something changed)
        void refine(const LG &g, std::vector<char> &side, s64 (&w)[2], s64 &cut) {
            for (int round = 0; round < 50; ++round) {
                bool changed = false;
                FmCfg c{P.ip, false, P.soft, P.post_ml_limit, P.upper, P.tw0, P.tw1};
                changed |= fm_run(g, side, w, cut, c);
                auto only_one_overloaded = [&]() {
                    if (P.ip) {
                        const bool o0 = w[0] > P.tw0, o1 = w[1] > P.tw1;
                        return (o0 || o1) && (w[0] <= P.tw0 || w[1] <= P.tw1);
                    }
                    return (w[0] > P.upper || w[1] > P.upper) && (w[0] <= P.upper || w[1] <= P.upper);
                };
                if (only_one_overloaded()) {
                    FmCfg c2 = c;
                    c2.soft = true; c2.rebalance = false;
                    changed |= fm_run(g, side, w, cut, c2);
                    if (!P.ip) {
                        if ((w[0] > P.upper || w[1] > P.upper) && (w[0] <= P.upper || w[1] <= P.upper)) {
                            FmCfg c3 = c2;
                            c3.soft = true; c3.rebalance = true;
                            changed |= fm_run(g, side, w, cut, c3);
                        }
                    }
                }
                if (!changed) { break; }
            }
        }

        static s64 cut_of(const LG &g, const std::vector<char> &side) {
            s64 c = 0;
            for (idx_t u = 0; u < g.n; ++u) {
                for (size_t e = g.xadj[u]; e < g.xadj[u + 1]; ++e) {
                    if (side[u] != side[g.adj[e]]) { c += g.ew[e]; }
                }
            }
            return c / 2;
        }

        // BFS region growing (grow_regions_bfs): block 0 is grown until its weight reaches grow_target
        void grow_bfs(const LG &g, std::vector<char> &side) {
            const idx_t n = g.n;
            if (n == 0) { return; }
            idx_t start = (idx_t) (rng() % n);
            std::vector<char> touched(n, 0);
            touched[start] = 1;
            s64 cur_w = 0;
            std::fill(side.begin(), side.end(), 1);
            idx_t nodes_left = n - 1;
            std::deque<idx_t> queue;
            queue.push_back(start);
            for (;;) {
                if (nodes_left == 1) { break; }
                if (queue.empty() && nodes_left > 0) {
                    idx_t k = (idx_t) (rng() % nodes_left);
                    idx_t start_node = 0;
                    for (idx_t v = 0; v < n; ++v) {
                        if (touched[v]) { continue; }
                        if (k == 0) {
                            if (g.xadj[v + 1] - g.xadj[v] != 0) { start_node = v; break; }
                            side[v] = 0;
                            --nodes_left;
                            cur_w += g.vw[v];
                            touched[v] = 1;
                            if (cur_w >= P.grow_target) { break; }
                        } else {
                            --k;
                        }
                    }
                    if (cur_w >= P.grow_target) { break; }
                    queue.push_back(start_node);
                    touched[start_node] = 1;
                } else if (queue.empty() && nodes_left == 0) {
                    break;
                }
                const idx_t source = queue.front();
                queue.pop_front();
                side[source] = 0;
                --nodes_left;
                cur_w += g.vw[source];
                if (cur_w >= P.grow_target) { break; }
                for (size_t e = g.xadj[source]; e < g.xadj[source + 1]; ++e) {
                    const idx_t t = g.adj[e];
                    if (!touched[t]) { touched[t] = 1; queue.push_back(t); }
                }
            }
        }

        explicit MlBisector(std::mt19937_64 &r) : rng(r) {}

    public:
        /// GPA matching + contraction of a CSR graph (cluster weight cap max_vw); map[v] = coarse vertex
        static std::unique_ptr<CSRGraph> coarsen_gpa(const CSRGraph &f, const weight_t max_vw, std::vector<vertex_t> &map,
                                                     std::mt19937_64 &rng) {
            MlBisector b(rng);
            const std::vector<idx_t> match = b.gpa_match(CSRView(f), (s64) max_vw);
            const idx_t n = (idx_t) f.n;
            map.assign(n, (vertex_t) -1);
            idx_t nc = 0;
            for (idx_t u = 0; u < n; ++u) {
                if (u < match[u]) { map[u] = nc; map[match[u]] = nc; ++nc; }
                else if (u == match[u]) { map[u] = nc; ++nc; }
            }
            std::vector<idx_t> first(nc, NONE), second(nc, NONE);
            for (idx_t u = 0; u < n; ++u) {
                if (first[map[u]] == NONE) { first[map[u]] = u; } else { second[map[u]] = u; }
            }
            std::vector<size_t> xadj(nc + 1, 0);
            std::vector<idx_t> cadj;
            std::vector<s64> cew;
            std::vector<s64> cvw(nc, 0);
            cadj.reserve((size_t) f.m / 2 + 16);
            cew.reserve((size_t) f.m / 2 + 16);
            std::vector<size_t> pos(nc, NOEDGE);
            for (idx_t cv = 0; cv < nc; ++cv) {
                const size_t start = cadj.size();
                for (const idx_t u : {first[cv], second[cv]}) {
                    if (u == NONE) { continue; }
                    cvw[cv] += (s64) f.v_weights[u];
                    for (size_t e = f.neighborhoods[u]; e < f.neighborhoods[u + 1]; ++e) {
                        const idx_t cw = (idx_t) map[f.edges_v[e]];
                        if (cw == cv) { continue; }
                        if (pos[cw] == NOEDGE || pos[cw] < start) {
                            pos[cw] = cadj.size();
                            cadj.push_back(cw);
                            cew.push_back((s64) f.edges_w[e]);
                        } else {
                            cew[pos[cw]] += (s64) f.edges_w[e];
                        }
                    }
                }
                xadj[cv + 1] = cadj.size();
            }
            auto cg = std::make_unique<CSRGraph>((vertex_t) nc, (vertex_t) cadj.size(), f.g_weight);
            for (idx_t v = 0; v < nc; ++v) { cg->v_weights[v] = cvw[v]; cg->neighborhoods[v] = xadj[v]; }
            cg->neighborhoods[nc] = cadj.size();
            for (size_t i = 0; i < cadj.size(); ++i) { cg->edges_v[i] = cadj[i]; cg->edges_w[i] = cew[i]; }
            return cg;
        }

        /**
         * Bisects verts[0, cnt): side 0 (returned count) is moved to the front. loc must be -1 everywhere on entry
         * and is -1 again on exit.
         */
        static size_t bisect(const CSRGraph &g, vertex_t *verts, const size_t cnt, std::vector<int> &loc,
                             const s64 upper, const s64 tw0, const s64 tw1, const s64 grow_target, const s64 work_load,
                             const bool ip, const bool soft, const double post_ml, const double post_fm,
                             const u64 tries, std::mt19937_64 &rng,
                             const std::function<bool(const CSRGraph &, s64, s64, std::vector<char> &)> *init_fn = nullptr,
                             const u64 match_threads = 1) {
            MlBisector b(rng);
            b.P.upper = upper; b.P.tw0 = tw0; b.P.tw1 = tw1; b.P.grow_target = grow_target; b.P.work_load = work_load;
            b.P.ip = ip; b.P.soft = soft; b.P.tries = tries; b.P.post_ml_limit = post_ml; b.P.post_fm_limit = post_fm;
            for (size_t i = 0; i < cnt; ++i) { loc[verts[i]] = (int) i; }

            std::vector<LG> levels;
            levels.emplace_back();
            {
                LG &l = levels.back();
                l.n = (idx_t) cnt;
                l.xadj.assign(cnt + 1, 0);
                l.vw.resize(cnt);
                if (match_threads > 1 && cnt >= PAR_MATCH_MIN_N) {
                    #pragma omp parallel for num_threads(match_threads) schedule(static)
                    for (size_t i = 0; i < cnt; ++i) {
                        const vertex_t u = verts[i];
                        size_t d = 0;
                        for (size_t e = g.neighborhoods[u]; e < g.neighborhoods[u + 1]; ++e) {
                            const int j = loc[g.edges_v[e]];
                            d += (j >= 0 && (size_t) j != i);
                        }
                        l.vw[i] = g.v_weight(u);
                        l.xadj[i + 1] = d;
                    }
                    for (size_t i = 0; i < cnt; ++i) { l.xadj[i + 1] += l.xadj[i]; }
                    l.adj.resize(l.xadj[cnt]);
                    l.ew.resize(l.xadj[cnt]);
                    #pragma omp parallel for num_threads(match_threads) schedule(static)
                    for (size_t i = 0; i < cnt; ++i) {
                        const vertex_t u = verts[i];
                        size_t w = l.xadj[i];
                        for (size_t e = g.neighborhoods[u]; e < g.neighborhoods[u + 1]; ++e) {
                            const int j = loc[g.edges_v[e]];
                            if (j >= 0 && (size_t) j != i) { l.adj[w] = (idx_t) j; l.ew[w] = g.edge_w(e); ++w; }
                        }
                    }
                } else
                for (size_t i = 0; i < cnt; ++i) {
                    const vertex_t u = verts[i];
                    l.vw[i] = g.v_weight(u);
                    for (size_t e = g.neighborhoods[u]; e < g.neighborhoods[u + 1]; ++e) {
                        const int j = loc[g.edges_v[e]];
                        if (j >= 0 && (size_t) j != i) { l.adj.push_back((idx_t) j); l.ew.push_back(g.edge_w(e)); }
                    }
                    l.xadj[i + 1] = l.adj.size();
                }
            }
            for (size_t i = 0; i < cnt; ++i) { loc[verts[i]] = -1; }

            // coarsening (multiple_k stop rule with factor 100 and k = 2; do-while: at least one level)
            const idx_t num_stop = 200;
            const s64 max_vw = (s64) (1.5 * (double) work_load / (2.0 * 100.0));
            std::vector<std::vector<idx_t>> maps;
            bool again = true;
            while (again) {
                std::vector<idx_t> map;
                LG c = b.coarsen(levels.back(), map, max_vw, match_threads);
                const double rate = (double) levels.back().n / (double) c.n;
                again = rate >= 1.1 && c.n >= num_stop;
                maps.push_back(std::move(map));
                levels.push_back(std::move(c));
            }

            // initial partitioning of the coarsest graph
            const LG &cg = levels.back();
            std::vector<char> best_side(cg.n, 0), cur(cg.n);
            s64 best_cut = std::numeric_limits<s64>::max(), best_load = std::numeric_limits<s64>::max();
            bool init_done = false;
            if (init_fn != nullptr) {
                // initial bisection of the coarsest graph by the caller (e.g. max-flow bisection) instead of BFS growing
                CSRGraph cs((vertex_t) cg.n, (vertex_t) cg.adj.size(), 0);
                s64 tw = 0;
                for (idx_t v = 0; v < cg.n; ++v) {
                    cs.v_weights[v] = cg.vw[v];
                    tw += cg.vw[v];
                    cs.neighborhoods[v] = cg.xadj[v];
                }
                cs.g_weight = tw;
                cs.neighborhoods[cg.n] = cg.adj.size();
                for (size_t i = 0; i < cg.adj.size(); ++i) { cs.edges_v[i] = cg.adj[i]; cs.edges_w[i] = cg.ew[i]; }
                init_done = (*init_fn)(cs, tw0, tw1, best_side);
            }
            for (u64 t = 0; !init_done && t < std::max<u64>(1, tries); ++t) {
                b.grow_bfs(cg, cur);
                s64 w[2] = {0, 0};
                for (idx_t u = 0; u < cg.n; ++u) { w[(int) cur[u]] += cg.vw[u]; }
                s64 cut = cut_of(cg, cur);
                // post_fm: initial_bipartitioning, rebalance and softrebalance, upper bound practically infinite
                for (int round = 0; round < 50; ++round) {
                    FmCfg c{true, true, true, b.P.post_fm_limit, 100000000, tw0, tw1};
                    if (!b.fm_run(cg, cur, w, cut, c)) { break; }
                }
                const s64 load = std::max<s64>(w[0] - tw0, 0) + std::max<s64>(w[1] - tw1, 0);
                // balanced tries beat unbalanced ones, among balanced ones the smallest cut wins; if none is balanced the
                // smallest overload wins (ties: smaller cut)
                const bool balanced = load == 0, best_balanced = best_load == 0;
                const bool better = balanced != best_balanced ? balanced
                                  : balanced                  ? cut < best_cut
                                                              : (load < best_load || (load == best_load && cut < best_cut));
                if (better) {
                    best_cut = cut; best_load = load; best_side = cur;
                }
            }

            // uncoarsening with refinement on every level (including the coarsest)
            std::vector<char> side = std::move(best_side);
            {
                s64 w[2] = {0, 0};
                for (idx_t u = 0; u < cg.n; ++u) { w[(int) side[u]] += cg.vw[u]; }
                s64 cut = cut_of(cg, side);
                b.refine(cg, side, w, cut);
            }
            for (size_t lv = levels.size() - 1; lv > 0; --lv) {
                const LG &f = levels[lv - 1];
                std::vector<char> fs(f.n);
                for (idx_t u = 0; u < f.n; ++u) { fs[u] = side[maps[lv - 1][u]]; }
                side.swap(fs);
                s64 w[2] = {0, 0};
                for (idx_t u = 0; u < f.n; ++u) { w[(int) side[u]] += f.vw[u]; }
                s64 cut = cut_of(f, side);
                b.refine(f, side, w, cut);
                levels.pop_back();
            }

            std::vector<vertex_t> first, rest;
            for (size_t i = 0; i < cnt; ++i) { (side[i] == 0 ? first : rest).push_back(verts[i]); }
            size_t pos = 0;
            for (const vertex_t u : first) { verts[pos++] = u; }
            for (const vertex_t u : rest) { verts[pos++] = u; }
            return first.size();
        }
    };
} // namespace HeiProMap

#endif // HEIPROMAP_ML_BISECTOR_H
