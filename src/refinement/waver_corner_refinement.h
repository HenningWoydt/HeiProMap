// Corner refinement (Waver). Run once on the finished mapping of the input graph. Single vertices move, or swap with
// an adjacent vertex of a full PE, between neighboring PEs when that lowers sum(engine load^power) over the PEs (the
// busiest count most). The load of a PE is the engine cost model: a cost per message (neighbor PE), per cut edge and per
// internal edge. The number of neighbors enters smoothly, as sum over neighbors of 1 - exp(-w / tau) for a cut weight w,
// so every vertex moved out of a small contact lowers the objective a little and a corner contact of a few edges, which
// costs a whole message on two engines, shrinks until it is gone. Unit of work: single vertices (all weights 1, PE limit
// lmax). Options: --corner-rounds, --corner-power, --corner-tau, --corner-top, --corner-swaps.

#ifndef HEIPROMAP_WAVER_CORNER_REFINEMENT_H
#define HEIPROMAP_WAVER_CORNER_REFINEMENT_H

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>
#include <omp.h>

#include "../definitions.h"
#include "../datastructures/csr_graph.h"

namespace HeiProMap {

    struct WaverCornerRefinementConfiguration {
        bool enabled = false;
        u64 max_rounds = 10;
        f64 round_gain = 1e-3;  // stop when a round lowers the objective by less than this share
        f64 power = 6.0;        // the engine loads are compared as sum(load^power): the busiest PEs count most
        f64 tau = 2.0;          // a contact of w cut edges costs a message 1 - exp(-w / tau): small contacts shrink first
        f64 message = 655.0;    // engine cost of a message (send + receive)
        f64 cut_edge = 20.4;    // engine cost of a cut edge (a value sent and received)
        f64 internal_edge = 9.0; // engine cost of an edge inside a PE (two local matrix entries)
        f64 min_gain = 1e-9;    // relative improvement of the objective a move needs
        f64 top_fraction = 1.0; // the share of PEs, busiest first, whose vertices are tried in a round
        const std::vector<f64> *weights = nullptr; // per PE: weight of its load in the objective (null: 1 for all), e.g. how
                                                  // often the PE is on the critical chain of a schedule
        u64 swap_tries = 4;     // neighbors in the target block a vertex may be swapped with if the block is full
        f64 swap_top = 1.0;     // a swap into a full block is only tried for the share of (vertex, block) pairs whose single
                                // move raises the objective least (1: all); the cutoff is sampled at the start of a round
        f64 gain_cutoff_fraction = 0.0;  // 0.0: replay 100% of speculative moves for best makespan/hop_vol
        u64 threads = 1;
        bool verbose = false;
    };

    // A move of corner refinement: vertex u from PE from_pe to PE to_pe (or, if is_swap, exchanged with vertex v of
    // to_pe), and its objective delta (< 0 is an improvement).
    struct WaverCornerCandidate {
        bool is_swap = false;
        vertex_t u = 0;
        partition_t from_pe = 0;
        partition_t to_pe = 0;
        vertex_t v = 0; // swap vertex if is_swap == true
        f64 delta = 0.0; // objective delta (< 0 is improvement)
    };

    // The thread-local scratch of corner refinement: per-block counters and lists for evaluating and applying a move,
    // the target PEs of a vertex, and the moves found.
    struct WaverCornerScratch {
        std::vector<partition_t> blocks;
        std::vector<s64> counts;
        std::vector<s64> wa, wc;
        std::vector<f64> dmsg;
        std::vector<u32> touched;
        std::vector<partition_t> targets;
        std::vector<WaverCornerCandidate> candidates;
    };

    // Orders the moves by smaller delta (larger gain) first; ties broken by the vertex (one candidate per vertex), since
    // the order of the candidates depends on the thread schedule of phase 1.
    struct WaverCornerCandidateOrder {
        bool operator()(const WaverCornerCandidate &x, const WaverCornerCandidate &y) const {
            if (x.delta != y.delta) { return x.delta < y.delta; }
            if (x.u != y.u) { return x.u < y.u; }
            return x.to_pe < y.to_pe;
        }
    };

    // Orders PEs by higher load first.
    struct WaverCornerLoadOrder {
        const std::vector<f64> &load;
        bool operator()(const u32 a, const u32 b) const { return load[a] > load[b]; }
    };

    // Corner refinement: single vertices move between neighboring PEs so that the busiest engines get less work. The
    // work of a PE is the engine cost model: a cost per message (neighbor PE), per cut edge and per internal edge. The
    // number of neighbors enters smoothly, as sum over neighbors of 1 - exp(-w / tau) with w the cut weight to that
    // neighbor, so that every vertex moved out of a small contact lowers the objective a little; a contact of a few
    // edges at a corner, which costs a whole message, shrinks until it is gone. The objective is the sum of the loads
    // to a power. A move into a PE without room is a swap with a vertex of that PE that is adjacent to it. Works on the
    // finest graph (one vertex per row), where all vertex weights are 1 and the PE limits are known.
    class WaverCornerRefinement {
    public:
        // part: the PE of every vertex (changed in place). lmax: weight limit of a PE.
        static u64 refine(const CSRGraph &g, std::vector<partition_t> &part, const u32 K, const weight_t lmax,
                          const WaverCornerRefinementConfiguration &cfg) {
            const int n_threads = std::max(1, static_cast<int>(cfg.threads));
            return refine_parallel(g, part, K, lmax, cfg, n_threads);
        }

    private:
        static u64 refine_parallel(const CSRGraph &g, std::vector<partition_t> &part, const u32 K, const weight_t lmax,
                                   const WaverCornerRefinementConfiguration &cfg, const int n_threads) {
            std::vector<weight_t> bw(K, 0);
            std::vector<f64> internal(K, 0.0), cutw(K, 0.0), msgsum(K, 0.0), load(K, 0.0);
            std::vector<std::vector<u32>> adj(K);
            std::vector<std::vector<s64>> adjw(K);
            std::vector<f64> smooth_table(4096);
            for (size_t w = 1; w < smooth_table.size(); ++w) {
                smooth_table[w] = 1.0 - std::exp(-static_cast<f64>(w) / cfg.tau);
            }
            const auto smooth_fn = [&](const s64 w) -> f64 {
                if (w <= 0) return 0.0;
                if (w < static_cast<s64>(smooth_table.size())) return smooth_table[static_cast<size_t>(w)];
                return 1.0 - std::exp(-static_cast<f64>(w) / cfg.tau);
            };
            const auto powl_fn = [&](const f64 x) -> f64 {
                if (cfg.power == 6.0) {
                    const f64 x2 = x * x;
                    return x2 * x2 * x2;
                }
                if (cfg.power == 4.0) {
                    const f64 x2 = x * x;
                    return x2 * x2;
                }
                return std::pow(x, cfg.power);
            };
            const auto compute_load_fn = [&](const u32 p) -> f64 {
                return cfg.message * msgsum[p] + cfg.cut_edge * cutw[p] + cfg.internal_edge * internal[p];
            };
            const auto omega_fn = [&](const u32 p) -> f64 {
                return cfg.weights ? (*cfg.weights)[p] : 1.0;
            };

            AlignedArray<size_t> member_offsets;
            member_offsets.initialize(K + 1);
            AlignedArray<vertex_t> member_verts;
            member_verts.initialize(g.n);

            auto build_member_csr = [&]() {
                std::vector<std::vector<u32>> thread_counts(n_threads, std::vector<u32>(K, 0));
                #pragma omp parallel num_threads(n_threads)
                {
                    const int tid = omp_get_thread_num();
                    auto &lc = thread_counts[tid];
                    #pragma omp for schedule(static)
                    for (vertex_t u = 0; u < g.n; ++u) {
                        lc[part[u]]++;
                    }
                }
                size_t prefix = 0;
                for (u32 p = 0; p < K; ++p) {
                    member_offsets[p] = prefix;
                    u32 tot = 0;
                    for (int t = 0; t < n_threads; ++t) {
                        const u32 c = thread_counts[t][p];
                        thread_counts[t][p] = static_cast<u32>(prefix + tot);
                        tot += c;
                    }
                    prefix += tot;
                }
                member_offsets[K] = prefix;

                #pragma omp parallel num_threads(n_threads)
                {
                    const int tid = omp_get_thread_num();
                    auto &offsets = thread_counts[tid];
                    #pragma omp for schedule(static)
                    for (vertex_t u = 0; u < g.n; ++u) {
                        const partition_t p = part[u];
                        member_verts[offsets[p]++] = u;
                    }
                }
            };

            // Build CSR of vertices per block first, then compute all block stats + adj/adjw in parallel
            // (eliminates 9 std::unordered_map<u64, s64>s and serial merging).
            build_member_csr();

            std::vector<WaverCornerScratch> t_scratch(n_threads);
            for (int t = 0; t < n_threads; ++t) {
                t_scratch[t].counts.assign(K, 0);
                t_scratch[t].wa.assign(K, 0);
                t_scratch[t].wc.assign(K, 0);
                t_scratch[t].dmsg.assign(K, 0.0);
            }

            // The term of every block is summed up in block order afterwards: a reduction would add the partial sums in
            // the order the threads finish, and the objective sets the thresholds of the moves.
            std::vector<f64> block_objective(K, 0.0);
            #pragma omp parallel for schedule(dynamic, 64) num_threads(n_threads)
            for (u32 a = 0; a < K; ++a) {
                const int tid = omp_get_thread_num();
                auto &sc = t_scratch[tid];
                sc.blocks.clear();
                weight_t loc_bw = 0;
                f64 loc_int = 0.0, loc_cut = 0.0;
                const size_t beg = member_offsets[a], end = member_offsets[a + 1];
                for (size_t mi = beg; mi < end; ++mi) {
                    const vertex_t u = member_verts[mi];
                    loc_bw += g.v_weight(u);
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const partition_t b = part[g.edges_v[j]];
                        const s64 ew = static_cast<s64>(g.edge_w(j));
                        if (b == a) {
                            loc_int += 0.5 * static_cast<f64>(ew);
                        } else {
                            loc_cut += static_cast<f64>(ew);
                            if (sc.counts[b] == 0) { sc.blocks.push_back(b); }
                            sc.counts[b] += ew;
                        }
                    }
                }
                bw[a] = loc_bw;
                internal[a] = loc_int;
                cutw[a] = loc_cut;
                adj[a].reserve(sc.blocks.size());
                adjw[a].reserve(sc.blocks.size());
                f64 loc_msg = 0.0;
                for (const partition_t b : sc.blocks) {
                    const s64 w = sc.counts[b];
                    sc.counts[b] = 0;
                    adj[a].push_back(static_cast<u32>(b));
                    adjw[a].push_back(w);
                    loc_msg += smooth_fn(w);
                }
                msgsum[a] = loc_msg;
                load[a] = compute_load_fn(a);
                block_objective[a] = omega_fn(a) * powl_fn(load[a]);
            }
            f64 current_objective = 0.0;
            for (u32 a = 0; a < K; ++a) { current_objective += block_objective[a]; }

            const auto change_pair = [&](const u32 a, const u32 b, const s64 delta, std::vector<u32> &touched) {
                const auto ia = std::find(adj[a].begin(), adj[a].end(), b) - adj[a].begin();
                s64 old_w = 0;
                if (ia < static_cast<std::ptrdiff_t>(adj[a].size())) {
                    old_w = adjw[a][ia];
                }
                const s64 new_w = old_w + delta;
                const f64 diff = smooth_fn(new_w) - smooth_fn(old_w);
                if (old_w <= 0 && new_w > 0) {
                    adj[a].push_back(b);
                    adjw[a].push_back(new_w);
                    adj[b].push_back(a);
                    adjw[b].push_back(new_w);
                } else {
                    const auto ib = std::find(adj[b].begin(), adj[b].end(), a) - adj[b].begin();
                    if (new_w <= 0) {
                        adj[a][ia] = adj[a].back(); adj[a].pop_back();
                        adjw[a][ia] = adjw[a].back(); adjw[a].pop_back();
                        if (ib < static_cast<std::ptrdiff_t>(adj[b].size())) {
                            adj[b][ib] = adj[b].back(); adj[b].pop_back();
                            adjw[b][ib] = adjw[b].back(); adjw[b].pop_back();
                        }
                    } else {
                        adjw[a][ia] = new_w;
                        if (ib < static_cast<std::ptrdiff_t>(adj[b].size())) {
                            adjw[b][ib] = new_w;
                        }
                    }
                }
                msgsum[a] += diff;
                msgsum[b] += diff;
                touched.push_back(a);
                touched.push_back(b);
            };

            const auto eval_move_fn = [&](const vertex_t u, const partition_t a, const partition_t c, WaverCornerScratch &sc) -> f64 {
                sc.blocks.clear();
                f64 deg = 0.0;
                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                    const partition_t d = part[g.edges_v[j]];
                    if (sc.counts[d] == 0) { sc.blocks.push_back(d); }
                    sc.counts[d] += static_cast<s64>(g.edge_w(j));
                    deg += static_cast<f64>(g.edge_w(j));
                }
                const f64 to_a = static_cast<f64>(sc.counts[a]), to_c = static_cast<f64>(sc.counts[c]);
                for (size_t i = 0; i < adj[a].size(); ++i) { sc.wa[adj[a][i]] = adjw[a][i]; }
                for (size_t i = 0; i < adj[c].size(); ++i) { sc.wc[adj[c][i]] = adjw[c][i]; }
                f64 dmsg_a = 0.0, dmsg_c = 0.0;
                for (const partition_t d: sc.blocks) {
                    if (d == a || d == c) { continue; }
                    const f64 da = smooth_fn(sc.wa[d] - sc.counts[d]) - smooth_fn(sc.wa[d]);
                    const f64 dc = smooth_fn(sc.wc[d] + sc.counts[d]) - smooth_fn(sc.wc[d]);
                    dmsg_a += da;
                    dmsg_c += dc;
                    sc.dmsg[d] = da + dc;
                }
                const s64 net_ac = sc.counts[a] - sc.counts[c];
                if (net_ac != 0) {
                    const f64 dac = smooth_fn(sc.wa[c] + net_ac) - smooth_fn(sc.wa[c]);
                    dmsg_a += dac;
                    dmsg_c += dac;
                }
                f64 delta = 0.0;
                for (const partition_t d: sc.blocks) {
                    if (d == a || d == c) { continue; }
                    const f64 nl = cfg.message * (msgsum[d] + sc.dmsg[d]) + cfg.cut_edge * cutw[d] + cfg.internal_edge * internal[d];
                    delta += omega_fn(d) * (powl_fn(nl) - powl_fn(load[d]));
                    sc.dmsg[d] = 0.0;
                }
                const f64 la = cfg.message * (msgsum[a] + dmsg_a) + cfg.cut_edge * (cutw[a] - (deg - to_a) + to_a)
                               + cfg.internal_edge * (internal[a] - to_a);
                const f64 lc = cfg.message * (msgsum[c] + dmsg_c) + cfg.cut_edge * (cutw[c] + (deg - to_c) - to_c)
                               + cfg.internal_edge * (internal[c] + to_c);
                delta += omega_fn(a) * (powl_fn(la) - powl_fn(load[a])) + omega_fn(c) * (powl_fn(lc) - powl_fn(load[c]));
                for (size_t i = 0; i < adj[a].size(); ++i) { sc.wa[adj[a][i]] = 0; }
                for (size_t i = 0; i < adj[c].size(); ++i) { sc.wc[adj[c][i]] = 0; }
                for (const partition_t d: sc.blocks) { sc.counts[d] = 0; }
                return delta;
            };

            const auto do_move = [&](const vertex_t u, const partition_t a, const partition_t c, WaverCornerScratch &sc) -> f64 {
                sc.blocks.clear();
                f64 deg = 0.0;
                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                    const partition_t d = part[g.edges_v[j]];
                    if (sc.counts[d] == 0) { sc.blocks.push_back(d); }
                    sc.counts[d] += static_cast<s64>(g.edge_w(j));
                    deg += static_cast<f64>(g.edge_w(j));
                }
                const f64 to_a = static_cast<f64>(sc.counts[a]), to_c = static_cast<f64>(sc.counts[c]);
                sc.touched.clear();
                for (const partition_t d: sc.blocks) {
                    if (d != a) { change_pair(a, d, -sc.counts[d], sc.touched); }
                    if (d != c) { change_pair(c, d, sc.counts[d], sc.touched); }
                }
                cutw[a] += -(deg - to_a) + to_a;
                cutw[c] += (deg - to_c) - to_c;
                internal[a] -= to_a;
                internal[c] += to_c;
                sc.touched.push_back(a);
                sc.touched.push_back(c);
                for (const partition_t d: sc.blocks) { sc.counts[d] = 0; }
                bw[a] -= g.v_weight(u);
                bw[c] += g.v_weight(u);
                part[u] = c;
                std::sort(sc.touched.begin(), sc.touched.end());
                sc.touched.erase(std::unique(sc.touched.begin(), sc.touched.end()), sc.touched.end());
                f64 delta_obj = 0.0;
                for (const u32 p: sc.touched) {
                    const f64 old_load = load[p];
                    load[p] = compute_load_fn(p);
                    delta_obj += omega_fn(p) * (powl_fn(load[p]) - powl_fn(old_load));
                }
                return delta_obj;
            };

            u64 total_moves = 0;
            for (u64 round = 0; round < cfg.max_rounds; ++round) {
                const f64 before_round = current_objective;
                if (round > 0) { build_member_csr(); }

                const u32 limit = std::max<u32>(1, static_cast<u32>(std::ceil(cfg.top_fraction * static_cast<f64>(K))));
                std::vector<bool> pe_active(K, true);
                if (limit < K) {
                    std::vector<u32> order(K);
                    for (u32 p = 0; p < K; ++p) order[p] = p;
                    std::nth_element(order.begin(), order.begin() + limit, order.end(),
                                     WaverCornerLoadOrder{load});
                    std::fill(pe_active.begin(), pe_active.end(), false);
                    for (u32 i = 0; i < limit; ++i) pe_active[order[i]] = true;
                }

                // Phase 1: Parallel candidate collection across all active PEs (0 coloring barriers)
                #pragma omp parallel for schedule(dynamic, 16) num_threads(n_threads)
                for (u32 a = 0; a < K; ++a) {
                    if (!pe_active[a]) continue;
                    const int tid = omp_get_thread_num();
                    WaverCornerScratch &sc = t_scratch[tid];
                    const size_t start_idx = member_offsets[a];
                    const size_t end_idx = member_offsets[a + 1];
                    for (size_t mi = start_idx; mi < end_idx; ++mi) {
                        const vertex_t u = member_verts[mi];
                        if (part[u] != a) continue;
                        sc.targets.clear();
                        for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                            const partition_t d = part[g.edges_v[j]];
                            if (d != a && std::find(sc.targets.begin(), sc.targets.end(), d) == sc.targets.end()) {
                                sc.targets.push_back(d);
                            }
                        }
                        for (const partition_t c: sc.targets) {
                            const weight_t uw = g.v_weight(u);
                            if (bw[c] + uw <= lmax && bw[a] - uw > 0) {
                                const f64 delta = eval_move_fn(u, a, c, sc);
                                if (delta < -cfg.min_gain * before_round) {
                                    sc.candidates.push_back(WaverCornerCandidate{false, u, a, c, 0, delta});
                                    break;
                                }
                                continue;
                            }
                        }
                    }
                }

                // Phase 2: Serial merge, sort descending by gain (most negative delta first), and commit
                std::vector<WaverCornerCandidate> all_candidates;
                size_t total_cands = 0;
                for (int t = 0; t < n_threads; ++t) total_cands += t_scratch[t].candidates.size();
                all_candidates.reserve(total_cands);
                for (int t = 0; t < n_threads; ++t) {
                    all_candidates.insert(all_candidates.end(),
                                          t_scratch[t].candidates.begin(),
                                          t_scratch[t].candidates.end());
                    t_scratch[t].candidates.clear();
                }

                u64 round_moves = 0;
                f64 round_delta = 0.0;

                if (!all_candidates.empty()) {
                    std::sort(all_candidates.begin(), all_candidates.end(), WaverCornerCandidateOrder());

                    f64 total_theoretical_gain = 0.0;
                    for (const auto &cand : all_candidates) {
                        total_theoretical_gain += -cand.delta;
                    }
                    const f64 cutoff_gain = cfg.gain_cutoff_fraction * total_theoretical_gain;
                    f64 remaining_theoretical_gain = total_theoretical_gain;

                    WaverCornerScratch &sc_commit = t_scratch[0];
                    for (const auto &cand : all_candidates) {
                        if (cfg.gain_cutoff_fraction > 0.0 && remaining_theoretical_gain < cutoff_gain) {
                            break;
                        }
                        remaining_theoretical_gain -= -cand.delta;

                        if (cand.is_swap) {
                            // Check validity for swap: u in from_pe, v in to_pe
                            if (part[cand.u] != cand.from_pe || part[cand.v] != cand.to_pe) {
                                continue;
                            }
                            const weight_t uw = g.v_weight(cand.u);
                            const weight_t vw = g.v_weight(cand.v);
                            if (bw[cand.from_pe] - uw + vw > lmax || bw[cand.to_pe] - vw + uw > lmax ||
                                bw[cand.from_pe] - uw + vw <= 0 || bw[cand.to_pe] - vw + uw <= 0) {
                                continue;
                            }
                            // Execute swap
                            const f64 d1 = do_move(cand.u, cand.from_pe, cand.to_pe, sc_commit);
                            const f64 d2 = do_move(cand.v, cand.to_pe, cand.from_pe, sc_commit);
                            round_delta += d1 + d2;
                            ++round_moves;
                        } else {
                            // Single vertex move
                            if (part[cand.u] != cand.from_pe) continue;
                            const weight_t uw = g.v_weight(cand.u);
                            if (bw[cand.to_pe] + uw > lmax || bw[cand.from_pe] - uw <= 0) continue;
                            // Check that move is still beneficial
                            const f64 actual_delta = eval_move_fn(cand.u, cand.from_pe, cand.to_pe, sc_commit);
                            if (actual_delta < -cfg.min_gain * before_round) {
                                round_delta += do_move(cand.u, cand.from_pe, cand.to_pe, sc_commit);
                                ++round_moves;
                            }
                        }
                    }
                }
                current_objective += round_delta;
                total_moves += round_moves;
                if (cfg.verbose) {
                    const f64 max_l = *std::max_element(load.begin(), load.end());
                    std::cout << "[corner] round " << round << ": " << round_moves << " moves, objective "
                              << before_round << " -> " << current_objective << ", max load " << max_l << std::endl;
                }
                if (round_moves == 0 || current_objective > before_round * (1.0 - cfg.round_gain)) {
                    break;
                }
            }
            return total_moves;
        }
    };

}

#endif // HEIPROMAP_WAVER_CORNER_REFINEMENT_H
