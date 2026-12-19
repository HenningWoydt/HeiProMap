// Busy-PE refinement (Waver). The makespan follows the busiest PE engine, not the total message cost, so this refiner
// works on the blocks (PEs) with the highest engine load. For such a block it takes the sender groups that are cheapest to get
// rid of (the vertices that send to one neighbor), and moves one to the receiver or a neighbor of the receiver that has room,
// if the loads of all blocks the move touches go down, compared as sum(load^power) so that the busiest block counts most.
// The load is either the cost of the messages, or (--busy-exact) the engine cost model of the scheduler (WaverRegionLoad:
// per message, value and local entry). Options: --busy-wide (the group may also go to any block it has edges to),
// --busy-chain (a full block may take the group if it gives one back).
// Unit of work: whole sender groups; vertices move, the PE grid is not touched. Runs on every level.

#ifndef HEIPROMAP_WAVER_BUSY_REFINEMENT_H
#define HEIPROMAP_WAVER_BUSY_REFINEMENT_H

#include <algorithm>
#include <cmath>
#include <iostream>
#include <vector>
#include <omp.h>

#include "../distance_oracles/grid_distance_oracle.h"
#include "waver_group_moves.h"
#include "waver_region_load.h"

namespace HeiProMap {
    // Hyperparameters of the busy-PE refinement.
    class WaverBusyRefinementConfiguration {
    public:
        explicit WaverBusyRefinementConfiguration(std::string t_name) : name(std::move(t_name)) {}

        std::string name;
        bool enabled = false;
        u64 max_rounds = 5;     // rounds; stops earlier once a round commits no move
        f64 top_fraction = 0.1; // the share of blocks, busiest first, that is worked on in a round
        f64 power = 4.0;        // the loads of the blocks touched by a move are compared as sum(load^power)
        f64 min_gain = 1e-6;    // relative improvement of that sum a move needs
        f64 alpha = 0.0;        // load per message; 0: the alpha_end of the cost model
        f64 beta = 0.0;         // load per unit of volume; 0: the beta_end of the cost model
        u64 max_tries = 8;      // sender groups tried per busy block and round
        u64 patience = 0;       // stop after this many rounds in a row that do not lower the max load (0: only when no move is kept)
        bool exact = false;     // the load of a block is the engine cost model (WaverRegionLoad with `costs`), not only its messages
        WaverRegionLoad::Weights costs; // the engine cost model of the exact load
        bool chain = false;     // a group may also go to a block without room if that block gives a group back (exact load only)
        bool wide = false;      // a group may also go to any block it has edges to, not only to the receiver and its neighbors
        bool verbose = false;
    };

    // The move a thread found for the busy block a in a wave of the parallel busy refinement: its sender group
    // (weight) goes to best_c (NO_ID: none found); affected are the blocks whose load it changes, tried the moves
    // evaluated for a.
    struct WaverBusySpecMove {
        partition_t a = NO_ID;
        partition_t best_c = NO_ID;
        weight_t weight = 0;
        u64 tried = 0;
        std::vector<vertex_t> group;
        std::vector<partition_t> affected;
    };

    // The thread-local scratch of the parallel busy refinement.
    struct WaverBusyScratch {
        std::vector<std::pair<weight_t, partition_t> > cand;   // the cheapest messages of the block: (weight, receiver)
        std::vector<std::vector<vertex_t> > cand_groups;      // the sender group towards each of them
        std::vector<std::pair<partition_t, weight_t> > ext;   // the external edge weights of a group, by block
        std::vector<std::pair<vertex_t, uint32_t> > ext_nb;   // the outside neighbors of a group with edge counts
        std::vector<vertex_t> ext_nb_raw;
        std::vector<partition_t> targets;
        std::vector<std::pair<partition_t, f64> > deltas;     // the load changes of a move, by block
        std::vector<partition_t> new_blks;
    };

    // The values of a sender group that relieve() precomputes once for evaluating all its targets.
    struct WaverBusyRelieveEval {
        bool readonly_exact = false;                        // exact load without region tracking: eval_exact_readonly
        std::vector<vertex_t> sorted_group;
        std::vector<std::pair<vertex_t, uint32_t> > ext_nb; // the outside neighbors of the group with edge counts
        int64_t e_in_G = 0;                                 // the edges inside the group
        std::vector<std::pair<partition_t, f64> > deltas;
        std::vector<partition_t> new_blks;
        std::vector<partition_t> base_affected;             // non-exact load: a and the blocks of the group's ext
        f64 base_cost = 0.0;                                // their sum load^power
    };

    // Orders blocks by their load, highest first.
    struct WaverBusyLoadOrder {
        const std::vector<f64> &loads;

        bool operator()(const partition_t x, const partition_t y) const { return loads[x] > loads[y]; }
    };

    // Busy-PE refinement: the makespan follows the busiest engine, not the total number of messages.
    //
    // The load of a block is what its engine handles: for each message it exchanges, alpha_end plus beta_end times the
    // volume. In every round the busiest blocks are visited. For such a block a, the sender groups S_ae that are
    // cheapest to get rid of are tried, one by one, to every block that can take it (e and the neighbors of e, with room
    // left). A move changes the load of a, of the receiver and of every block the group has edges to, and it is kept
    // when the p-norm of those loads goes down (a high power makes the busiest of them count most), so it may
    // add messages elsewhere as long as the busy block ends up relieved.
    class WaverBusyRefinement {
        using graph_t = CSRGraph;
        using p_manager_t = PartitionManager;
        using bv_manager_t = BoundaryVertexManager;
        using Base = WaverGroupMoves;

        class BusyEngine : public Base::Engine<GridDistanceOracle> {
            using E = Base::Engine<GridDistanceOracle>;
            using E::g; using E::pm; using E::bv; using E::k; using E::quotient;
            using E::alpha_end; using E::beta_end;
            using E::collect_group; using E::measure; using E::apply; using E::undo; using E::targets_of;
            using E::locked; using E::eject;

        public:
            BusyEngine(graph_t &t_g, p_manager_t &t_pm, bv_manager_t &t_bv, const GridDistanceOracle &t_oracle,
                       const WaverBusyRefinementConfiguration &t_busy,
                       const f64 t_alpha_end, const f64 t_beta_end, const f64 t_alpha_link, const f64 t_beta_link,
                       MemoryPool *pool = nullptr, const size_t capacity = 0,
                       WaverRegionLoad *ext_tracker = nullptr)
                : E(t_g, t_pm, t_bv, t_oracle, t_alpha_end, t_beta_end, t_alpha_link, t_beta_link, pool),
                  busy(t_busy),
                  tracker(ext_tracker ? *ext_tracker : local_tracker) {
                if (busy.exact && !ext_tracker) { tracker.initialize(t_g, t_pm, this->k, busy.costs, pool, capacity); }
            }

            void set_config(const WaverBusyRefinementConfiguration &t_busy) { busy = t_busy; }

            // Adds val to the load change of blk in deltas (a new entry if blk has none yet).
            static void add_load_delta(std::vector<std::pair<partition_t, f64> > &deltas, const partition_t blk,
                                       const f64 val) {
                for (auto &p : deltas) {
                    if (p.first == blk) { p.second += val; return; }
                }
                deltas.emplace_back(blk, val);
            }

            // Turns the sorted list raw of the outside neighbors of a group (one entry per edge) into ext_nb:
            // (vertex, number of edges from the group).
            static void count_ext_neighbors(const std::vector<vertex_t> &raw,
                                            std::vector<std::pair<vertex_t, uint32_t> > &ext_nb) {
                ext_nb.clear();
                for (const vertex_t v : raw) {
                    if (!ext_nb.empty() && ext_nb.back().first == v) {
                        ++ext_nb.back().second;
                    } else {
                        ext_nb.emplace_back(v, 1u);
                    }
                }
            }

            // For the sorted group: e_in_G, the number of edges inside it (each counted from both ends), and ext_nb,
            // its outside neighbors with their edge counts (raw: scratch).
            void group_neighbors(const std::vector<vertex_t> &sorted_group, std::vector<vertex_t> &raw,
                                 std::vector<std::pair<vertex_t, uint32_t> > &ext_nb, int64_t &e_in_G) const {
                raw.clear();
                for (const vertex_t u : sorted_group) {
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const vertex_t v = g.edges_v[j];
                        if (std::binary_search(sorted_group.begin(), sorted_group.end(), v)) {
                            ++e_in_G;
                        } else {
                            raw.push_back(v);
                        }
                    }
                }
                std::sort(raw.begin(), raw.end());
                count_ext_neighbors(raw, ext_nb);
            }

            // One read-only pass over the edges of the sorted group of block a for the parallel path: ext (sorted by
            // block), weight_to_own, ext_nb and e_in_G as in group_neighbors (raw: scratch).
            void measure_spec_group(const partition_t a, const std::vector<vertex_t> &group,
                                    std::vector<std::pair<partition_t, weight_t> > &ext, weight_t &weight_to_own,
                                    std::vector<vertex_t> &raw, std::vector<std::pair<vertex_t, uint32_t> > &ext_nb,
                                    int64_t &e_in_G) const {
                ext.clear();
                raw.clear();
                for (const vertex_t u : group) {
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const vertex_t v = g.edges_v[j];
                        if (std::binary_search(group.begin(), group.end(), v)) {
                            ++e_in_G;
                            continue;
                        }
                        raw.push_back(v);
                        const partition_t d = pm[v];
                        const weight_t ew = g.edge_w(j);
                        if (d == a) {
                            weight_to_own += ew;
                        } else {
                            bool found = false;
                            for (auto &p : ext) {
                                if (p.first == d) { p.second += ew; found = true; break; }
                            }
                            if (!found) { ext.emplace_back(d, ew); }
                        }
                    }
                }
                std::sort(ext.begin(), ext.end());
                std::sort(raw.begin(), raw.end());
                count_ext_neighbors(raw, ext_nb);
            }

            // Read-only exact evaluation of moving sorted `group` from `a` to `c` (requires !tracker.has_region_tracking()).
            bool eval_exact_readonly(const partition_t a,
                                     const partition_t c,
                                     const std::vector<vertex_t> &group,
                                     const std::vector<std::pair<partition_t, weight_t> > &ext,
                                     const weight_t weight_to_own,
                                     const std::vector<std::pair<vertex_t, uint32_t> > &ext_nb,
                                     const int64_t e_in_G,
                                     std::vector<std::pair<partition_t, f64> > &deltas,
                                     std::vector<partition_t> &new_blks,
                                     f64 &before_out,
                                     f64 &after_out) const {
                deltas.clear();
                message_deltas(a, c, ext, weight_to_own, deltas);
                internal_edge_deltas(a, c, e_in_G, deltas);
                group_vertex_deltas(a, c, group, new_blks, deltas);
                ext_neighbor_deltas(a, c, ext_nb, deltas);
                pnorm_change(deltas, before_out, after_out);
                return true;
            }

            // 1. The messages that vanish or appear between a, c and the blocks of the group's ext.
            void message_deltas(const partition_t a, const partition_t c,
                                const std::vector<std::pair<partition_t, weight_t> > &ext, const weight_t weight_to_own,
                                std::vector<std::pair<partition_t, f64> > &deltas) const {
                const auto &W = tracker.weights();
                const weight_t w_ac = quotient.weight_const(a, c);
                weight_t dw_to_c = 0;
                for (const auto &[d, dw] : ext) {
                    if (d == c) {
                        dw_to_c = dw;
                    } else {
                        if (quotient.weight_const(a, d) == dw) {
                            add_load_delta(deltas, a, -W.message);
                            add_load_delta(deltas, d, -W.message);
                        }
                        if (quotient.weight_const(c, d) == 0) {
                            add_load_delta(deltas, c, W.message);
                            add_load_delta(deltas, d, W.message);
                        }
                    }
                }
                const weight_t new_w_ac = w_ac - dw_to_c + weight_to_own;
                if (w_ac > 0 && new_w_ac == 0) {
                    add_load_delta(deltas, a, -W.message);
                    add_load_delta(deltas, c, -W.message);
                } else if (w_ac == 0 && new_w_ac > 0) {
                    add_load_delta(deltas, a, W.message);
                    add_load_delta(deltas, c, W.message);
                }
            }

            // 2. The e_in_G edges inside the group move from a to c.
            void internal_edge_deltas(const partition_t a, const partition_t c, const int64_t e_in_G,
                                      std::vector<std::pair<partition_t, f64> > &deltas) const {
                const auto &W = tracker.weights();
                if (e_in_G > 0) {
                    add_load_delta(deltas, a, -W.local_nnz * static_cast<f64>(e_in_G));
                    add_load_delta(deltas, c, W.local_nnz * static_cast<f64>(e_in_G));
                }
            }

            // 3. The vertices of the group: their old foreign blocks (from a) against their new ones (from c).
            void group_vertex_deltas(const partition_t a, const partition_t c, const std::vector<vertex_t> &group,
                                     std::vector<partition_t> &new_blks,
                                     std::vector<std::pair<partition_t, f64> > &deltas) const {
                const auto &W = tracker.weights();
                for (const vertex_t u : group) {
                    for (const auto &[blk, cnt] : tracker.connections(u)) {
                        if (blk != a) {
                            add_load_delta(deltas, a, -W.send_value);
                            add_load_delta(deltas, blk, -W.receive_value);
                        }
                    }
                    new_blks.clear();
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const vertex_t v = g.edges_v[j];
                        const partition_t nb = std::binary_search(group.begin(), group.end(), v) ? c : pm[v];
                        if (nb != c) { new_blks.push_back(nb); }
                    }
                    std::sort(new_blks.begin(), new_blks.end());
                    new_blks.erase(std::unique(new_blks.begin(), new_blks.end()), new_blks.end());
                    for (const partition_t blk : new_blks) {
                        add_load_delta(deltas, c, W.send_value);
                        add_load_delta(deltas, blk, W.receive_value);
                    }
                }
            }

            // 4. The outside neighbors of the group: their local edges and the values they send and receive.
            void ext_neighbor_deltas(const partition_t a, const partition_t c,
                                     const std::vector<std::pair<vertex_t, uint32_t> > &ext_nb,
                                     std::vector<std::pair<partition_t, f64> > &deltas) const {
                const auto &W = tracker.weights();
                for (const auto &[v, cnt] : ext_nb) {
                    const partition_t b = pm[v];
                    if (b == a) {
                        add_load_delta(deltas, a, -W.local_nnz * 2.0 * static_cast<f64>(cnt));
                    } else if (b == c) {
                        add_load_delta(deltas, c, W.local_nnz * 2.0 * static_cast<f64>(cnt));
                    }
                    const uint32_t old_a = tracker.edges_to(v, a);
                    const uint32_t old_c = tracker.edges_to(v, c);
                    if (b != a && old_a > 0 && old_a == cnt) {
                        add_load_delta(deltas, b, -W.send_value);
                        add_load_delta(deltas, a, -W.receive_value);
                    }
                    if (b != c && old_c == 0 && cnt > 0) {
                        add_load_delta(deltas, b, W.send_value);
                        add_load_delta(deltas, c, W.receive_value);
                    }
                }
            }

            // sum load^power over the blocks of deltas before and after their load changes.
            void pnorm_change(const std::vector<std::pair<partition_t, f64> > &deltas, f64 &before_out,
                              f64 &after_out) const {
                f64 before = 0.0, after = 0.0;
                const f64 p = busy.power;
                for (const auto &[blk, d_load] : deltas) {
                    const f64 old_l = tracker.load(blk, quotient.neighbors_const(blk).size());
                    const f64 new_l = old_l + d_load;
                    before += fast_pow(old_l, p);
                    after += fast_pow(new_l, p);
                }
                before_out = before;
                after_out = after;
            }

            void run() {
                stale = 0;
                touched_stamp.clear();
                commit_gen = 0;
                for (u64 round = 0; round < busy.max_rounds; ++round) {
                    std::vector<f64> loads(k);
                    block_loads(loads);
                    std::vector<partition_t> order;
                    busiest_blocks(loads, order);
                    const f64 threshold = loads[order.back()];
                    const f64 max_before = loads[order.front()];

                    u64 tried = 0, kept = 0;
                    const bool can_parallel = busy.exact && !tracker.has_region_tracking() && !busy.chain &&
                                              n_threads > 1 && order.size() >= 32;
                    if (can_parallel) {
                        relieve_in_waves(order, threshold, tried, kept);
                    } else {
                        relieve_all(order, threshold, tried, kept);
                    }
                    f64 max_after = 0.0;
                    if (busy.verbose || busy.patience > 0) {
                        for (partition_t x = 0; x < k; ++x) { max_after = std::max(max_after, load(x)); }
                    }
                    if (busy.verbose) {
                        std::cout << "[busy] round " << round << ": max load " << max_before << " -> " << max_after
                                  << ", " << tried << " moves tried, " << kept << " kept" << std::endl;
                    }
                    if (kept == 0) { break; }
                    if (busy.patience > 0) {
                        stale = max_after < max_before * (1.0 - 1e-9) ? 0 : stale + 1;
                        if (stale >= busy.patience) { break; }
                    }
                }
            }

        private:
            const int n_threads = std::max(1, omp_get_max_threads());
            std::vector<u32> touched_stamp; // == commit_gen: the block is changed by a move of the current wave
            u32 commit_gen = 0;
            u64 stale = 0; // the rounds in a row that did not lower the max load

            // Builds the quotient rows and computes the load of every block, in parallel.
            void block_loads(std::vector<f64> &loads) {
                quotient.build_all_parallel(n_threads);
                #pragma omp parallel for schedule(static) num_threads(n_threads) if(k >= 4096)
                for (partition_t x = 0; x < k; ++x) { loads[x] = load(x); }
            }

            // The top_fraction busiest blocks (at least one), busiest first.
            void busiest_blocks(const std::vector<f64> &loads, std::vector<partition_t> &order) const {
                order.resize(k);
                for (partition_t x = 0; x < k; ++x) { order[x] = x; }
                const size_t top = std::max<size_t>(1, static_cast<size_t>(busy.top_fraction * static_cast<f64>(k)));
                std::partial_sort(order.begin(), order.begin() + std::min(top, order.size()), order.end(),
                                  WaverBusyLoadOrder{loads});
                order.resize(std::min(top, order.size()));
            }

            // Serial path: relieves the busy blocks one after the other.
            void relieve_all(const std::vector<partition_t> &order, const f64 threshold, u64 &tried, u64 &kept) {
                for (const partition_t a: order) {
                    if (load(a) < threshold) { continue; }
                    const auto result = relieve(a);
                    tried += result.first;
                    kept += result.second;
                }
            }

            // Parallel path: up to 4 waves, each speculating one move per busy block in parallel and committing the
            // moves that do not conflict; the blocks still busy afterwards are relieved serially.
            void relieve_in_waves(const std::vector<partition_t> &order, const f64 threshold, u64 &tried, u64 &kept) {
                std::vector<partition_t> active = order;
                std::vector<partition_t> next_active;
                for (int wave = 0; wave < 4 && active.size() >= 32; ++wave) {
                    std::vector<WaverBusySpecMove> spec(active.size());
                    speculate_wave(active, threshold, spec);
                    const u64 wave_kept = commit_wave(active, spec, threshold, next_active, tried, kept);
                    active.swap(next_active);
                    if (wave_kept == 0) { break; }
                }
                for (const partition_t a : active) {
                    if (load(a) >= threshold) {
                        const auto res = relieve(a);
                        tried += res.first;
                        kept += res.second;
                    }
                }
            }

            // Phase 1 of a wave: every thread speculates the moves of its busy blocks read-only (spec[idx] for
            // active[idx]).
            void speculate_wave(const std::vector<partition_t> &active, const f64 threshold,
                                std::vector<WaverBusySpecMove> &spec) {
                #pragma omp parallel num_threads(n_threads)
                {
                    WaverBusyScratch scratch;
                    #pragma omp for schedule(dynamic, 8)
                    for (size_t idx = 0; idx < active.size(); ++idx) {
                        speculate_block(active[idx], threshold, scratch, spec[idx]);
                    }
                }
            }

            // Speculates the move of busy block a: its cheapest messages are tried in turn, the first sender group
            // with a target that lowers the loads goes into out.
            void speculate_block(const partition_t a, const f64 threshold, WaverBusyScratch &scratch,
                                 WaverBusySpecMove &out) const {
                const f64 cur_la = tracker.load(a, quotient.neighbors_const(a).size());
                if (cur_la < threshold) { return; }
                busy_candidates(a, scratch.cand);
                const size_t nc = scratch.cand.size();
                if (nc == 0) { return; }
                collect_candidate_groups(a, scratch);

                u64 local_tried = 0;
                for (size_t ci = 0; ci < nc; ++ci) {
                    const partition_t e = scratch.cand[ci].second;
                    auto &group = scratch.cand_groups[ci];
                    if (group.empty()) { continue; }
                    std::sort(group.begin(), group.end());

                    weight_t g_weight = 0;
                    for (const vertex_t u : group) { g_weight += g.v_weight(u); }
                    if (pm.bweights[a] - g_weight < pm.get_lmin(a)) { continue; }

                    weight_t weight_to_own = 0;
                    int64_t e_in_G = 0;
                    measure_spec_group(a, group, scratch.ext, weight_to_own, scratch.ext_nb_raw, scratch.ext_nb, e_in_G);
                    spec_targets(a, e, scratch);

                    std::vector<partition_t> best_affected;
                    const partition_t best_c = best_spec_target(a, group, g_weight, weight_to_own, e_in_G, scratch,
                                                                best_affected, local_tried);
                    if (best_c != NO_ID) {
                        out.a = a;
                        out.best_c = best_c;
                        out.weight = g_weight;
                        out.group = group;
                        out.affected = std::move(best_affected);
                        break;
                    }
                }
                out.tried = local_tried;
            }

            // The cheapest messages of a (lowest weight first), at most max_tries: (weight, receiver).
            void busy_candidates(const partition_t a, std::vector<std::pair<weight_t, partition_t> > &cand) const {
                cand.clear();
                for (const auto &he : quotient.neighbors_const(a)) { cand.emplace_back(he.weight, he.target); }
                std::sort(cand.begin(), cand.end());
                if (cand.size() > busy.max_tries) { cand.resize(busy.max_tries); }
            }

            // Collects the sender groups of a towards all candidate receivers in one pass over the boundary of a.
            void collect_candidate_groups(const partition_t a, WaverBusyScratch &scratch) const {
                const size_t nc = scratch.cand.size();
                if (scratch.cand_groups.size() < nc) { scratch.cand_groups.resize(nc); }
                for (size_t ci = 0; ci < nc; ++ci) { scratch.cand_groups[ci].clear(); }
                for (const vertex_t u : bv.boundary(a)) {
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const partition_t nb = pm[g.edges_v[j]];
                        if (nb == a) { continue; }
                        for (size_t ci = 0; ci < nc; ++ci) {
                            if (scratch.cand[ci].second == nb) {
                                auto &grp = scratch.cand_groups[ci];
                                if (grp.empty() || grp.back() != u) { grp.push_back(u); }
                                break;
                            }
                        }
                    }
                }
            }

            // The targets of the sender group of a towards e: e and its neighbors except a; with wide also the blocks
            // the group has edges to (scratch.ext).
            void spec_targets(const partition_t a, const partition_t e, WaverBusyScratch &scratch) const {
                auto &targets = scratch.targets;
                targets.clear();
                targets.push_back(e);
                for (const auto &he : quotient.neighbors_const(e)) {
                    if (he.target != a && he.target != e) { targets.push_back(he.target); }
                }
                if (busy.wide) {
                    for (const auto &[d, dw] : scratch.ext) {
                        if (d != a && std::find(targets.begin(), targets.end(), d) == targets.end()) {
                            targets.push_back(d);
                        }
                    }
                }
            }

            // The target with room whose move lowers the loads the most (by more than min_gain of before), or NO_ID;
            // best_affected gets a, the target and the blocks whose load the move changes.
            partition_t best_spec_target(const partition_t a, const std::vector<vertex_t> &group, const weight_t g_weight,
                                         const weight_t weight_to_own, const int64_t e_in_G, WaverBusyScratch &scratch,
                                         std::vector<partition_t> &best_affected, u64 &tried) const {
                partition_t best_c = NO_ID;
                f64 best_gain = 0.0;
                for (const partition_t c : scratch.targets) {
                    if (pm.bweights[c] + g_weight > pm.get_lmax(c)) { continue; }
                    f64 before = 0.0, after = 0.0;
                    eval_exact_readonly(a, c, group, scratch.ext, weight_to_own, scratch.ext_nb, e_in_G,
                                        scratch.deltas, scratch.new_blks, before, after);
                    ++tried;
                    const f64 gain = before - after;
                    if (gain > best_gain && gain > busy.min_gain * before) {
                        best_gain = gain;
                        best_c = c;
                        best_affected.clear();
                        best_affected.reserve(scratch.deltas.size() + 2);
                        best_affected.push_back(a);
                        best_affected.push_back(c);
                        for (const auto &[blk, dl] : scratch.deltas) { best_affected.push_back(blk); }
                    }
                }
                return best_c;
            }

            // Commits the speculated moves of a wave serially, in the order of active, if none of their blocks is
            // changed by an earlier move of the wave and the weights still fit; next_active gets the blocks still
            // busy. Returns the moves kept.
            u64 commit_wave(const std::vector<partition_t> &active, std::vector<WaverBusySpecMove> &spec,
                            const f64 threshold, std::vector<partition_t> &next_active, u64 &tried, u64 &kept) {
                if (touched_stamp.size() < k) { touched_stamp.assign(k, 0); }
                if (++commit_gen == 0) {
                    std::fill(touched_stamp.begin(), touched_stamp.end(), 0);
                    commit_gen = 1;
                }
                next_active.clear();
                u64 wave_kept = 0;
                for (size_t idx = 0; idx < active.size(); ++idx) {
                    tried += spec[idx].tried;
                    const partition_t a = active[idx];
                    if (spec[idx].best_c == NO_ID) { continue; }
                    bool conflict = false;
                    for (const partition_t blk : spec[idx].affected) {
                        if (touched_stamp[blk] == commit_gen) { conflict = true; break; }
                    }
                    if (!conflict &&
                        pm.bweights[a] - spec[idx].weight >= pm.get_lmin(a) &&
                        pm.bweights[spec[idx].best_c] + spec[idx].weight <= pm.get_lmax(spec[idx].best_c)) {
                        typename Base::Candidate group_c;
                        group_c.group = std::move(spec[idx].group);
                        measure(a, group_c);
                        apply(group_c, a, spec[idx].best_c);
                        for (const vertex_t u : group_c.group) { tracker.move(u, a, spec[idx].best_c); }
                        for (const partition_t blk : spec[idx].affected) { touched_stamp[blk] = commit_gen; }
                        ++kept;
                        ++wave_kept;
                        if (load(a) >= threshold) { next_active.push_back(a); }
                    } else {
                        next_active.push_back(a);
                    }
                }
                return wave_kept;
            }

            WaverBusyRefinementConfiguration busy;
            WaverRegionLoad local_tracker;
            WaverRegionLoad &tracker;
            std::vector<char> in_set_mark;
            std::vector<typename WaverQuotientRows::RowSnapshot> snapshot_buf;


            f64 load(const partition_t x) {
                if (busy.exact) { return tracker.load(x, quotient.neighbors(x).size()); }
                f64 l = 0.0;
                const f64 a = busy.alpha > 0.0 ? busy.alpha : alpha_end;
                const f64 b = busy.beta > 0.0 ? busy.beta : beta_end;
                for (const auto &he: quotient.neighbors(x)) { l += a + b * static_cast<f64>(he.weight); }
                return l;
            }

            static inline f64 fast_pow(const f64 x, const f64 p) {
                if (p == 4.0) {
                    const f64 x2 = x * x;
                    return x2 * x2;
                }
                if (p == 2.0) { return x * x; }
                if (p == 1.0) { return x; }
                return std::pow(x, p);
            }

            f64 cost(const std::vector<partition_t> &blocks) {
                f64 c = 0.0;
                const f64 p = busy.power;
                for (const partition_t x: blocks) { c += fast_pow(load(x), p); }
                return c;
            }

            // Undoes the moves in reverse order.
            void undo_moves(const std::vector<typename Base::Move> &moves) {
                for (size_t i = moves.size(); i-- > 0;) {
                    typename Base::Move copy = moves[i];
                    undo(copy);
                }
            }

            // Moves the group of a to the full block c, which then gives one of its own groups back (to a block with
            // room, often a itself), and keeps both moves if the loads of the blocks they touch go down (sum of the
            // loads to the power). Otherwise everything is restored. Returns whether the moves were kept.
            bool try_exchange(const partition_t a, typename Base::Candidate &group, const partition_t c) {
                std::vector<typename Base::Move> moves;
                apply(group, a, c);
                for (const vertex_t u: group.group) { locked[u] = 1; }
                moves.push_back(typename Base::Move{group.group, a, c});
                bool ok = true;
                if (pm.bweights[c] > pm.get_lmax(c)) {
                    f64 total = 0.0;
                    partition_t received = NO_ID;
                    ok = eject(c, true, moves, total, received) && pm.bweights[received] <= pm.get_lmax(received);
                }
                for (const auto &m: moves) { for (const vertex_t u: m.group) { locked[u] = 0; } }
                if (!ok) {
                    undo_moves(moves);
                    return false;
                }
                // the blocks the moves touch: where the groups were and are, and the blocks of their neighbors
                std::vector<partition_t> touched;
                for (const auto &m: moves) {
                    touched.push_back(m.from);
                    touched.push_back(m.to);
                    for (const vertex_t u: m.group) {
                        for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) { touched.push_back(pm[g.edges_v[j]]); }
                    }
                }
                tracker.clear_dirty();
                for (const auto &m: moves) { for (const vertex_t u: m.group) { tracker.move(u, m.from, m.to); } }
                for (const partition_t x: tracker.dirty_blocks()) { touched.push_back(x); }
                std::sort(touched.begin(), touched.end());
                touched.erase(std::unique(touched.begin(), touched.end()), touched.end());
                const f64 after = cost(touched);
                for (size_t i = moves.size(); i-- > 0;) { for (const vertex_t u: moves[i].group) { tracker.move(u, moves[i].to, moves[i].from); } }
                undo_moves(moves);
                const f64 before = cost(touched);
                if (!(before - after > busy.min_gain * before)) { return false; }
                // keep: make the moves again
                for (const auto &m: moves) {
                    typename Base::Candidate again;
                    again.group = m.group;
                    measure(m.from, again);
                    apply(again, m.from, m.to);
                    for (const vertex_t u: m.group) { tracker.move(u, m.from, m.to); }
                }
                return true;
            }

            // Tries to lower the load of a. Returns (moves tried, moves kept).
            std::pair<u64, u64> relieve(const partition_t a) {
                u64 tried = 0, kept = 0;
                // The cheapest messages of a first: giving up a small sender group removes a message outright.
                std::vector<std::pair<weight_t, partition_t> > cand;
                for (const auto &he: quotient.neighbors(a)) { cand.emplace_back(he.weight, he.target); }
                std::sort(cand.begin(), cand.end());
                if (cand.size() > busy.max_tries) { cand.resize(busy.max_tries); }

                std::vector<partition_t> targets, affected, full;
                for (const auto &[w, e]: cand) {
                    if (quotient.weight(a, e) == 0) { continue; }
                    relieve_group(a, e, targets, affected, full, tried, kept);
                }
                return {tried, kept};
            }

            // Tries to move the sender group of a towards e to the target that lowers the loads the most; if no
            // target has room, to a full block that gives a group back.
            void relieve_group(const partition_t a, const partition_t e, std::vector<partition_t> &targets,
                               std::vector<partition_t> &affected, std::vector<partition_t> &full,
                               u64 &tried, u64 &kept) {
                typename Base::Candidate group;
                collect_group(a, e, group.group);
                if (group.group.empty()) { return; }
                measure(a, group);
                if (pm.bweights[a] - group.weight < pm.get_lmin(a)) { return; }
                relieve_targets(a, e, group, targets);

                WaverBusyRelieveEval ev;
                if (!busy.exact) { ev.base_cost = base_cost_of(a, group, ev.base_affected); }
                ev.readonly_exact = busy.exact && !tracker.has_region_tracking();
                if (ev.readonly_exact) {
                    ev.sorted_group = group.group;
                    std::sort(ev.sorted_group.begin(), ev.sorted_group.end());
                    std::vector<vertex_t> ext_nb_raw;
                    group_neighbors(ev.sorted_group, ext_nb_raw, ev.ext_nb, ev.e_in_G);
                }

                full.clear();
                const partition_t best = best_relieve_target(a, group, targets, ev, affected, full, tried);
                if (best == NO_ID) {
                    exchange_with_full(a, group, full, tried, kept);
                    return;
                }
                // undo() consumed nothing of `group` but re-measure: the quotient rows changed back and forth
                measure(a, group);
                apply(group, a, best);
                if (busy.exact) { for (const vertex_t u: group.group) { tracker.move(u, a, best); } }
                ++kept;
            }

            // The targets of the group of a towards e: e and its neighbors (targets_of); with wide also the blocks the
            // group already touches, where moving it can end the message to e outright.
            void relieve_targets(const partition_t a, const partition_t e, const typename Base::Candidate &group,
                                 std::vector<partition_t> &targets) {
                targets_of(a, e, targets);
                if (busy.wide) {
                    for (const auto &[d, dw]: group.ext) {
                        if (std::find(targets.begin(), targets.end(), d) == targets.end()) { targets.push_back(d); }
                    }
                }
            }

            // sum load(x)^power over x in {a} and the blocks of group.ext (base_affected, sorted), for the non-exact
            // load.
            f64 base_cost_of(const partition_t a, const typename Base::Candidate &group,
                             std::vector<partition_t> &base_affected) {
                base_affected.push_back(a);
                for (const auto &[d, dw]: group.ext) { base_affected.push_back(d); }
                std::sort(base_affected.begin(), base_affected.end());
                base_affected.erase(std::unique(base_affected.begin(), base_affected.end()), base_affected.end());
                return cost(base_affected);
            }

            // The target with room whose move lowers the loads the most (by more than min_gain of before), or NO_ID;
            // full gets the full targets a group may be exchanged with (chain, exact load).
            partition_t best_relieve_target(const partition_t a, typename Base::Candidate &group,
                                            const std::vector<partition_t> &targets, WaverBusyRelieveEval &ev,
                                            std::vector<partition_t> &affected, std::vector<partition_t> &full,
                                            u64 &tried) {
                partition_t best = NO_ID;
                f64 best_gain = 0.0;
                for (const partition_t c: targets) {
                    if (pm.bweights[c] + group.weight > pm.get_lmax(c)) {
                        if (busy.chain && busy.exact && c != a) { full.push_back(c); }
                        continue;
                    }
                    f64 before, after;
                    if (ev.readonly_exact) {
                        eval_exact_readonly(a, c, ev.sorted_group, group.ext, group.weight_to_own, ev.ext_nb, ev.e_in_G,
                                            ev.deltas, ev.new_blks, before, after);
                    } else if (busy.exact) {
                        eval_exact_by_apply(a, c, group, affected, before, after);
                    } else {
                        eval_quotient(a, c, group, ev, affected, before, after);
                    }
                    ++tried;
                    const f64 gain = before - after;
                    if (gain > best_gain && gain > busy.min_gain * before) {
                        best_gain = gain;
                        best = c;
                    }
                }
                return best;
            }

            // Exact load with region tracking: the blocks whose counters change are only known once the move is made,
            // so the move from a to c is made and undone.
            void eval_exact_by_apply(const partition_t a, const partition_t c, typename Base::Candidate &group,
                                     std::vector<partition_t> &affected, f64 &before, f64 &after) {
                // Speculative trial move: skip BoundaryVertexManager updates (tracker/load never read bv)
                this->set_use_bv(false);
                tracker.clear_dirty();
                apply(group, a, c);
                for (const vertex_t u: group.group) { tracker.move(u, a, c); }
                affected.assign({a, c});
                for (const auto &[d, dw]: group.ext) { affected.push_back(d); }
                for (const partition_t x: tracker.dirty_blocks()) { affected.push_back(x); }
                std::sort(affected.begin(), affected.end());
                affected.erase(std::unique(affected.begin(), affected.end()), affected.end());
                after = cost(affected);
                for (const vertex_t u: group.group) { tracker.move(u, c, a); }
                typename Base::Move m{group.group, a, c};
                undo(m);
                this->set_use_bv(true);
                before = cost(affected);
            }

            // Non-exact load: the move from a to c is applied to a snapshot of the affected quotient rows.
            void eval_quotient(const partition_t a, const partition_t c, const typename Base::Candidate &group,
                               const WaverBusyRelieveEval &ev, std::vector<partition_t> &affected,
                               f64 &before, f64 &after) {
                const bool c_in_base = std::binary_search(ev.base_affected.begin(), ev.base_affected.end(), c);
                before = c_in_base ? ev.base_cost : ev.base_cost + fast_pow(load(c), busy.power);

                affected = ev.base_affected;
                if (!c_in_base) {
                    affected.insert(std::lower_bound(affected.begin(), affected.end(), c), c);
                }

                quotient.snapshot_rows(affected, snapshot_buf);
                quotient.apply_group_move(a, c, group.ext, group.weight_to_own);
                after = cost(affected);
                quotient.restore_rows(snapshot_buf, affected.size());
            }

            // No block with room: one of the first 3 full blocks may take the group if it gives one back.
            void exchange_with_full(const partition_t a, typename Base::Candidate &group,
                                    const std::vector<partition_t> &full, u64 &tried, u64 &kept) {
                for (size_t i = 0; i < full.size() && i < 3; ++i) {
                    ++tried;
                    if (try_exchange(a, group, full[i])) {
                        ++kept;
                        break;
                    }
                }
            }
        };

    public:
        static void refine(graph_t &g, p_manager_t &p_manager, bv_manager_t &bv_manager,
                           const GridDistanceOracle &d_oracle, const WaverBusyRefinementConfiguration &config,
                           const f64 alpha_end, const f64 beta_end, const f64 alpha_link, const f64 beta_link,
                           MemoryPool *pool = nullptr, const size_t capacity = 0,
                           WaverRegionLoad *ext_tracker = nullptr) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverBusyRefinement", "refine");
            BusyEngine(g, p_manager, bv_manager, d_oracle, config,
                       alpha_end, beta_end, alpha_link, beta_link, pool, capacity, ext_tracker).run();
        }

        static void refine_multi(graph_t &g, p_manager_t &p_manager, bv_manager_t &bv_manager,
                                 const GridDistanceOracle &d_oracle,
                                 const std::vector<WaverBusyRefinementConfiguration> &configs,
                                 const f64 alpha_end, const f64 beta_end, const f64 alpha_link, const f64 beta_link,
                                 MemoryPool *pool = nullptr, const size_t capacity = 0,
                                 WaverRegionLoad *ext_tracker = nullptr) {
            if (configs.empty()) { return; }
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverBusyRefinement", "refine_multi");
            BusyEngine engine(g, p_manager, bv_manager, d_oracle, configs[0],
                              alpha_end, beta_end, alpha_link, beta_link, pool, capacity, ext_tracker);
            engine.run();
            for (size_t i = 1; i < configs.size(); ++i) {
                engine.set_config(configs[i]);
                engine.run();
            }
        }
    };
} // namespace HeiProMap

#endif //HEIPROMAP_WAVER_BUSY_REFINEMENT_H
