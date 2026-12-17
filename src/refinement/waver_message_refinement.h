/*******************************************************************************
 * MIT License
 *
 * This file is part of HeiProMap.
 *
 * Copyright (C) 2025 Henning Woydt <henning.woydt@informatik.uni-heidelberg.de>
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in all
 * copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 ******************************************************************************/

// Message-group refinement (Waver). For every quotient edge (A, B), the sender group S_AB is the set of vertices of
// block A with an edge to block B; it makes up the single coalesced message A -> B. The refiner tries to move S_AB as a unit
// to B or to a quotient neighbor of B, with room, which can remove the A -> B message or shorten it, and applies the move with
// the largest drop of the message cost (alpha_end per pair, beta_end per unit of volume, alpha_link / beta_link per hop).
// Both orientations of every edge are visited, and only pairs whose inputs changed are evaluated again. It keeps its own
// quotient rows, so no quotient graph has to be maintained outside. Unit of work: whole sender groups; runs on every level.


#ifndef HEIPROMAP_WAVER_MESSAGE_REFINEMENT_H
#define HEIPROMAP_WAVER_MESSAGE_REFINEMENT_H

#include <algorithm>
#include <chrono>
#include <iostream>
#include <limits>
#include <vector>
#include <malloc.h>
#include <omp.h>

#include "../definitions.h"
#include "../datastructures/boundary_vertex_manger.h"
#include "../datastructures/csr_graph.h"
#include "../datastructures/partition_manager.h"
#include "../utility/aligned_array.h"
#include "../utility/grid_utils.h"
#include "../utility/memory_pool.h"
#include "../utility/profiler.h"
#include "waver_quotient_rows.h"

namespace HeiProMap {
    // Configuration for WaverMessageRefinement.
    struct WaverMessageRefinementConfiguration {
        std::string name;
        bool enabled = false;
        u64 max_iters = 5000;
        u64 threads = 1;
        f64 gain_cutoff_fraction = 0.0;  // 0.0: replay 100% of speculative moves for best makespan/hop_vol
        bool verbose = false; // print the statistics of every iteration

        explicit WaverMessageRefinementConfiguration(std::string n) : name(std::move(n)) {
        }
    };

    // No pending change of the quotient weights (see exact_group_delta).
    struct WaverNoWeightChange {
        weight_t operator()(const partition_t, const partition_t) const { return 0; }
    };

    // A move of a sender group found by the speculative phase of WaverMessageRefinement: the group's vertices and its
    // external blocks are stored in the cand_verts / cand_exts of thread tid, at v_off / e_off.
    struct WaverMessageCandidate {
        partition_t from;
        partition_t to;
        weight_t group_weight;
        weight_t weight_to_from;
        f64 gain;
        u32 v_off;
        u32 v_len;
        u32 e_off;
        u32 e_len;
        int tid;
        partition_t via = 0; // the quotient neighbour B whose sender group this is: (from, via) is unique
    };

    // Per-thread buffers of WaverMessageRefinement, kept over the iterations.
    struct WaverMessageThreadScratch {
        std::vector<std::vector<u32>> groups;
        std::vector<partition_t> targets;
        std::vector<std::pair<partition_t, int32_t>> active_targets;
        std::vector<char> group_valid;
        std::vector<std::pair<partition_t, weight_t>> ext_neighbors;
        std::vector<partition_t> ext_x;
        std::vector<partition_t> ext_y;
        std::vector<char> ext_removed;
        // Single-pass L1-cached block boundary summary (slot-indexed into flat_q.row(A), zero DRAM rescans, zero sort)
        std::vector<vertex_t> bnd_verts;
        std::vector<std::pair<vertex_t, u32>> bnd_sorted;
        std::vector<weight_t> bnd_vweight;
        std::vector<weight_t> bnd_own_total;
        std::vector<u32> bnd_ext_off;
        std::vector<std::pair<u32, weight_t>> bnd_ext_data; // (slot in row_A, weight)
        std::vector<u32> bnd_own_off;
        std::vector<std::pair<u32, weight_t>> bnd_own_data;
        std::vector<u8> local_in_grp;
        std::vector<partition_t> row_x;
        std::vector<partition_t> row_y;
        std::vector<f64> row_h;
        std::vector<weight_t> slot_w;
        std::vector<u8> slot_active;
        // Best candidate per block A
        std::vector<std::pair<partition_t, weight_t>> best_A_exts;
        std::vector<WaverMessageCandidate> local_moves;
        std::vector<vertex_t> cand_verts;
        std::vector<std::pair<partition_t, weight_t>> cand_exts;
    };

    // Block A as phase 1 of WaverMessageRefinement explores it: its weight and bound, its quotient row, its boundary
    // vertices and, once a group of it fits somewhere, its coordinates (ax, ay). tid: the thread exploring it.
    struct WaverMessageBlockScan {
        partition_t A = 0;
        weight_t bw_A = 0;
        weight_t lmin_A = 0;
        const WaverQuotientRows::Entry *row_A = nullptr;
        size_t r_sz = 0;
        const vertex_t *bnd_ptr = nullptr;
        size_t nb = 0;
        partition_t ax = 0;
        partition_t ay = 0;
        bool row_coords_ready = false;
        int tid = 0;
    };

    // A sender group of block A as phase 1 of WaverMessageRefinement evaluates it: its weight, its edge weight to the
    // rest of A, the parts of the gain that do not depend on the target, and the best target so far.
    struct WaverMessageGroupEval {
        weight_t group_weight = 0;
        weight_t weight_to_A = 0;
        f64 removal_gain = 0.0;
        f64 hop_base = 0.0;
        size_t n_ext = 0;
        partition_t best_C = NO_ID;
        f64 best_delta = 0.0;
    };

    // The commit order of the (gain, index) pairs of the candidates: higher gain first, ties broken by (from, to, via),
    // which is unique per candidate.
    struct WaverMessageCandidateOrder {
        const std::vector<WaverMessageCandidate> &candidates;

        bool operator()(const std::pair<f64, u32> &a, const std::pair<f64, u32> &b) const {
            if (a.first != b.first) { return a.first > b.first; }
            const WaverMessageCandidate &x = candidates[a.second];
            const WaverMessageCandidate &y = candidates[b.second];
            if (x.from != y.from) { return x.from < y.from; }
            if (x.to != y.to) { return x.to < y.to; }
            return x.via < y.via;
        }
    };

    // The free weight of a block (self) and the two largest free weights among its quotient neighbors (max1 of block
    // id1, max2).
    struct WaverBlockRoom {
        weight_t self = 0;
        weight_t max1 = 0;
        weight_t max2 = 0;
        partition_t id1 = NO_ID;

        // The largest free weight among the quotient neighbors other than block x.
        weight_t max_neighbor_room_without(const partition_t x) const { return (id1 != x) ? max1 : max2; }
    };

    // Fills the room of every block (rooms has one entry per block) from the block weights and the quotient rows.
    inline void build_block_rooms(std::vector<WaverBlockRoom> &rooms, const PartitionManager &p_manager,
                                  const WaverQuotientRows::FlatView &flat_q, const int n_threads) {
        const partition_t k = static_cast<partition_t>(rooms.size());
        #pragma omp parallel for schedule(static) num_threads(n_threads) if(k >= 4096)
        for (partition_t X = 0; X < k; ++X) {
            const weight_t bw = p_manager.bweights[X];
            const weight_t lm = p_manager.get_lmax(X);
            rooms[X].self = (bw < lm) ? (lm - bw) : 0;
        }
        #pragma omp parallel for schedule(static) num_threads(n_threads) if(k >= 4096)
        for (partition_t B = 0; B < k; ++B) {
            weight_t m1 = 0, m2 = 0;
            partition_t id1 = NO_ID;
            for (const auto *it = flat_q.row_begin(B), *end = flat_q.row_end(B); it != end; ++it) {
                const weight_t s = rooms[it->target].self;
                if (s > m1) {
                    m2 = m1;
                    m1 = s;
                    id1 = it->target;
                } else if (s > m2) {
                    m2 = s;
                }
            }
            rooms[B].max1 = m1;
            rooms[B].max2 = m2;
            rooms[B].id1 = id1;
        }
    }

    // Message-group refinement.
    //
    // For each quotient edge (A, B), the "sender group" S_AB is the set of all
    // vertices in block A that have at least one application edge to block B.
    // S_AB collectively generates the single coalesced message A→B.
    //
    // We try to relocate S_AB as a unit to a candidate block C, which:
    //   - eliminates the A→B message pair (saving alpha_end)
    //   - either combines with an existing C→B message (no new pair cost)
    //     or creates a shorter-distance C→B message (saving hop cost)
    //
    // Candidates: block B itself, and all current neighbors of B in the quotient graph.
    //
    // Cost delta for moving group G from A to C (positive = improvement):
    //   alpha_end terms: track which block pairs appear/disappear via the quotient weights
    //   beta_end/alpha_link/beta_link terms: per-edge, skipping intra-group edges
    //
    class WaverGroupMoves;
    class WaverBusyRefinement;
    class WaverChainRefinement;

    class WaverMessageRefinement {
        friend class WaverGroupMoves; // uses the quotient rows, the move and its cost delta
        friend class WaverBusyRefinement;
        friend class WaverChainRefinement; // uses exact_group_delta

        // A move must gain more than the floating point noise of the delta, or zero-gain moves cycle.
        static constexpr f64 kMinGain = 1e-6;

        using graph_t = CSRGraph;
        using p_manager_t = PartitionManager;
        using bv_manager_t = BoundaryVertexManager;

        static void apply_move(const graph_t &g,
                               bv_manager_t &bv_manager,
                               p_manager_t &p_manager,
                               const vertex_t u,
                               const weight_t u_weight,
                               const partition_t from_id,
                               const partition_t to_id) {
            bv_manager.move(g, p_manager, u, from_id, to_id);
            p_manager.move_serial(u, u_weight, from_id, to_id);
        }


        // Compute the cost delta (positive = improvement) for moving all vertices of a group from block A to block C.
        //
        // `ext_neighbors` : (D, w) for every block D != A that the group has edges to: their weight sum w (edges
        //                   inside the group are not counted: both endpoints move).
        // `weight_to_A`   : sum of edge weights from the group to vertices of A outside the group.
        template<typename DistanceOracleT>
        static f64 compute_group_delta(const partition_t A,
                                       const partition_t C,
                                       const std::vector<std::pair<partition_t, weight_t> > &ext_neighbors,
                                       const weight_t weight_to_A,
                                       WaverQuotientRows &quotient,
                                       const DistanceOracleT &d_oracle,
                                       const f64 alpha_end,
                                       const f64 beta_end,
                                       const f64 alpha_link,
                                       const f64 beta_link) {
            f64 delta = 0.0;
            bool pair_A_C_removed = false;

            // ---------------------------------------------------------------
            // alpha_end, alpha_link: per block pair (one message), so they are charged when a pair appears or
            // disappears. A pair at distance h costs alpha_end + alpha_link * h.
            // ---------------------------------------------------------------
            // For each external block D that group connects to:
            //   A→D may disappear (if group carried all A→D weight)
            //   C→D may appear   (if C had no prior connection to D)
            for (const auto &[D, w_group_to_D]: ext_neighbors) {
                // A→D: disappears if group was the only A→D sender
                weight_t w_A_D = quotient.weight(A, D);
                if (w_A_D > 0 && w_A_D == w_group_to_D) {
                    delta += alpha_end + alpha_link * static_cast<f64>(d_oracle.get(A, D)); // A→D pair removed
                    if (D == C) { pair_A_C_removed = true; }
                }
                // C→D: appears if C had no prior connection to D (and D != C)
                if (D != C) {
                    weight_t w_C_D = quotient.weight(C, D);
                    if (w_C_D == 0) {
                        delta -= alpha_end + alpha_link * static_cast<f64>(d_oracle.get(C, D)); // new C→D pair
                    }
                }
            }

            // Group edges to non-group A-vertices become C→A (intra → inter)
            if (weight_to_A > 0) {
                weight_t w_C_A = quotient.weight(C, A);
                if (w_C_A == 0 || pair_A_C_removed) {
                    // new C→A pair, or the A→C pair removed above is recreated by these edges
                    delta -= alpha_end + alpha_link * static_cast<f64>(d_oracle.get(C, A));
                }
            }

            // ---------------------------------------------------------------
            // beta_end, beta_link: per unit of volume, summed per block instead of per edge
            // ---------------------------------------------------------------
            for (const auto &[D, w_group_to_D]: ext_neighbors) {
                const f64 w = static_cast<f64>(w_group_to_D);
                if (D == C) {
                    // inter (A→C) becomes intra (C→C)
                    delta += beta_end * w;
                    delta += beta_link * w * static_cast<f64>(d_oracle.get(A, C));
                } else {
                    // A→D becomes C→D: only distance changes, both cut
                    delta += beta_link * w * (static_cast<f64>(d_oracle.get(A, D)) - static_cast<f64>(d_oracle.get(C, D)));
                }
            }
            if (weight_to_A > 0) {
                // intra (A→A) becomes inter (C→A)
                const f64 w = static_cast<f64>(weight_to_A);
                delta -= beta_end * w;
                delta -= beta_link * w * static_cast<f64>(d_oracle.get(C, A));
            }

            return delta;
        }

        // The exact message cost change of moving a group from block A to block C: the value of compute_group_delta,
        // summed in another order. One two-pointer pass over the group's external blocks `ext` (n_ext of them, sorted
        // by block) and the quotient rows of A and C. `change(X, Y)` is added to every quotient weight between X and Y
        // that is read: a change that is not applied to the quotient yet, such as an earlier move of the same chain.
        // A block missing from a row has weight 0 (rows hold no entries of weight 0).
        template<typename WeightChange = WaverNoWeightChange>
        static f64 exact_group_delta(const partition_t A, const partition_t C,
                                     const std::pair<partition_t, weight_t> *ext, const size_t n_ext,
                                     const weight_t weight_to_A, const WaverQuotientRows &quotient, const GridIndex &grid,
                                     const f64 alpha_end, const f64 beta_end, const f64 alpha_link, const f64 beta_link,
                                     const WeightChange &change = WeightChange()) {
            partition_t ax, ay, cx, cy;
            grid.xy(A, ax, ay);
            grid.xy(C, cx, cy);
            const auto &row_A = quotient.neighbors_const(A);
            const auto &row_C = quotient.neighbors_const(C);
            const size_t ra_sz = row_A.size(), rc_sz = row_C.size();
            size_t ra_i = 0, rc_i = 0;
            f64 delta = 0.0;
            bool pair_A_C_removed = false;
            bool c_in_ext = false;
            for (size_t ei = 0; ei < n_ext; ++ei) {
                const partition_t D = ext[ei].first;
                const weight_t w = ext[ei].second;
                partition_t dx, dy;
                grid.xy(D, dx, dy);
                const f64 h_ad = grid_distance(ax, ay, dx, dy);
                while (ra_i < ra_sz && row_A[ra_i].target < D) { ++ra_i; }
                const weight_t w_A_D = ((ra_i < ra_sz && row_A[ra_i].target == D) ? row_A[ra_i].weight : 0) + change(A, D);
                if (w_A_D > 0 && w_A_D == w) {
                    delta += alpha_end + alpha_link * h_ad;
                    if (D == C) { pair_A_C_removed = true; }
                }
                if (D == C) {
                    c_in_ext = true;
                    delta += (beta_end + beta_link * h_ad) * static_cast<f64>(w);
                } else {
                    while (rc_i < rc_sz && row_C[rc_i].target < D) { ++rc_i; }
                    const weight_t w_C_D = ((rc_i < rc_sz && row_C[rc_i].target == D) ? row_C[rc_i].weight : 0) + change(C, D);
                    const f64 h_cd = grid_distance(cx, cy, dx, dy);
                    if (w_C_D == 0) {
                        delta -= alpha_end + alpha_link * h_cd;
                    }
                    delta += beta_link * static_cast<f64>(w) * (h_ad - h_cd);
                }
            }
            if (weight_to_A > 0) {
                const f64 h_ca = grid_distance(cx, cy, ax, ay);
                const f64 w = static_cast<f64>(weight_to_A);
                const bool has_C_A = c_in_ext ? true : (quotient.weight_const(C, A) + change(C, A) > 0);
                if (!has_C_A || pair_A_C_removed) { delta -= alpha_end + alpha_link * h_ca; }
                delta -= (beta_end + beta_link * h_ca) * w;
            }
            return delta;
        }


    public:
        template<typename DistanceOracleT>
        static void refine(graph_t &g,
                           p_manager_t &p_manager,
                           bv_manager_t &bv_manager,
                           const DistanceOracleT &d_oracle,
                           const WaverMessageRefinementConfiguration &config,
                           const f64 alpha_end,
                           const f64 beta_end,
                           const f64 alpha_link,
                           const f64 beta_link,
                           MemoryPool * /*pool*/ = nullptr) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverMessageRefinement", "refine");
            const int n_threads = std::max(1, static_cast<int>(config.threads));
            {
                WaverMessageRefinement r(g, p_manager, bv_manager, d_oracle.current_W(), config,
                                         alpha_end, beta_end, alpha_link, beta_link, n_threads);
                r.run();
            }
            if (p_manager.get_k() >= 65536) { malloc_trim(0); }
        }

    private:
        graph_t &g;
        p_manager_t &p_manager;
        bv_manager_t &bv_manager;
        const WaverMessageRefinementConfiguration &config;
        const f64 alpha_end;
        const f64 beta_end;
        const f64 alpha_link;
        const f64 beta_link;
        const int n_threads;
        const partition_t k;
        const weight_t min_vw; // the smallest vertex weight
        const GridIndex grid;
        const bool can_prune_ub; // all cost weights are >= 0, so a bound on the gain can end an evaluation early

        WaverQuotientRows quotient;
        bv_manager_t::FlatView flat_bv;
        WaverQuotientRows::FlatView flat_q;
        std::vector<WaverMessageThreadScratch> t_sc;
        std::vector<u64> last_touched;
        std::vector<char> touched_prev;
        std::vector<char> near_touched;
        std::vector<u64> block_mod_stamp;
        u64 wave_stamp_epoch = 0;
        std::vector<WaverBlockRoom> block_room;
        std::vector<u32> wave_batch;
        std::vector<u32> conflict_queue;
        std::vector<WaverMessageCandidate> all_candidates; // the candidates of the current iteration

        // Builds the quotient rows of all blocks.
        WaverMessageRefinement(graph_t &t_g,
                               p_manager_t &t_p_manager,
                               bv_manager_t &t_bv_manager,
                               const u64 grid_width,
                               const WaverMessageRefinementConfiguration &t_config,
                               const f64 t_alpha_end,
                               const f64 t_beta_end,
                               const f64 t_alpha_link,
                               const f64 t_beta_link,
                               const int t_n_threads)
            : g(t_g), p_manager(t_p_manager), bv_manager(t_bv_manager), config(t_config),
              alpha_end(t_alpha_end), beta_end(t_beta_end), alpha_link(t_alpha_link), beta_link(t_beta_link),
              n_threads(t_n_threads), k(t_p_manager.get_k()), min_vw(min_vertex_weight(t_g, t_n_threads)),
              grid(grid_width),
              can_prune_ub(t_alpha_end >= 0.0 && t_alpha_link >= 0.0 && t_beta_end >= 0.0 && t_beta_link >= 0.0),
              t_sc(t_n_threads), last_touched(k, 0), touched_prev(k, 0), near_touched(k, 0), block_mod_stamp(k, 0),
              block_room(k) {
            quotient.initialize(g, p_manager, bv_manager, k);
            bv_manager.build_flat_view(flat_bv, n_threads);

            // Pre-build all quotient rows in parallel using flat_bv (chases linked list only ONCE for iter 0!)
            quotient.build_all_parallel(n_threads, &flat_bv);
        }

        static weight_t min_vertex_weight(const graph_t &g, const int n_threads) {
            weight_t min_vw = 1;
            if (!g.uniform_v_weights && g.n > 0) {
                min_vw = g.v_weight(0);
                #pragma omp parallel for schedule(static) num_threads(n_threads) reduction(min:min_vw) if(g.n >= 16384)
                for (vertex_t u = 1; u < g.n; ++u) { min_vw = std::min(min_vw, g.v_weight(u)); }
            }
            return min_vw;
        }

        // Whether some block is below its weight limit.
        bool any_block_has_room() const {
            bool has_slack = false;
            for (partition_t C = 0; C < k && !has_slack; ++C) {
                has_slack = p_manager.bweights[C] < p_manager.get_lmax(C);
            }
            return has_slack;
        }

        // From the second iteration on: touched_prev marks the blocks a move of the last iteration touched, and
        // near_touched those blocks and their quotient neighbors. Only pairs with such blocks are evaluated again.
        void mark_near_touched(const u64 iter) {
            if (iter == 0) { return; }
            std::fill(near_touched.begin(), near_touched.end(), 0);
            #pragma omp parallel for schedule(static) num_threads(n_threads) if(k >= 4096)
            for (partition_t X = 0; X < k; ++X) {
                touched_prev[X] = last_touched[X] >= iter;
                if (!touched_prev[X]) { continue; }
                near_touched[X] = 1;
                for (const auto &he: quotient.neighbors_const(X)) { near_touched[he.target] = 1; }
            }
        }

        // Phase 1: the best move of every sender group, collected into the local_moves of the threads.
        void collect_candidates(const u64 iter) {
            if (iter > 0) { bv_manager.build_flat_view(flat_bv, n_threads); }
            quotient.build_flat_view(flat_q, n_threads);
            build_block_rooms(block_room, p_manager, flat_q, n_threads);
            #pragma omp parallel for schedule(dynamic, 256) num_threads(n_threads)
            for (partition_t A = 0; A < k; ++A) { explore_block(A, iter); }
        }

        // The milliseconds since t.
        static f64 elapsed_ms(const std::chrono::steady_clock::time_point t) {
            return std::chrono::duration<f64, std::milli>(std::chrono::steady_clock::now() - t).count();
        }

        // The orders of the (vertex, slot) pairs of bnd_sorted: by vertex.
        static bool vertex_less(const std::pair<vertex_t, u32> &a, const std::pair<vertex_t, u32> &b) {
            return a.first < b.first;
        }
        static bool vertex_before(const std::pair<vertex_t, u32> &p, const vertex_t t) { return p.first < t; }

        // The largest free weight among block B and its quotient neighbors other than A.
        weight_t max_room_for(const partition_t A, const partition_t B) const {
            const WaverBlockRoom &br = block_room[B];
            const weight_t r1 = br.max_neighbor_room_without(A);
            return r1 > br.self ? r1 : br.self;
        }

        // The sender groups of block A: one scan over the boundary vertices of A finds the group of every active
        // quotient neighbor B, and each group that fits somewhere is evaluated against B and the neighbors of B.
        void explore_block(const partition_t A, const u64 iter) {
            WaverMessageBlockScan scan;
            scan.A = A;
            scan.bw_A = p_manager.bweights[A];
            scan.lmin_A = p_manager.get_lmin(A);
            if (scan.bw_A - min_vw < scan.lmin_A) { return; }
            scan.tid = omp_get_thread_num();
            auto &sc = t_sc[scan.tid];

            scan.row_A = flat_q.row_begin(A);
            scan.r_sz = flat_q.row_size(A);
            if (scan.r_sz == 0) { return; }
            const auto *row_A = scan.row_A;
            const size_t r_sz = scan.r_sz;

            // Mark active slots directly in row_A (0..r_sz-1)
            sc.slot_active.assign(r_sz, 0);
            sc.active_targets.clear();
            for (size_t s = 0; s < r_sz; ++s) {
                const partition_t B = row_A[s].target;
                if ((iter == 0 || touched_prev[A] || near_touched[B]) && max_room_for(A, B) >= min_vw) {
                    sc.slot_active[s] = 1;
                    sc.active_targets.emplace_back(B, static_cast<int32_t>(s));
                }
            }
            const size_t n_act = sc.active_targets.size();
            if (n_act == 0) { return; }
            if (sc.groups.size() < r_sz) { sc.groups.resize(r_sz); }
            for (size_t a_i = 0; a_i < n_act; ++a_i) { sc.groups[sc.active_targets[a_i].second].clear(); }

            // Single DRAM pass over flat_bv(A): zero linked-list pointer chasing!
            scan.bnd_ptr = flat_bv.begin(A);
            scan.nb = flat_bv.size(A);
            if (scan.nb == 0) { return; }
            scan_boundary(scan, sc);

            for (size_t a_i = 0; a_i < n_act; ++a_i) {
                const partition_t B = sc.active_targets[a_i].first;
                const size_t idx = static_cast<size_t>(sc.active_targets[a_i].second);
                const std::vector<u32> &group = sc.groups[idx];
                if (group.empty()) { continue; }
                evaluate_group(scan, B, group, sc);
            }
        }

        // One pass over the boundary vertices of A: for every vertex its edge weight into A (bnd_own_total) and into
        // each block of row_A (bnd_ext_data, by slot), and the vertex is added to the group of every active slot it has
        // an edge to.
        void scan_boundary(const WaverMessageBlockScan &scan, WaverMessageThreadScratch &sc) const {
            const partition_t A = scan.A;
            const auto *row_A = scan.row_A;
            const size_t r_sz = scan.r_sz;
            const vertex_t *bnd_ptr = scan.bnd_ptr;
            const size_t nb = scan.nb;
            if (!g.uniform_v_weights) {
                sc.bnd_vweight.resize(nb);
                for (size_t vi = 0; vi < nb; ++vi) { sc.bnd_vweight[vi] = g.v_weight(bnd_ptr[vi]); }
            }
            sc.bnd_own_total.resize(nb);
            sc.bnd_ext_off.resize(nb + 1);
            sc.bnd_ext_data.clear();

            for (size_t vi = 0; vi < nb; ++vi) {
                prefetch_ahead(g, p_manager, vi, nb, bnd_ptr);
                const vertex_t u = bnd_ptr[vi];
                const u32 vi32 = static_cast<u32>(vi);
                const u32 ext_beg = static_cast<u32>(sc.bnd_ext_data.size());
                sc.bnd_ext_off[vi] = ext_beg;
                weight_t own_tot = 0;

                partition_t last_D = NO_ID;
                u32 last_slot = UINT32_MAX;
                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                    const vertex_t v = g.edges_v[j];
                    const partition_t D = p_manager[v];
                    const weight_t w = g.edge_w(j);
                    if (D == A) {
                        own_tot += w;
                        continue;
                    }
                    // Map D to its slot s in row_A (0..r_sz-1), caching last_D
                    u32 slot = UINT32_MAX;
                    if (D == last_D) {
                        slot = last_slot;
                    } else {
                        if (r_sz <= 16) {
                            for (size_t s = 0; s < r_sz; ++s) {
                                if (row_A[s].target == D) { slot = static_cast<u32>(s); break; }
                            }
                        } else {
                            const auto *it = std::lower_bound(row_A, row_A + r_sz, D, WaverQuotientRows::target_before);
                            if (it != row_A + r_sz && it->target == D) { slot = static_cast<u32>(it - row_A); }
                        }
                        last_D = D;
                        last_slot = slot;
                    }
                    if (slot == UINT32_MAX) { continue; }
                    bool merged = false;
                    for (size_t ei = ext_beg; ei < sc.bnd_ext_data.size(); ++ei) {
                        if (sc.bnd_ext_data[ei].first == slot) {
                            sc.bnd_ext_data[ei].second += w;
                            merged = true;
                            break;
                        }
                    }
                    if (!merged) {
                        sc.bnd_ext_data.emplace_back(slot, w);
                        if (sc.slot_active[slot]) { sc.groups[slot].push_back(vi32); }
                    }
                }
                sc.bnd_own_total[vi] = own_tot;
            }
            sc.bnd_ext_off[nb] = static_cast<u32>(sc.bnd_ext_data.size());
        }

        // The coordinates of A and of the blocks of row_A and their distances to A, computed for the first group of
        // A that fits somewhere.
        void prepare_row_coords(WaverMessageBlockScan &scan, WaverMessageThreadScratch &sc) const {
            const partition_t A = scan.A;
            const auto *row_A = scan.row_A;
            const size_t r_sz = scan.r_sz;
            grid.xy(A, scan.ax, scan.ay);
            sc.row_x.resize(r_sz);
            sc.row_y.resize(r_sz);
            sc.row_h.resize(r_sz);
            for (size_t s = 0; s < r_sz; ++s) {
                grid.xy(row_A[s].target, sc.row_x[s], sc.row_y[s]);
                sc.row_h[s] = grid_distance(scan.ax, scan.ay, sc.row_x[s], sc.row_y[s]);
            }
            sc.slot_w.assign(r_sz, 0);
            scan.row_coords_ready = true;
        }

        // Adds the edge weights from the group to the blocks of row_A into slot_w and returns the edge weight from the
        // group to the rest of A (edges inside the group are subtracted).
        weight_t group_weight_to_A(const WaverMessageBlockScan &scan, const std::vector<u32> &group,
                                   WaverMessageThreadScratch &sc) const {
            const vertex_t *bnd_ptr = scan.bnd_ptr;
            const size_t gsz = group.size();
                        weight_t weight_to_A = 0;
                        for (const u32 vi : group) {
                            weight_to_A += sc.bnd_own_total[vi];
                            const u32 eb = sc.bnd_ext_off[vi], ee = sc.bnd_ext_off[vi + 1];
                            for (u32 ei = eb; ei < ee; ++ei) {
                                sc.slot_w[sc.bnd_ext_data[ei].first] += sc.bnd_ext_data[ei].second;
                            }
                        }
                        if (gsz == 2) {
                            const vertex_t u0 = bnd_ptr[group[0]];
                            const vertex_t u1 = bnd_ptr[group[1]];
                            for (size_t j = g.neighborhoods[u0]; j < g.neighborhoods[u0 + 1]; ++j) {
                                if (g.edges_v[j] == u1) {
                                    weight_to_A -= 2 * g.edge_w(j);
                                    break;
                                }
                            }
                        } else if (gsz >= 3) {
                            sc.bnd_sorted.resize(gsz);
                            for (size_t gi = 0; gi < gsz; ++gi) {
                                sc.bnd_sorted[gi] = {bnd_ptr[group[gi]], 0};
                            }
                            const bool use_bs = (gsz > 16);
                            if (use_bs) {
                                std::sort(sc.bnd_sorted.begin(), sc.bnd_sorted.end(), vertex_less);
                            }
                            for (size_t gi = 0; gi < gsz; ++gi) {
                                const vertex_t u = sc.bnd_sorted[gi].first;
                                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                                    const vertex_t v = g.edges_v[j];
                                    bool in_g = false;
                                    if (!use_bs) {
                                        for (size_t k_i = 0; k_i < gsz; ++k_i) {
                                            if (sc.bnd_sorted[k_i].first == v) { in_g = true; break; }
                                        }
                                    } else {
                                        const auto it = std::lower_bound(sc.bnd_sorted.begin(), sc.bnd_sorted.end(), v,
                                                                         vertex_before);
                                        in_g = (it != sc.bnd_sorted.end() && it->first == v);
                                    }
                                    if (in_g) { weight_to_A -= g.edge_w(j); }
                                }
                            }
                        }
            return weight_to_A;
        }

        // Turns slot_w into the list of the group's external blocks (ext_neighbors with coordinates and whether the
        // move removes the pair (A, D)), and sums the gain of the removed pairs and the hop cost of the group's edges.
        // Returns the largest weight to one external block.
        weight_t collect_external_blocks(const WaverMessageBlockScan &scan, WaverMessageGroupEval &eval,
                                         WaverMessageThreadScratch &sc) const {
            const auto *row_A = scan.row_A;
            const size_t r_sz = scan.r_sz;
                        f64 removal_gain = 0.0;
                        f64 hop_base = 0.0;
                        weight_t max_ext_w = 0;
                        sc.ext_neighbors.clear();
                        sc.ext_x.clear();
                        sc.ext_y.clear();
                        sc.ext_removed.clear();
                        for (size_t s = 0; s < r_sz; ++s) {
                            const weight_t w = sc.slot_w[s];
                            if (w == 0) { continue; }
                            sc.slot_w[s] = 0;
                            if (w > max_ext_w) { max_ext_w = w; }
                            const bool rem = (row_A[s].weight == w);
                            sc.ext_neighbors.emplace_back(row_A[s].target, w);
                            sc.ext_x.push_back(sc.row_x[s]);
                            sc.ext_y.push_back(sc.row_y[s]);
                            sc.ext_removed.push_back(rem ? 1 : 0);
                            if (rem) { removal_gain += alpha_end + alpha_link * sc.row_h[s]; }
                            hop_base += beta_link * static_cast<f64>(w) * sc.row_h[s];
                        }
            eval.removal_gain = removal_gain;
            eval.hop_base = hop_base;
            eval.n_ext = sc.ext_neighbors.size();
            return max_ext_w;
        }

        // Evaluates the move of a group of A to block B and to the quotient neighbors of B that have room, and records
        // the best as a candidate of the thread.
        void evaluate_group(WaverMessageBlockScan &scan, const partition_t B, const std::vector<u32> &group,
                            WaverMessageThreadScratch &sc) {
            const partition_t A = scan.A;
            const vertex_t *bnd_ptr = scan.bnd_ptr;
            const size_t gsz = group.size();
            WaverMessageGroupEval eval;

            weight_t group_weight = 0;
            if (g.uniform_v_weights) {
                group_weight = static_cast<weight_t>(gsz);
            } else {
                for (const u32 vi : group) { group_weight += sc.bnd_vweight[vi]; }
            }
            eval.group_weight = group_weight;

            if (scan.bw_A - group_weight < scan.lmin_A || max_room_for(A, B) < group_weight) { return; }
            if (!scan.row_coords_ready) { prepare_row_coords(scan, sc); }

            const weight_t weight_to_A = group_weight_to_A(scan, group, sc);
            eval.weight_to_A = weight_to_A;
            const weight_t max_ext_w = collect_external_blocks(scan, eval, sc);

            // Exact mathematical upper bound against kMinGain
            if (can_prune_ub) {
                const f64 ub = eval.removal_gain + eval.hop_base + beta_end * static_cast<f64>(max_ext_w)
                               - (weight_to_A > 0 ? (beta_end + beta_link) * static_cast<f64>(weight_to_A) : 0.0);
                if (ub <= kMinGain) { return; }
            }

            // Use precomputed max1/max2_nbr_slack to skip scanning flat_q.row(B) when <= 1 neighbor fits!
            try_target(scan, eval, B, sc);
            const WaverBlockRoom &br_B = block_room[B];
            if (br_B.max1 >= group_weight) {
                if (br_B.max2 < group_weight) {
                    try_target(scan, eval, br_B.id1, sc);
                } else {
                    for (const auto *it = flat_q.row_begin(B), *end = flat_q.row_end(B); it != end; ++it) {
                        if (it->target != A && block_room[it->target].self >= group_weight) {
                            flat_q.prefetch(it->target);
                        }
                    }
                    for (const auto *it = flat_q.row_begin(B), *end = flat_q.row_end(B); it != end; ++it) {
                        try_target(scan, eval, it->target, sc);
                    }
                }
            }

            const partition_t best_C = eval.best_C;
            const f64 best_delta = eval.best_delta;
            if (best_C != NO_ID) {
                                WaverMessageCandidate cand;
                                cand.from = A;
                                cand.to = best_C;
                                cand.group_weight = group_weight;
                                cand.weight_to_from = weight_to_A;
                                cand.gain = best_delta;
                                cand.v_off = static_cast<u32>(sc.cand_verts.size());
                                cand.v_len = static_cast<u32>(gsz);
                                cand.e_off = static_cast<u32>(sc.cand_exts.size());
                                cand.e_len = static_cast<u32>(sc.ext_neighbors.size());
                                cand.tid = scan.tid;
                                cand.via = B;
                                for (const u32 vi : group) { sc.cand_verts.push_back(bnd_ptr[vi]); }
                                sc.cand_exts.insert(sc.cand_exts.end(), sc.ext_neighbors.begin(), sc.ext_neighbors.end());
                                sc.local_moves.push_back(cand);
            }
        }

        // The gain of moving the group to block C; kept in eval if it beats the best so far by more than kMinGain.
        // Stops early once the gain cannot beat it any more (can_prune_ub).
        void try_target(const WaverMessageBlockScan &scan, WaverMessageGroupEval &eval, const partition_t C,
                        const WaverMessageThreadScratch &sc) const {
            const partition_t A = scan.A;
            const auto *row_A = scan.row_A;
            const size_t r_sz = scan.r_sz;
            const partition_t ax = scan.ax, ay = scan.ay;
            const weight_t group_weight = eval.group_weight;
            const weight_t weight_to_A = eval.weight_to_A;
            const f64 removal_gain = eval.removal_gain;
            const f64 hop_base = eval.hop_base;
            const size_t n_ext = eval.n_ext;
            f64 &best_delta = eval.best_delta;
            partition_t &best_C = eval.best_C;
                        if (C == A || block_room[C].self < group_weight) { return; }

                        partition_t cx, cy;
                        grid.xy(C, cx, cy);
                        weight_t w_C = 0;
                        bool c_in_ext = false;
                        bool pair_A_C_removed = false;
                        for (size_t i = 0; i < n_ext; ++i) {
                            const partition_t D = sc.ext_neighbors[i].first;
                            if (D == C) {
                                c_in_ext = true;
                                w_C = sc.ext_neighbors[i].second;
                                pair_A_C_removed = sc.ext_removed[i] != 0;
                                break;
                            }
                            if (D > C) { break; }
                        }
                        f64 d = removal_gain + hop_base + beta_end * static_cast<f64>(w_C);
                        if (weight_to_A > 0) {
                            const f64 h_ca = grid_distance(cx, cy, ax, ay);
                            const f64 w = static_cast<f64>(weight_to_A);
                            d -= beta_end * w + beta_link * w * h_ca;
                            bool has_C_A = c_in_ext;
                            if (!has_C_A) {
                                if (r_sz <= 16) {
                                    for (size_t s = 0; s < r_sz; ++s) {
                                        if (row_A[s].target == C) { has_C_A = true; break; }
                                    }
                                } else {
                                    const auto *it = std::lower_bound(row_A, row_A + r_sz, C, WaverQuotientRows::target_before);
                                    has_C_A = (it != row_A + r_sz && it->target == C);
                                }
                            }
                            if (!has_C_A || pair_A_C_removed) { d -= alpha_end + alpha_link * h_ca; }
                        }
                        if (can_prune_ub && d <= best_delta + kMinGain) { return; }

                        f64 h_buf[64];
                        if (n_ext <= 64) {
                            // Phase A (100% L1, zero DRAM): subtract exact beta_link cost to all D != C
                            for (size_t i = 0; i < n_ext; ++i) {
                                const auto &[D, w] = sc.ext_neighbors[i];
                                if (D == C) { h_buf[i] = 0.0; continue; }
                                const f64 h = grid_distance(cx, cy, sc.ext_x[i], sc.ext_y[i]);
                                h_buf[i] = h;
                                d -= beta_link * static_cast<f64>(w) * h;
                            }
                            if (can_prune_ub && d <= best_delta + kMinGain) { return; }
                            // Phase B (DRAM): only check alpha penalties for missing quotient edges (C, D)
                            const auto *row_C = flat_q.row_begin(C);
                            const size_t rc_sz = flat_q.row_size(C);
                            size_t rc_idx = 0;
                            for (size_t i = 0; i < n_ext; ++i) {
                                const partition_t D = sc.ext_neighbors[i].first;
                                if (D == C) { continue; }
                                while (rc_idx < rc_sz && row_C[rc_idx].target < D) { ++rc_idx; }
                                if (rc_idx >= rc_sz || row_C[rc_idx].target != D) {
                                    d -= alpha_end + alpha_link * h_buf[i];
                                    if (can_prune_ub && d <= best_delta + kMinGain) { return; }
                                }
                            }
                        } else {
                            const auto *row_C = flat_q.row_begin(C);
                            const size_t rc_sz = flat_q.row_size(C);
                            size_t rc_idx = 0;
                            for (size_t i = 0; i < n_ext; ++i) {
                                const auto &[D, w] = sc.ext_neighbors[i];
                                if (D == C) { continue; }
                                while (rc_idx < rc_sz && row_C[rc_idx].target < D) { ++rc_idx; }
                                const f64 h = grid_distance(cx, cy, sc.ext_x[i], sc.ext_y[i]);
                                if (rc_idx >= rc_sz || row_C[rc_idx].target != D) { d -= alpha_end + alpha_link * h; }
                                d -= beta_link * static_cast<f64>(w) * h;
                                if (can_prune_ub && d <= best_delta + kMinGain) { return; }
                            }
                        }
                        if (d > best_delta + kMinGain) {
                            best_delta = d;
                            best_C = C;
                        }
        }

        // Moves the candidates found by the threads into all_candidates.
        void gather_candidates() {
            all_candidates.clear();
            size_t total_cand_count = 0;
            for (int t = 0; t < n_threads; ++t) {
                total_cand_count += t_sc[t].local_moves.size();
            }
            all_candidates.reserve(total_cand_count);
            for (int t = 0; t < n_threads; ++t) {
                all_candidates.insert(all_candidates.end(),
                                      t_sc[t].local_moves.begin(),
                                      t_sc[t].local_moves.end());
                t_sc[t].local_moves.clear();
            }
        }

        // The (gain, index) pairs of all_candidates, best gain first. total_theoretical_gain: the sum of all gains.
        std::vector<std::pair<f64, u32>> sort_candidates(f64 &total_theoretical_gain) const {
            const size_t total_cand_count = all_candidates.size();
            std::vector<std::pair<f64, u32>> order(total_cand_count);
            total_theoretical_gain = 0.0;
            #pragma omp parallel for schedule(static) num_threads(n_threads) reduction(+:total_theoretical_gain) if(total_cand_count >= 16384)
            for (size_t i = 0; i < total_cand_count; ++i) {
                order[i] = {all_candidates[i].gain, static_cast<u32>(i)};
                total_theoretical_gain += all_candidates[i].gain;
            }
            // Ties broken by (from, to, via), unique per candidate: the order of all_candidates depends on the
            // thread schedule of phase 1, so without it the commit order varies from run to run.
            const WaverMessageCandidateOrder cmp_ord{all_candidates};
            if (n_threads > 1 && total_cand_count >= 16384) {
                const size_t chunk = (total_cand_count + n_threads - 1) / n_threads;
                #pragma omp parallel for schedule(static) num_threads(n_threads)
                for (int t = 0; t < n_threads; ++t) {
                    const size_t lo = static_cast<size_t>(t) * chunk;
                    const size_t hi = std::min(total_cand_count, lo + chunk);
                    if (lo < hi) { std::sort(order.begin() + lo, order.begin() + hi, cmp_ord); }
                }
                std::vector<std::pair<f64, u32>> tmp(total_cand_count);
                size_t width = chunk;
                while (width < total_cand_count) {
                    const size_t num_pairs = (total_cand_count + 2 * width - 1) / (2 * width);
                    #pragma omp parallel for schedule(static) num_threads(std::min(n_threads, static_cast<int>(num_pairs)))
                    for (size_t p = 0; p < num_pairs; ++p) {
                        const size_t lo = p * 2 * width;
                        const size_t mid = std::min(total_cand_count, lo + width);
                        const size_t hi = std::min(total_cand_count, lo + 2 * width);
                        std::merge(order.begin() + lo, order.begin() + mid,
                                   order.begin() + mid, order.begin() + hi,
                                   tmp.begin() + lo, cmp_ord);
                    }
                    order.swap(tmp);
                    width *= 2;
                }
            } else {
                std::sort(order.begin(), order.end(), cmp_ord);
            }
            return order;
        }

        // Claims the blocks of a candidate (from, to and its external blocks) for the wave with stamp epoch, if none of
        // them is claimed yet, and marks them touched in touch_epoch. A candidate that cannot be claimed still claims
        // from and to, so that no later candidate of the wave moves into or out of them.
        bool claim(const WaverMessageCandidate &cand, const u64 epoch, const u64 touch_epoch) {
            const partition_t A = cand.from;
            const partition_t C = cand.to;
            const auto *e_ptr = t_sc[cand.tid].cand_exts.data() + cand.e_off;
            bool conflict = (block_mod_stamp[A] == epoch) || (block_mod_stamp[C] == epoch);
            if (!conflict) {
                for (u32 ei = 0; ei < cand.e_len; ++ei) {
                    if (block_mod_stamp[e_ptr[ei].first] == epoch) {
                        conflict = true;
                        break;
                    }
                }
            }
            if (!conflict) {
                block_mod_stamp[A] = block_mod_stamp[C] = epoch;
                last_touched[A] = last_touched[C] = touch_epoch;
                for (u32 ei = 0; ei < cand.e_len; ++ei) {
                    const partition_t D = e_ptr[ei].first;
                    block_mod_stamp[D] = epoch;
                    last_touched[D] = touch_epoch;
                }
                return true;
            }
            block_mod_stamp[A] = block_mod_stamp[C] = epoch;
            return false;
        }

        // Goes through the candidates by gain (up to the gain cutoff): those whose blocks can be claimed form the first
        // wave (wave_batch), the others go to conflict_queue.
        void select_first_wave(const std::vector<std::pair<f64, u32>> &order, const f64 total_theoretical_gain,
                               const u64 touch_epoch) {
            const f64 cutoff_threshold = total_theoretical_gain * config.gain_cutoff_fraction;
            f64 remaining_theoretical_gain = total_theoretical_gain;
            const u64 mod_epoch = ++wave_stamp_epoch;
            wave_batch.clear();
            conflict_queue.clear();
            for (const auto &[g_val, ci] : order) {
                if (config.gain_cutoff_fraction > 0.0 && remaining_theoretical_gain <= cutoff_threshold) {
                    break;
                }
                remaining_theoretical_gain -= g_val;
                if (claim(all_candidates[ci], mod_epoch, touch_epoch)) {
                    wave_batch.push_back(static_cast<u32>(ci));
                } else {
                    conflict_queue.push_back(static_cast<u32>(ci));
                }
            }
        }

        // Moves the group of a candidate and updates the quotient rows.
        void apply_candidate(const WaverMessageCandidate &cand) {
            const vertex_t *v_ptr = t_sc[cand.tid].cand_verts.data() + cand.v_off;
            const auto *e_ptr = t_sc[cand.tid].cand_exts.data() + cand.e_off;
            for (u32 vi = 0; vi < cand.v_len; ++vi) {
                const vertex_t u = v_ptr[vi];
                apply_move(g, bv_manager, p_manager, u, g.v_weight(u), cand.from, cand.to);
            }
            quotient.apply_group_move(cand.from, cand.to, e_ptr, cand.e_len, cand.weight_to_from);
        }

        // Applies the candidates of wave_batch, in parallel if there are at least min_parallel of them (their blocks
        // are disjoint). Returns the number of moves.
        u64 apply_wave(const size_t min_parallel) {
            const size_t wb_sz = wave_batch.size();
            #pragma omp parallel for schedule(dynamic, 64) num_threads(n_threads) if(wb_sz >= min_parallel && n_threads > 1)
            for (size_t wi = 0; wi < wb_sz; ++wi) {
                apply_candidate(all_candidates[wave_batch[wi]]);
            }
            return wb_sz;
        }

        // Whether a candidate can still be applied on the current partition: both blocks keep their bounds, the group
        // is still in its block and the exact gain is above kMinGain.
        bool still_improves(const WaverMessageCandidate &cand) const {
            const partition_t A = cand.from;
            const partition_t C = cand.to;
            if (p_manager.bweights[A] - cand.group_weight < p_manager.get_lmin(A)) { return false; }
            if (p_manager.bweights[C] + cand.group_weight > p_manager.get_lmax(C)) { return false; }
            const vertex_t *v_ptr = t_sc[cand.tid].cand_verts.data() + cand.v_off;
            for (u32 vi = 0; vi < cand.v_len; ++vi) {
                if (p_manager[v_ptr[vi]] != A) { return false; }
            }
            const auto *e_ptr = t_sc[cand.tid].cand_exts.data() + cand.e_off;
            return exact_group_delta(A, C, e_ptr, cand.e_len, cand.weight_to_from, quotient, grid,
                                     alpha_end, beta_end, alpha_link, beta_link) > kMinGain;
        }

        // Up to 3 more parallel waves over conflict_queue: the candidates that still improve are rechecked in parallel,
        // then claimed and applied as in the first wave. Returns the number of moves.
        u64 recheck_waves(const u64 touch_epoch) {
            u64 n_moves = 0;
            std::vector<char> cq_valid;
            std::vector<u32> next_cq;
            for (int wave = 0; wave < 3 && conflict_queue.size() >= 1024 && n_threads > 1; ++wave) {
                const size_t cq_sz = conflict_queue.size();
                cq_valid.assign(cq_sz, 0);
                #pragma omp parallel for schedule(dynamic, 64) num_threads(n_threads)
                for (size_t qi = 0; qi < cq_sz; ++qi) {
                    if (still_improves(all_candidates[conflict_queue[qi]])) { cq_valid[qi] = 1; }
                }

                const u64 wave_epoch = ++wave_stamp_epoch;
                wave_batch.clear();
                next_cq.clear();
                for (size_t qi = 0; qi < cq_sz; ++qi) {
                    if (!cq_valid[qi]) { continue; }
                    const u32 ci = conflict_queue[qi];
                    if (claim(all_candidates[ci], wave_epoch, touch_epoch)) {
                        wave_batch.push_back(ci);
                    } else {
                        next_cq.push_back(ci);
                    }
                }
                if (wave_batch.empty()) {
                    conflict_queue.swap(next_cq);
                    break;
                }
                n_moves += apply_wave(256);
                conflict_queue.swap(next_cq);
            }
            return n_moves;
        }

        // Rechecks and applies the rest of conflict_queue one by one. Returns the number of moves.
        u64 commit_tail(const u64 touch_epoch) {
            u64 n_moves = 0;
            for (const u32 ci : conflict_queue) {
                const auto &cand = all_candidates[ci];
                if (!still_improves(cand)) { continue; }
                ++n_moves;
                apply_candidate(cand);
                const auto *e_ptr = t_sc[cand.tid].cand_exts.data() + cand.e_off;
                last_touched[cand.from] = last_touched[cand.to] = touch_epoch;
                for (u32 ei = 0; ei < cand.e_len; ++ei) {
                    last_touched[e_ptr[ei].first] = touch_epoch;
                }
            }
            return n_moves;
        }

        void run() {
            using clock = std::chrono::steady_clock;

            bool any_move = true;
            for (u64 iter = 0; iter < config.max_iters && any_move; ++iter) {
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverMessageRefinement", "iteration");
                any_move = false;
                const auto iter_start = clock::now();
                u64 n_moves = 0;

                if (!any_block_has_room()) { break; }

                mark_near_touched(iter);

                // Phase 1: Parallel exploration and candidate collection across all k blocks
                {
                    HEIPROMAP_PROFILE_SCOPE("refinement", "WaverMessageRefinement", "phase1");
                    collect_candidates(iter);
                }

                // Phase 2: Parallel sort of lightweight (gain, index) pairs, then multi-wave parallel commit
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverMessageRefinement", "phase2");
                const auto t_p2_start = clock::now();
                gather_candidates();
                if (!all_candidates.empty()) {
                    f64 total_theoretical_gain = 0.0;
                    const std::vector<std::pair<f64, u32>> order = sort_candidates(total_theoretical_gain);
                    const u64 touch_epoch = iter + 1;
                    select_first_wave(order, total_theoretical_gain, touch_epoch);
                    n_moves += apply_wave(512);
                    n_moves += recheck_waves(touch_epoch);
                    n_moves += commit_tail(touch_epoch);
                }
                for (int t = 0; t < n_threads; ++t) {
                    t_sc[t].cand_verts.clear();
                    t_sc[t].cand_exts.clear();
                }
                const f64 t_p2 = elapsed_ms(t_p2_start);
                const f64 t_total = elapsed_ms(iter_start);
                const f64 t_p1 = t_total - t_p2;
                if (n_moves > 0) { any_move = true; }
                if (config.verbose) {
                    std::cout << "[message] iter " << iter << ": total " << t_total << " ms (phase1 " << t_p1
                              << " ms, phase2 " << t_p2 << " ms), candidates " << all_candidates.size()
                              << ", committed moves " << n_moves << std::endl;
                }
            }
        }

    };
} // namespace HeiProMap

#endif //HEIPROMAP_WAVER_MESSAGE_REFINEMENT_H
