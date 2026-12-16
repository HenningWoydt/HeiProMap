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
#include "../utility/memory_pool.h"
#include "../utility/profiler.h"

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

    class WaverMessageRefinement {
        friend class WaverGroupMoves; // uses the quotient rows, the move and its cost delta
        friend class WaverBusyRefinement;

        // A move must gain more than the floating point noise of the delta, or zero-gain moves cycle.
        static constexpr f64 kMinGain = 1e-6;

        using graph_t = CSRGraph;
        using p_manager_t = PartitionManager;
        using bv_manager_t = BoundaryVertexManager;

        // The scans over the edges of a list of vertices read the neighbor list of a vertex and the block of each neighbor,
        // at random places of arrays that are far larger than the cache. While vertex i is worked on, the data of the next
        // ones is requested: the start of the neighbor list of vertex i + 8, the neighbor list of vertex i + 4, the
        // blocks of the neighbors of vertex i + 2. vertex(j) gives the j-th vertex of the list of n.
        template<typename VertexAt>
        static void prefetch_ahead(const graph_t &g, const p_manager_t &pm, const size_t i, const size_t n,
                                   const VertexAt &vertex) {
            if (i + 8 < n) { __builtin_prefetch(&g.neighborhoods[vertex(i + 8)]); }
            if (i + 4 < n) {
                const vertex_t u = vertex(i + 4);
                __builtin_prefetch(&g.edges_v[g.neighborhoods[u]]);
                if (!g.uniform_e_weights) { __builtin_prefetch(&g.edges_w[g.neighborhoods[u]]); }
            }
            if (i + 2 < n) {
                const vertex_t u = vertex(i + 2);
                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                    __builtin_prefetch(&pm[g.edges_v[j]]);
                }
            }
        }

        // The quotient graph, kept as one row per block: the blocks it exchanges messages with (sorted by id) and the
        // edge weight to each. A row is built on first use from the boundary vertices of its block and dropped when a
        // move changes it, so no quotient graph has to be maintained outside this refinement.
        class QuotientRows {
        public:
            struct Entry {
                partition_t target;
                weight_t weight;
            };

            void initialize(const graph_t &t_g, const p_manager_t &t_pm, const bv_manager_t &t_bv, const partition_t k) {
                g = &t_g;
                pm = &t_pm;
                bv = &t_bv;
                rows.assign(k, {});
                valid.assign(k, 0);
                acc.clear();
            }

            // Compact read-only flat CSR snapshot for cache-friendly Phase 1 exploration
            // (eliminates 2-level pointer chasing across 862k heap std::vectors).
            struct FlatView {
                std::vector<u32> off;
                std::vector<Entry> data;

                inline const Entry *row_begin(const partition_t x) const { return data.data() + off[x]; }
                inline const Entry *row_end(const partition_t x) const { return data.data() + off[x + 1]; }
                inline size_t row_size(const partition_t x) const { return off[x + 1] - off[x]; }

                inline weight_t weight(const partition_t x, const partition_t y) const {
                    const Entry *beg = data.data() + off[x];
                    const Entry *end = data.data() + off[x + 1];
                    const Entry *it = std::lower_bound(beg, end, y,
                                                       [](const Entry &e, const partition_t t) { return e.target < t; });
                    return (it != end && it->target == y) ? it->weight : 0;
                }

                inline void prefetch(const partition_t x) const {
                    const Entry *p = data.data() + off[x];
                    __builtin_prefetch(p);
                    __builtin_prefetch(p + 4);
                }
            };

            void build_flat_view(FlatView &fv, const int n_threads) const {
                const size_t k = rows.size();
                fv.off.resize(k + 1);
                fv.off[0] = 0;
                for (size_t x = 0; x < k; ++x) {
                    fv.off[x + 1] = fv.off[x] + static_cast<u32>(rows[x].size());
                }
                fv.data.resize(fv.off[k]);
                #pragma omp parallel for schedule(static) num_threads(n_threads) if(k >= 4096 && n_threads > 1)
                for (size_t x = 0; x < k; ++x) {
                    const auto &r = rows[x];
                    if (!r.empty()) {
                        std::memcpy(fv.data.data() + fv.off[x], r.data(), r.size() * sizeof(Entry));
                    }
                }
            }

            const std::vector<Entry> &neighbors(const partition_t x) {
                if (!valid[x]) { build(x); }
                return rows[x];
            }

            const std::vector<Entry> &neighbors_const(const partition_t x) const {
                return rows[x];
            }

            weight_t weight_const(const partition_t x, const partition_t y) const {
                const std::vector<Entry> &row = rows[x];
                const auto it = std::lower_bound(row.begin(), row.end(), y,
                                                 [](const Entry &e, const partition_t t) { return e.target < t; });
                return it != row.end() && it->target == y ? it->weight : 0;
            }

            void build_all_parallel(const int n_threads, const bv_manager_t::FlatView *flat_bv = nullptr) {
                const partition_t k = rows.size();
                if (n_threads <= 1 || k < 256) {
                    for (partition_t x = 0; x < k; ++x) {
                        if (!valid[x]) { build(x); }
                    }
                    return;
                }
                #pragma omp parallel num_threads(n_threads)
                {
                    std::vector<Entry> local_tmp;
                    std::vector<vertex_t> local_bnd;
                    local_tmp.reserve(32);
                    local_bnd.reserve(32);
                    #pragma omp for schedule(dynamic, 128)
                    for (partition_t x = 0; x < k; ++x) {
                        if (valid[x]) { continue; }
                        local_tmp.clear();
                        const vertex_t *bptr = nullptr;
                        size_t nb = 0;
                        if (flat_bv) {
                            bptr = flat_bv->begin(x);
                            nb = flat_bv->size(x);
                        } else {
                            local_bnd.clear();
                            for (const vertex_t u : bv->boundary(x)) { local_bnd.push_back(u); }
                            bptr = local_bnd.data();
                            nb = local_bnd.size();
                        }
                        for (size_t bi = 0; bi < nb; ++bi) {
                            prefetch_ahead(*g, *pm, bi, nb, [&](const size_t at) { return bptr[at]; });
                            const vertex_t u = bptr[bi];
                            for (size_t j = g->neighborhoods[u]; j < g->neighborhoods[u + 1]; ++j) {
                                const partition_t d = (*pm)[g->edges_v[j]];
                                if (d == x) { continue; }
                                const weight_t w = g->edge_w(j);
                                if (!local_tmp.empty() && local_tmp.back().target == d) {
                                    local_tmp.back().weight += w;
                                } else {
                                    local_tmp.push_back({d, w});
                                }
                            }
                        }
                        std::vector<Entry> &row = rows[x];
                        row.clear();
                        if (!local_tmp.empty()) {
                            std::sort(local_tmp.begin(), local_tmp.end(),
                                      [](const Entry &a, const Entry &b) { return a.target < b.target; });
                            size_t wr = 0;
                            for (size_t rd = 1; rd < local_tmp.size(); ++rd) {
                                if (local_tmp[rd].target == local_tmp[wr].target) {
                                    local_tmp[wr].weight += local_tmp[rd].weight;
                                } else {
                                    local_tmp[++wr] = local_tmp[rd];
                                }
                            }
                            row.assign(local_tmp.begin(), local_tmp.begin() + wr + 1);
                        }
                        valid[x] = 1;
                    }
                }
            }

            // Requests the row of x, if it is built: the vector header, then the entries (a row has a few lines of them).
            void prefetch(const partition_t x) const {
                if (!valid[x]) { return; }
                const Entry *data = rows[x].data();
                __builtin_prefetch(data);
                __builtin_prefetch(data + 8);
                __builtin_prefetch(data + 16);
            }

            // Edge weight between the blocks x and y (x != y), 0 if they exchange no message.
            weight_t weight(const partition_t x, const partition_t y) {
                const std::vector<Entry> &row = neighbors(x);
                const auto it = std::lower_bound(row.begin(), row.end(), y,
                                                 [](const Entry &e, const partition_t t) { return e.target < t; });
                return it != row.end() && it->target == y ? it->weight : 0;
            }

            // Applies a change of the weight between the blocks x and y to the row of x. A row that has not been built
            // yet is left alone: it is built from the partition when it is first used.
            void add(const partition_t x, const partition_t y, const weight_t delta) {
                if (!valid[x]) { return; }
                std::vector<Entry> &row = rows[x];
                auto it = std::lower_bound(row.begin(), row.end(), y,
                                           [](const Entry &e, const partition_t t) { return e.target < t; });
                if (it != row.end() && it->target == y) {
                    it->weight += delta;
                    if (it->weight == 0) { row.erase(it); }
                } else {
                    row.insert(it, Entry{y, delta});
                }
            }

            // A group moved from the block a to the block c, after the move. ext holds the weight (d, w) from the group to
            // every block d != a, to_a the weight from the group to the vertices left in a.
            void apply_group_move(const partition_t a, const partition_t c,
                                  const std::pair<partition_t, weight_t> *ext, const size_t e_len,
                                  const weight_t to_a) {
                for (size_t i = 0; i < e_len; ++i) {
                    const partition_t d = ext[i].first;
                    const weight_t w = ext[i].second;
                    add(a, d, -w);
                    if (d == c) {
                        add(c, a, -w); // the edges between the group and c are inside c now
                    } else {
                        add(c, d, w);
                        add(d, a, -w);
                        add(d, c, w);
                    }
                }
                if (to_a > 0) {
                    // the edges between the group and the rest of a are cut now
                    add(a, c, to_a);
                    add(c, a, to_a);
                }
            }

            void apply_group_move(const partition_t a, const partition_t c,
                                  const std::vector<std::pair<partition_t, weight_t> > &ext, const weight_t to_a) {
                apply_group_move(a, c, ext.data(), ext.size(), to_a);
            }

            // Snapshot and restore rows for zero-overhead trial moves without updating boundary managers
            struct RowSnapshot {
                partition_t x;
                std::vector<Entry> row;
            };

            void snapshot_rows(const std::vector<partition_t> &affected,
                               std::vector<RowSnapshot> &out) {
                if (out.size() < affected.size()) { out.resize(affected.size()); }
                for (size_t i = 0; i < affected.size(); ++i) {
                    const partition_t x = affected[i];
                    if (!valid[x]) { build(x); }
                    out[i].x = x;
                    out[i].row = rows[x];
                }
            }

            void restore_rows(const std::vector<RowSnapshot> &snap, size_t count) {
                for (size_t i = 0; i < count; ++i) {
                    rows[snap[i].x] = snap[i].row;
                }
            }

        private:
            const graph_t *g = nullptr;
            const p_manager_t *pm = nullptr;
            const bv_manager_t *bv = nullptr;
            std::vector<std::vector<Entry> > rows;
            std::vector<char> valid;
            std::vector<weight_t> acc; // scratch: weight from the block being built to each block
            std::vector<partition_t> dirty; // blocks with a non-zero entry in acc

            void build(const partition_t x) {
                if (acc.size() < rows.size()) { acc.assign(rows.size(), 0); }
                for (const vertex_t u : bv->boundary(x)) {
                    for (size_t j = g->neighborhoods[u]; j < g->neighborhoods[u + 1]; ++j) {
                        const partition_t d = (*pm)[g->edges_v[j]];
                        if (d == x) { continue; }
                        if (acc[d] == 0) { dirty.push_back(d); }
                        acc[d] += g->edge_w(j);
                    }
                }
                std::sort(dirty.begin(), dirty.end());
                std::vector<Entry> &row = rows[x];
                row.clear();
                for (const partition_t d: dirty) {
                    row.push_back({d, acc[d]});
                    acc[d] = 0;
                }
                dirty.clear();
                valid[x] = 1;
            }
        };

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
                                       QuotientRows &quotient,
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
                           MemoryPool *pool = nullptr) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverMessageRefinement", "refine");
            const int n_threads = std::max(1, static_cast<int>(config.threads));
            if (n_threads <= 1) {
                refine_sequential(g, p_manager, bv_manager, d_oracle, config,
                                  alpha_end, beta_end, alpha_link, beta_link, pool);
                return;
            }
            refine_parallel(g, p_manager, bv_manager, d_oracle, config,
                            alpha_end, beta_end, alpha_link, beta_link, n_threads, pool);
        }

    private:
        struct CandidateGroupMove {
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

        template<typename DistanceOracleT>
        static void refine_parallel(graph_t &g,
                                    p_manager_t &p_manager,
                                    bv_manager_t &bv_manager,
                                    const DistanceOracleT &d_oracle,
                                    const WaverMessageRefinementConfiguration &config,
                                    const f64 alpha_end,
                                    const f64 beta_end,
                                    const f64 alpha_link,
                                    const f64 beta_link,
                                    const int n_threads,
                                    MemoryPool * /*pool*/ = nullptr) {
            const partition_t k = p_manager.get_k();

            weight_t min_vw = 1;
            if (!g.uniform_v_weights && g.n > 0) {
                min_vw = g.v_weight(0);
                #pragma omp parallel for schedule(static) num_threads(n_threads) reduction(min:min_vw) if(g.n >= 16384)
                for (vertex_t u = 1; u < g.n; ++u) { min_vw = std::min(min_vw, g.v_weight(u)); }
            }

            {
            QuotientRows quotient;
            quotient.initialize(g, p_manager, bv_manager, k);
            bv_manager_t::FlatView flat_bv;
            bv_manager.build_flat_view(flat_bv, n_threads);

            // Pre-build all quotient rows in parallel using flat_bv (chases linked list only ONCE for iter 0!)
            quotient.build_all_parallel(n_threads, &flat_bv);

            struct ThreadScratch {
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
                std::vector<CandidateGroupMove> local_moves;
                std::vector<vertex_t> cand_verts;
                std::vector<std::pair<partition_t, weight_t>> cand_exts;
            };

            std::vector<ThreadScratch> t_sc(n_threads);
            std::vector<std::pair<partition_t, weight_t>> commit_ext_buf;

            const partition_t grid_W = d_oracle.current_W();
            const u64 grid_inv_W = (grid_W >= 2)
                                       ? static_cast<u64>(((__uint128_t{1} << 64) + static_cast<__uint128_t>(grid_W) - 1) /
                                                          static_cast<__uint128_t>(grid_W))
                                       : 0;
            auto grid_xy = [grid_W, grid_inv_W](const partition_t id, partition_t &x, partition_t &y) {
                if (__builtin_expect(grid_W >= 2 && static_cast<u64>(id) < (u64{1} << 32), 1)) {
                    y = static_cast<partition_t>((static_cast<__uint128_t>(id) * grid_inv_W) >> 64);
                    x = id - y * grid_W;
                } else {
                    y = id / grid_W;
                    x = id - y * grid_W;
                }
            };
            auto grid_dist = [](const partition_t x1, const partition_t y1, const partition_t x2, const partition_t y2) -> f64 {
                return static_cast<f64>((x1 > x2 ? x1 - x2 : x2 - x1) + (y1 > y2 ? y1 - y2 : y2 - y1));
            };

            struct BlockRoom {
                weight_t self = 0;
                weight_t max1 = 0;
                weight_t max2 = 0;
                partition_t id1 = NO_ID;
            };
            std::vector<u64> last_touched(k, 0);
            std::vector<char> touched_prev(k, 0);
            std::vector<char> near_touched(k, 0);
            std::vector<u64> block_mod_stamp(k, 0);
            u64 wave_stamp_epoch = 0;
            std::vector<BlockRoom> block_room(k);
            typename QuotientRows::FlatView flat_q;
            std::vector<u32> wave_batch;
            std::vector<u32> conflict_queue;
            const bool can_prune_ub = (alpha_end >= 0.0 && alpha_link >= 0.0 && beta_end >= 0.0 && beta_link >= 0.0);

            using clock = std::chrono::steady_clock;
            const auto since = [](const clock::time_point t) {
                return std::chrono::duration<f64, std::milli>(clock::now() - t).count();
            };

            bool any_move = true;
            for (u64 iter = 0; iter < config.max_iters && any_move; ++iter) {
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverMessageRefinement", "iteration");
                any_move = false;
                const auto iter_start = clock::now();
                u64 n_pairs = 0, n_no_move = 0, n_scans = 0, n_empty = 0, n_no_room = 0, n_evaluated = 0, n_cands = 0, n_moves = 0;

                bool has_slack = false;
                for (partition_t C = 0; C < k && !has_slack; ++C) {
                    has_slack = p_manager.bweights[C] < p_manager.get_lmax(C);
                }
                if (!has_slack) { break; }

                if (iter > 0) {
                    std::fill(near_touched.begin(), near_touched.end(), 0);
                    #pragma omp parallel for schedule(static) num_threads(n_threads) if(k >= 4096)
                    for (partition_t X = 0; X < k; ++X) {
                        touched_prev[X] = last_touched[X] >= iter;
                        if (!touched_prev[X]) { continue; }
                        near_touched[X] = 1;
                        for (const auto &he: quotient.neighbors_const(X)) { near_touched[he.target] = 1; }
                    }
                }

                // Phase 1: Parallel exploration and candidate collection across all k blocks
                {
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverMessageRefinement", "phase1");
                if (iter > 0) { bv_manager.build_flat_view(flat_bv, n_threads); }
                quotient.build_flat_view(flat_q, n_threads);
                #pragma omp parallel for schedule(static) num_threads(n_threads) if(k >= 4096)
                for (partition_t X = 0; X < k; ++X) {
                    const weight_t bw = p_manager.bweights[X];
                    const weight_t lm = p_manager.get_lmax(X);
                    block_room[X].self = (bw < lm) ? (lm - bw) : 0;
                }
                #pragma omp parallel for schedule(static) num_threads(n_threads) if(k >= 4096)
                for (partition_t B = 0; B < k; ++B) {
                    weight_t m1 = 0, m2 = 0;
                    partition_t id1 = NO_ID;
                    for (const auto *it = flat_q.row_begin(B), *end = flat_q.row_end(B); it != end; ++it) {
                        const weight_t s = block_room[it->target].self;
                        if (s > m1) {
                            m2 = m1;
                            m1 = s;
                            id1 = it->target;
                        } else if (s > m2) {
                            m2 = s;
                        }
                    }
                    block_room[B].max1 = m1;
                    block_room[B].max2 = m2;
                    block_room[B].id1 = id1;
                }
                #pragma omp parallel for schedule(dynamic, 256) num_threads(n_threads) reduction(+:n_pairs, n_no_move, n_scans, n_no_room, n_evaluated, n_cands)
                for (partition_t A = 0; A < k; ++A) {
                    const weight_t bw_A = p_manager.bweights[A];
                    const weight_t lmin_A = p_manager.get_lmin(A);
                    if (bw_A - min_vw < lmin_A) { continue; }
                    const int tid = omp_get_thread_num();
                    auto &sc = t_sc[tid];

                    const auto *row_A = flat_q.row_begin(A);
                    const size_t r_sz = flat_q.row_size(A);
                    if (r_sz == 0) { continue; }

                    auto max_room_for = [&](const partition_t B) -> weight_t {
                        const BlockRoom &br = block_room[B];
                        const weight_t r1 = (br.id1 != A) ? br.max1 : br.max2;
                        return r1 > br.self ? r1 : br.self;
                    };
                    auto may_move = [&](const partition_t B) -> bool {
                        return max_room_for(B) >= min_vw;
                    };

                    // Mark active slots directly in row_A (0..r_sz-1)
                    sc.slot_active.assign(r_sz, 0);
                    sc.active_targets.clear();
                    for (size_t s = 0; s < r_sz; ++s) {
                        const partition_t B = row_A[s].target;
                        if (iter == 0 || touched_prev[A] || near_touched[B]) {
                            ++n_pairs;
                            if (may_move(B)) {
                                sc.slot_active[s] = 1;
                                sc.active_targets.emplace_back(B, static_cast<int32_t>(s));
                            } else {
                                ++n_no_move;
                            }
                        }
                    }
                    const size_t n_act = sc.active_targets.size();
                    if (n_act == 0) { continue; }
                    if (sc.groups.size() < r_sz) { sc.groups.resize(r_sz); }
                    for (size_t a_i = 0; a_i < n_act; ++a_i) { sc.groups[sc.active_targets[a_i].second].clear(); }

                    // Single DRAM pass over flat_bv(A): zero linked-list pointer chasing!
                    ++n_scans;
                    const vertex_t *bnd_ptr = flat_bv.begin(A);
                    const size_t nb = flat_bv.size(A);
                    if (nb == 0) { continue; }
                    if (!g.uniform_v_weights) {
                        sc.bnd_vweight.resize(nb);
                        for (size_t vi = 0; vi < nb; ++vi) { sc.bnd_vweight[vi] = g.v_weight(bnd_ptr[vi]); }
                    }
                    sc.bnd_own_total.resize(nb);
                    sc.bnd_ext_off.resize(nb + 1);
                    sc.bnd_ext_data.clear();

                    for (size_t vi = 0; vi < nb; ++vi) {
                        prefetch_ahead(g, p_manager, vi, nb, [&](const size_t at) { return bnd_ptr[at]; });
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
                                    const auto *it = std::lower_bound(
                                        row_A, row_A + r_sz, D,
                                        [](const auto &e, const partition_t t) { return e.target < t; });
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

                    // Lazily precompute coordinates and distances for row_A on first fitting group of block A
                    partition_t ax = 0, ay = 0;
                    bool row_coords_ready = false;

                    for (size_t a_i = 0; a_i < n_act; ++a_i) {
                        const partition_t B = sc.active_targets[a_i].first;
                        const size_t idx = static_cast<size_t>(sc.active_targets[a_i].second);
                        const std::vector<u32> &group = sc.groups[idx];
                        const size_t gsz = group.size();
                        if (gsz == 0) { continue; }

                        weight_t group_weight = 0;
                        if (g.uniform_v_weights) {
                            group_weight = static_cast<weight_t>(gsz);
                        } else {
                            for (const u32 vi : group) { group_weight += sc.bnd_vweight[vi]; }
                        }

                        if (bw_A - group_weight < lmin_A || max_room_for(B) < group_weight) {
                            ++n_no_room;
                            continue;
                        }
                        ++n_evaluated;
                        if (!row_coords_ready) {
                            grid_xy(A, ax, ay);
                            sc.row_x.resize(r_sz);
                            sc.row_y.resize(r_sz);
                            sc.row_h.resize(r_sz);
                            for (size_t s = 0; s < r_sz; ++s) {
                                grid_xy(row_A[s].target, sc.row_x[s], sc.row_y[s]);
                                sc.row_h[s] = grid_dist(ax, ay, sc.row_x[s], sc.row_y[s]);
                            }
                            sc.slot_w.assign(r_sz, 0);
                            row_coords_ready = true;
                        }

                        // Accumulate slot_w[0..r_sz-1] purely in L1 cache, and compute exact weight_to_A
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
                                std::sort(sc.bnd_sorted.begin(), sc.bnd_sorted.end(),
                                          [](const auto &x, const auto &y) { return x.first < y.first; });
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
                                        const auto it = std::lower_bound(
                                            sc.bnd_sorted.begin(), sc.bnd_sorted.end(), v,
                                            [](const auto &p, const vertex_t t) { return p.first < t; });
                                        in_g = (it != sc.bnd_sorted.end() && it->first == v);
                                    }
                                    if (in_g) { weight_to_A -= g.edge_w(j); }
                                }
                            }
                        }

                        sc.ext_neighbors.clear();
                        sc.ext_x.clear();
                        sc.ext_y.clear();
                        sc.ext_removed.clear();
                        f64 removal_gain = 0.0;
                        f64 hop_base = 0.0;
                        weight_t max_ext_w = 0;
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
                        const size_t n_ext = sc.ext_neighbors.size();

                        // Exact mathematical upper bound against kMinGain
                        if (can_prune_ub) {
                            const f64 ub = removal_gain + hop_base + beta_end * static_cast<f64>(max_ext_w)
                                           - (weight_to_A > 0 ? (beta_end + beta_link) * static_cast<f64>(weight_to_A) : 0.0);
                            if (ub <= kMinGain) { continue; }
                        }

                        partition_t best_C = NO_ID;
                        f64 best_delta = 0.0;

                        auto try_candidate = [&](const partition_t C) {
                            if (C == A || block_room[C].self < group_weight) { return; }
                            ++n_cands;

                            partition_t cx, cy;
                            grid_xy(C, cx, cy);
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
                                const f64 h_ca = grid_dist(cx, cy, ax, ay);
                                const f64 w = static_cast<f64>(weight_to_A);
                                d -= beta_end * w + beta_link * w * h_ca;
                                bool has_C_A = c_in_ext;
                                if (!has_C_A) {
                                    if (r_sz <= 16) {
                                        for (size_t s = 0; s < r_sz; ++s) {
                                            if (row_A[s].target == C) { has_C_A = true; break; }
                                        }
                                    } else {
                                        const auto *it = std::lower_bound(
                                            row_A, row_A + r_sz, C,
                                            [](const auto &e, const partition_t t) { return e.target < t; });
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
                                    const f64 h = grid_dist(cx, cy, sc.ext_x[i], sc.ext_y[i]);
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
                                    const f64 h = grid_dist(cx, cy, sc.ext_x[i], sc.ext_y[i]);
                                    if (rc_idx >= rc_sz || row_C[rc_idx].target != D) { d -= alpha_end + alpha_link * h; }
                                    d -= beta_link * static_cast<f64>(w) * h;
                                    if (can_prune_ub && d <= best_delta + kMinGain) { return; }
                                }
                            }
                            if (d > best_delta + kMinGain) {
                                best_delta = d;
                                best_C = C;
                            }
                        };

                        // Use precomputed max1/max2_nbr_slack to skip scanning flat_q.row(B) when <= 1 neighbor fits!
                        try_candidate(B);
                        const BlockRoom &br_B = block_room[B];
                        if (br_B.max1 >= group_weight) {
                            if (br_B.max2 < group_weight) {
                                try_candidate(br_B.id1);
                            } else {
                                for (const auto *it = flat_q.row_begin(B), *end = flat_q.row_end(B); it != end; ++it) {
                                    if (it->target != A && block_room[it->target].self >= group_weight) {
                                        flat_q.prefetch(it->target);
                                    }
                                }
                                for (const auto *it = flat_q.row_begin(B), *end = flat_q.row_end(B); it != end; ++it) {
                                    try_candidate(it->target);
                                }
                            }
                        }

                        if (best_C != NO_ID) {
                            CandidateGroupMove cand;
                            cand.from = A;
                            cand.to = best_C;
                            cand.group_weight = group_weight;
                            cand.weight_to_from = weight_to_A;
                            cand.gain = best_delta;
                            cand.v_off = static_cast<u32>(sc.cand_verts.size());
                            cand.v_len = static_cast<u32>(gsz);
                            cand.e_off = static_cast<u32>(sc.cand_exts.size());
                            cand.e_len = static_cast<u32>(sc.ext_neighbors.size());
                            cand.tid = tid;
                            cand.via = B;
                            for (const u32 vi : group) { sc.cand_verts.push_back(bnd_ptr[vi]); }
                            sc.cand_exts.insert(sc.cand_exts.end(), sc.ext_neighbors.begin(), sc.ext_neighbors.end());
                            sc.local_moves.push_back(cand);
                        }
                    }
                }
                }

                // Phase 2: Parallel sort of lightweight (gain, index) pairs, then multi-wave parallel commit
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverMessageRefinement", "phase2");
                const auto t_p2_start = clock::now();
                std::vector<CandidateGroupMove> all_candidates;
                size_t total_cand_count = 0;
                for (int t = 0; t < n_threads; ++t) {
                    total_cand_count += t_sc[t].local_moves.size();
                }
                if (total_cand_count > 0) {
                    all_candidates.reserve(total_cand_count);
                    for (int t = 0; t < n_threads; ++t) {
                        all_candidates.insert(all_candidates.end(),
                                              t_sc[t].local_moves.begin(),
                                              t_sc[t].local_moves.end());
                        t_sc[t].local_moves.clear();
                    }
                    std::vector<std::pair<f64, u32>> order(total_cand_count);
                    f64 total_theoretical_gain = 0.0;
                    #pragma omp parallel for schedule(static) num_threads(n_threads) reduction(+:total_theoretical_gain) if(total_cand_count >= 16384)
                    for (size_t i = 0; i < total_cand_count; ++i) {
                        order[i] = {all_candidates[i].gain, static_cast<u32>(i)};
                        total_theoretical_gain += all_candidates[i].gain;
                    }
                    // Ties broken by (from, to, via), unique per candidate: the order of all_candidates depends on the
                    // thread schedule of phase 1, so without it the commit order varies from run to run.
                    auto cmp_ord = [&all_candidates](const std::pair<f64, u32> &a, const std::pair<f64, u32> &b) {
                        if (a.first != b.first) { return a.first > b.first; }
                        const CandidateGroupMove &x = all_candidates[a.second];
                        const CandidateGroupMove &y = all_candidates[b.second];
                        if (x.from != y.from) { return x.from < y.from; }
                        if (x.to != y.to) { return x.to < y.to; }
                        return x.via < y.via;
                    };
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

                    const f64 cutoff_threshold = total_theoretical_gain * config.gain_cutoff_fraction;
                    f64 remaining_theoretical_gain = total_theoretical_gain;

                    // Track which blocks had a move committed in this phase (reused monotonic stamp)
                    const u64 mod_epoch = ++wave_stamp_epoch;
                    const u64 touch_epoch = iter + 1;
                    wave_batch.clear();
                    conflict_queue.clear();

                    // Partition candidates up to cutoff into a conflict-free parallel wave + serial conflict tail
                    for (const auto &[g_val, ci] : order) {
                        if (config.gain_cutoff_fraction > 0.0 && remaining_theoretical_gain <= cutoff_threshold) {
                            break;
                        }
                        const auto &cand = all_candidates[ci];
                        remaining_theoretical_gain -= g_val;

                        const partition_t A = cand.from;
                        const partition_t C = cand.to;
                        const auto *e_ptr = t_sc[cand.tid].cand_exts.data() + cand.e_off;

                        bool conflict = (block_mod_stamp[A] == mod_epoch) || (block_mod_stamp[C] == mod_epoch);
                        if (!conflict) {
                            for (u32 ei = 0; ei < cand.e_len; ++ei) {
                                if (block_mod_stamp[e_ptr[ei].first] == mod_epoch) {
                                    conflict = true;
                                    break;
                                }
                            }
                        }

                        if (!conflict) {
                            block_mod_stamp[A] = block_mod_stamp[C] = mod_epoch;
                            last_touched[A] = last_touched[C] = touch_epoch;
                            for (u32 ei = 0; ei < cand.e_len; ++ei) {
                                const partition_t D = e_ptr[ei].first;
                                block_mod_stamp[D] = mod_epoch;
                                last_touched[D] = touch_epoch;
                            }
                            wave_batch.push_back(static_cast<u32>(ci));
                        } else {
                            block_mod_stamp[A] = block_mod_stamp[C] = mod_epoch;
                            conflict_queue.push_back(static_cast<u32>(ci));
                        }
                    }

                    // Execute conflict-free wave in parallel (disjoint {A, C} U ext -> 100% thread-safe)
                    const size_t wb_sz = wave_batch.size();
                    n_moves += wb_sz;
                    #pragma omp parallel for schedule(dynamic, 64) num_threads(n_threads) if(wb_sz >= 512 && n_threads > 1)
                    for (size_t wi = 0; wi < wb_sz; ++wi) {
                        const auto &cand = all_candidates[wave_batch[wi]];
                        const partition_t A = cand.from;
                        const partition_t C = cand.to;
                        const vertex_t *v_ptr = t_sc[cand.tid].cand_verts.data() + cand.v_off;
                        const auto *e_ptr = t_sc[cand.tid].cand_exts.data() + cand.e_off;
                        for (u32 vi = 0; vi < cand.v_len; ++vi) {
                            const vertex_t u = v_ptr[vi];
                            apply_move(g, bv_manager, p_manager, u, g.v_weight(u), A, C);
                        }
                        quotient.apply_group_move(A, C, e_ptr, cand.e_len, cand.weight_to_from);
                    }

                    // Fast two-pointer exact delta recheck on read-only quotient.neighbors_const (ext is sorted by D)
                    auto recheck_delta = [&](const partition_t A, const partition_t C,
                                             const std::pair<partition_t, weight_t> *e_ptr, const u32 e_len,
                                             const weight_t w_to_A) -> f64 {
                        partition_t ax, ay, cx, cy;
                        grid_xy(A, ax, ay);
                        grid_xy(C, cx, cy);
                        const auto &row_A = quotient.neighbors_const(A);
                        const auto &row_C = quotient.neighbors_const(C);
                        const size_t ra_sz = row_A.size(), rc_sz = row_C.size();
                        size_t ra_i = 0, rc_i = 0;
                        f64 delta = 0.0;
                        bool pair_A_C_removed = false;
                        bool c_in_ext = false;
                        for (u32 ei = 0; ei < e_len; ++ei) {
                            const partition_t D = e_ptr[ei].first;
                            const weight_t w = e_ptr[ei].second;
                            partition_t dx, dy;
                            grid_xy(D, dx, dy);
                            const f64 h_ad = grid_dist(ax, ay, dx, dy);
                            while (ra_i < ra_sz && row_A[ra_i].target < D) { ++ra_i; }
                            const weight_t w_A_D = (ra_i < ra_sz && row_A[ra_i].target == D) ? row_A[ra_i].weight : 0;
                            if (w_A_D > 0 && w_A_D == w) {
                                delta += alpha_end + alpha_link * h_ad;
                                if (D == C) { pair_A_C_removed = true; }
                            }
                            if (D == C) {
                                c_in_ext = true;
                                delta += (beta_end + beta_link * h_ad) * static_cast<f64>(w);
                            } else {
                                while (rc_i < rc_sz && row_C[rc_i].target < D) { ++rc_i; }
                                const f64 h_cd = grid_dist(cx, cy, dx, dy);
                                if (rc_i >= rc_sz || row_C[rc_i].target != D) {
                                    delta -= alpha_end + alpha_link * h_cd;
                                }
                                delta += beta_link * static_cast<f64>(w) * (h_ad - h_cd);
                            }
                        }
                        if (w_to_A > 0) {
                            const f64 h_ca = grid_dist(cx, cy, ax, ay);
                            const f64 w = static_cast<f64>(w_to_A);
                            const bool has_C_A = c_in_ext ? true : (quotient.weight_const(C, A) > 0);
                            if (!has_C_A || pair_A_C_removed) { delta -= alpha_end + alpha_link * h_ca; }
                            delta -= (beta_end + beta_link * h_ca) * w;
                        }
                        return delta;
                    };

                    // Multi-wave parallel recheck + commit for conflicting candidates (up to 3 additional waves)
                    std::vector<char> cq_valid;
                    std::vector<u32> next_cq;
                    for (int wave = 0; wave < 3 && conflict_queue.size() >= 1024 && n_threads > 1; ++wave) {
                        const size_t cq_sz = conflict_queue.size();
                        cq_valid.assign(cq_sz, 0);
                        #pragma omp parallel for schedule(dynamic, 64) num_threads(n_threads)
                        for (size_t qi = 0; qi < cq_sz; ++qi) {
                            const auto &cand = all_candidates[conflict_queue[qi]];
                            const partition_t A = cand.from;
                            const partition_t C = cand.to;
                            if (p_manager.bweights[A] - cand.group_weight < p_manager.get_lmin(A)) { continue; }
                            if (p_manager.bweights[C] + cand.group_weight > p_manager.get_lmax(C)) { continue; }
                            const vertex_t *v_ptr = t_sc[cand.tid].cand_verts.data() + cand.v_off;
                            bool ok = true;
                            for (u32 vi = 0; vi < cand.v_len; ++vi) {
                                if (p_manager[v_ptr[vi]] != A) { ok = false; break; }
                            }
                            if (!ok) { continue; }
                            const auto *e_ptr = t_sc[cand.tid].cand_exts.data() + cand.e_off;
                            if (recheck_delta(A, C, e_ptr, cand.e_len, cand.weight_to_from) > kMinGain) {
                                cq_valid[qi] = 1;
                            }
                        }

                        const u64 wave_epoch = ++wave_stamp_epoch;
                        wave_batch.clear();
                        next_cq.clear();
                        for (size_t qi = 0; qi < cq_sz; ++qi) {
                            if (!cq_valid[qi]) { continue; }
                            const u32 ci = conflict_queue[qi];
                            const auto &cand = all_candidates[ci];
                            const partition_t A = cand.from;
                            const partition_t C = cand.to;
                            const auto *e_ptr = t_sc[cand.tid].cand_exts.data() + cand.e_off;
                            bool conflict = (block_mod_stamp[A] == wave_epoch) || (block_mod_stamp[C] == wave_epoch);
                            if (!conflict) {
                                for (u32 ei = 0; ei < cand.e_len; ++ei) {
                                    if (block_mod_stamp[e_ptr[ei].first] == wave_epoch) { conflict = true; break; }
                                }
                            }
                            if (!conflict) {
                                block_mod_stamp[A] = block_mod_stamp[C] = wave_epoch;
                                last_touched[A] = last_touched[C] = touch_epoch;
                                for (u32 ei = 0; ei < cand.e_len; ++ei) {
                                    const partition_t D = e_ptr[ei].first;
                                    block_mod_stamp[D] = wave_epoch;
                                    last_touched[D] = touch_epoch;
                                }
                                wave_batch.push_back(ci);
                            } else {
                                block_mod_stamp[A] = block_mod_stamp[C] = wave_epoch;
                                next_cq.push_back(ci);
                            }
                        }
                        if (wave_batch.empty()) {
                            conflict_queue.swap(next_cq);
                            break;
                        }
                        const size_t w2_sz = wave_batch.size();
                        n_moves += w2_sz;
                        #pragma omp parallel for schedule(dynamic, 64) num_threads(n_threads) if(w2_sz >= 256)
                        for (size_t wi = 0; wi < w2_sz; ++wi) {
                            const auto &cand = all_candidates[wave_batch[wi]];
                            const partition_t A = cand.from;
                            const partition_t C = cand.to;
                            const vertex_t *v_ptr = t_sc[cand.tid].cand_verts.data() + cand.v_off;
                            const auto *e_ptr = t_sc[cand.tid].cand_exts.data() + cand.e_off;
                            for (u32 vi = 0; vi < cand.v_len; ++vi) {
                                const vertex_t u = v_ptr[vi];
                                apply_move(g, bv_manager, p_manager, u, g.v_weight(u), A, C);
                            }
                            quotient.apply_group_move(A, C, e_ptr, cand.e_len, cand.weight_to_from);
                        }
                        conflict_queue.swap(next_cq);
                    }

                    // Serial recheck and commit for remaining tiny conflicting tail
                    for (const u32 ci : conflict_queue) {
                        const auto &cand = all_candidates[ci];
                        const partition_t A = cand.from;
                        const partition_t C = cand.to;

                        if (p_manager.bweights[A] - cand.group_weight < p_manager.get_lmin(A)) { continue; }
                        if (p_manager.bweights[C] + cand.group_weight > p_manager.get_lmax(C)) { continue; }

                        const vertex_t *v_ptr = t_sc[cand.tid].cand_verts.data() + cand.v_off;
                        const auto *e_ptr = t_sc[cand.tid].cand_exts.data() + cand.e_off;

                        bool valid_group = true;
                        for (u32 vi = 0; vi < cand.v_len; ++vi) {
                            if (p_manager[v_ptr[vi]] != A) {
                                valid_group = false;
                                break;
                            }
                        }
                        if (!valid_group) { continue; }

                        const f64 rechecked = recheck_delta(A, C, e_ptr, cand.e_len, cand.weight_to_from);
                        if (rechecked <= kMinGain) { continue; }

                        ++n_moves;
                        for (u32 vi = 0; vi < cand.v_len; ++vi) {
                            const vertex_t u = v_ptr[vi];
                            apply_move(g, bv_manager, p_manager, u, g.v_weight(u), A, C);
                        }
                        quotient.apply_group_move(A, C, e_ptr, cand.e_len, cand.weight_to_from);
                        last_touched[A] = last_touched[C] = touch_epoch;
                        for (u32 ei = 0; ei < cand.e_len; ++ei) {
                            last_touched[e_ptr[ei].first] = touch_epoch;
                        }
                    }
                }
                for (int t = 0; t < n_threads; ++t) {
                    t_sc[t].cand_verts.clear();
                    t_sc[t].cand_exts.clear();
                }
                const f64 t_p2 = since(t_p2_start);
                const f64 t_total = since(iter_start);
                const f64 t_p1 = t_total - t_p2;
                if (n_moves > 0) { any_move = true; }
                if (config.verbose) {
                    std::cout << "[message] iter " << iter << ": total " << t_total << " ms (phase1 " << t_p1
                              << " ms, phase2 " << t_p2 << " ms), candidates " << all_candidates.size()
                              << ", committed moves " << n_moves << std::endl;
                }
            }
            }
            if (k >= 65536) { malloc_trim(0); }
        }

        template<typename DistanceOracleT>
        static void refine_sequential(graph_t &g,
                           p_manager_t &p_manager,
                           bv_manager_t &bv_manager,
                           const DistanceOracleT &d_oracle,
                           const WaverMessageRefinementConfiguration &config,
                           const f64 alpha_end,
                           const f64 beta_end,
                           const f64 alpha_link,
                           const f64 beta_link,
                           MemoryPool *pool = nullptr) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverMessageRefinement", "refine");

            const partition_t k = p_manager.get_k();

            QuotientRows quotient;
            std::vector<bool> in_group;
            std::vector<std::vector<vertex_t> > groups; // groups[i]: S_AB of the i-th quotient neighbor B of A
            std::vector<partition_t> targets; // quotient neighbors of A
            std::vector<int32_t> slot_of; // block -> index in targets, -1 if not a neighbor
            std::vector<char> group_valid; // groups[i] is built and up to date
            std::vector<u64> seen_stamp; // block was already seen for the current vertex
            u64 stamp = 0;
            weight_t min_vw = 1; // no group is lighter than this

            // Only pairs whose inputs changed are evaluated again. The evaluation of (A, B) reads the blocks A, B and
            // the quotient neighbors of B (the candidates), and the quotient weights between them and the blocks
            // adjacent to the group. A move from A0 to C0 changes the rows of A0, C0 and of the blocks adjacent to the
            // group, so those are marked as touched. A pair is evaluated again in the next iteration if A is touched,
            // or B or a neighbor of B is touched.
            std::vector<u64> last_touched; // 1 + the iteration in which the block was last touched, 0 = never
            std::vector<char> touched_prev; // touched in the previous iteration
            std::vector<char> near_touched; // the block or one of its quotient neighbors is in touched_prev

            // per-run accumulator for external neighbor weights
            std::vector<std::pair<partition_t, weight_t> > ext_neighbors;
            std::vector<weight_t> tmp_weight; // scratch: D → total group→D weight
            std::vector<char> tmp_seen; // scratch: D is in dirty
            // Terms of the delta that do not depend on the candidate, per group: for each ext_neighbors[i] the distance
            // to A and whether the group carries all of the A -> D weight; ext_slot maps a block to its entry.
            std::vector<int32_t> ext_slot;
            std::vector<f64> ext_h;
            std::vector<char> ext_removed;
            std::vector<partition_t> dirty; // blocks touched in tmp_weight

            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverMessageRefinement", "setup");
            quotient.initialize(g, p_manager, bv_manager, k);
            in_group.assign(g.n, false);
            tmp_weight.assign(k, 0);
            tmp_seen.assign(k, 0);
            ext_slot.assign(k, -1);
            slot_of.assign(k, -1);
            seen_stamp.assign(k, 0);
            last_touched.assign(k, 0);
            min_vw = 1;
            if (!g.uniform_v_weights && g.n > 0) {
                min_vw = g.v_weight(0);
                for (vertex_t u = 1; u < g.n; ++u) { min_vw = std::min(min_vw, g.v_weight(u)); }
            }
            touched_prev.assign(k, 0);
            near_touched.assign(k, 0);


            using clock = std::chrono::steady_clock;
            const auto since = [](const clock::time_point t) {
                return std::chrono::duration<f64, std::milli>(clock::now() - t).count();
            };

            bool any_move = true;
            for (u64 iter = 0; iter < config.max_iters && any_move; ++iter) {
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverMessageRefinement", "iteration");
                any_move = false;
                // statistics of the iteration (printed if config.verbose)
                u64 n_pairs = 0, n_no_move = 0, n_scans = 0, n_empty = 0, n_no_room = 0, n_evaluated = 0, n_cands = 0, n_moves = 0;
                f64 t_groups = 0.0, t_ext = 0.0, t_cands = 0.0;
                const auto iter_start = clock::now();

                // A group can only move into a block with room left. Without any, nothing can be accepted.
                bool has_slack = false;
                for (partition_t C = 0; C < k && !has_slack; ++C) {
                    has_slack = p_manager.bweights[C] < p_manager.get_lmax(C);
                }
                if (!has_slack) { break; }

                // The first iteration evaluates every pair.
                if (iter > 0) {
                    std::fill(near_touched.begin(), near_touched.end(), 0);
                    for (partition_t X = 0; X < k; ++X) {
                        touched_prev[X] = last_touched[X] >= iter; // touched in iteration iter - 1 (stored as iter)
                        if (!touched_prev[X]) { continue; }
                        near_touched[X] = 1;
                        for (const auto &he: quotient.neighbors(X)) { near_touched[he.target] = 1; }
                    }
                }


                for (partition_t A = 0; A < k; ++A) {
                    // Snapshot the neighbors: moves change the quotient graph. Both orientations of a quotient edge
                    // are visited, so the sender group of either block can move.
                    targets.clear();
                    for (const auto &he: quotient.neighbors(A)) {
                        if (iter == 0 || touched_prev[A] || near_touched[he.target]) { targets.push_back(he.target); }
                    }
                    if (targets.empty()) { continue; }

                    group_valid.assign(targets.size(), 0);
                    if (groups.size() < targets.size()) { groups.resize(targets.size()); }

                    // A necessary condition for a move of S_AB (whose weight is at least min_vw): A can lose that
                    // much, and B or a neighbor of B can take it. Most pairs fail this, so their groups are not built.
                    auto may_move = [&](const partition_t B) {
                        if (p_manager.bweights[A] - min_vw < p_manager.get_lmin(A)) { return false; }
                        if (p_manager.bweights[B] + min_vw <= p_manager.get_lmax(B)) { return true; }
                        for (const auto &he: quotient.neighbors(B)) {
                            if (he.target != A && p_manager.bweights[he.target] + min_vw <= p_manager.get_lmax(he.target)) {
                                return true;
                            }
                        }
                        return false;
                    };

                    for (size_t idx = 0; idx < targets.size(); ++idx) {
                        const partition_t B = targets[idx];
                        // Skip if pair no longer exists (prior move may have dissolved it)
                        if (quotient.weight(A, B) == 0) { continue; }
                        ++n_pairs;
                        if (!may_move(B)) { ++n_no_move; continue; }

                        // -------------------------------------------------------
                        // Collect S_AB: boundary vertices in A connecting to B. One pass over the boundary of A
                        // builds the groups of this and all later neighbors that may move; a move invalidates them.
                        // -------------------------------------------------------
                        if (!group_valid[idx]) {
                            const auto t0 = clock::now();
                            ++n_scans;
                            for (size_t i = idx; i < targets.size(); ++i) {
                                group_valid[i] = i == idx || may_move(targets[i]);
                                if (group_valid[i]) {
                                    groups[i].clear();
                                    slot_of[targets[i]] = static_cast<int32_t>(i);
                                }
                            }
                            for (const vertex_t u : bv_manager.boundary(A)) {
                                ++stamp;
                                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                                    const partition_t D = p_manager[g.edges_v[j]];
                                    if (seen_stamp[D] == stamp) { continue; }
                                    seen_stamp[D] = stamp;
                                    const int32_t slot = slot_of[D];
                                    if (slot >= 0) { groups[slot].push_back(u); }
                                }
                            }
                            for (size_t i = idx; i < targets.size(); ++i) { slot_of[targets[i]] = -1; }
                            t_groups += since(t0);
                        }
                        const std::vector<vertex_t> &group = groups[idx];
                        if (group.empty()) {
                            ++n_empty;
                            continue;
                        }
                        for (const vertex_t u: group) { in_group[u] = true; }

                        // Only S_AB (the group in A) moves here; S_BA is tried when B is the outer block.

                        // -----------------------------------------------------------
                        // Build ext_neighbors and weight_to_A for this group
                        // -----------------------------------------------------------
                        weight_t group_weight = 0;
                        weight_t weight_to_A = 0;

                        for (const vertex_t u: group) { group_weight += g.v_weight(u); }

                        // With the exact weight: is there any candidate that can take the group? Else skip the scan.
                        bool any_candidate = p_manager.bweights[A] - group_weight >= p_manager.get_lmin(A)
                                             && p_manager.bweights[B] + group_weight <= p_manager.get_lmax(B);
                        if (!any_candidate && p_manager.bweights[A] - group_weight >= p_manager.get_lmin(A)) {
                            for (const auto &he: quotient.neighbors(B)) {
                                if (he.target != A
                                    && p_manager.bweights[he.target] + group_weight <= p_manager.get_lmax(he.target)) {
                                    any_candidate = true;
                                    break;
                                }
                            }
                        }
                        if (!any_candidate) {
                            ++n_no_room;
                            for (const vertex_t u: group) { in_group[u] = false; }
                            continue;
                        }
                        ++n_evaluated;
                        const auto t_ext0 = clock::now();

                        // The weight from the group to every other block, and to the vertices of A outside the group.
                        for (size_t i = 0; i < group.size(); ++i) {
                            prefetch_ahead(g, p_manager, i, group.size(), [&](const size_t at) { return group[at]; });
                            const vertex_t u = group[i];
                            for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                                const vertex_t v = g.edges_v[j];
                                const partition_t D = p_manager[v];
                                const weight_t w = g.edge_w(j);
                                if (D == A) {
                                    if (!in_group[v]) { weight_to_A += w; }
                                    continue;
                                }
                                if (!tmp_seen[D]) {
                                    tmp_seen[D] = 1;
                                    dirty.push_back(D);
                                }
                                tmp_weight[D] += w;
                            }
                        }
                        ext_neighbors.clear();
                        for (const partition_t D: dirty) {
                            ext_neighbors.emplace_back(D, tmp_weight[D]);
                            tmp_weight[D] = 0;
                            tmp_seen[D] = 0;
                        }
                        dirty.clear();
                        f64 removal_gain = 0.0; // pairs A -> D that vanish with the group, whatever the candidate
                        f64 hop_base = 0.0; // beta_link * w * h(A, D) over all D
                        ext_h.resize(ext_neighbors.size());
                        ext_removed.resize(ext_neighbors.size());
                        for (size_t i = 0; i < ext_neighbors.size(); ++i) {
                            const auto &[D, w] = ext_neighbors[i];
                            ext_slot[D] = static_cast<int32_t>(i);
                            ext_h[i] = static_cast<f64>(d_oracle.get(A, D));
                            const weight_t w_A_D = quotient.weight(A, D);
                            ext_removed[i] = w_A_D > 0 && w_A_D == w;
                            if (ext_removed[i]) { removal_gain += alpha_end + alpha_link * ext_h[i]; }
                            hop_base += beta_link * static_cast<f64>(w) * ext_h[i];
                        }
                        t_ext += since(t_ext0);
                        const auto t_cand0 = clock::now();

                        // -----------------------------------------------------------
                        // Try candidates: B itself + all current neighbors of B +
                        // empty blocks that are closer to B than A is
                        // -----------------------------------------------------------
                        partition_t best_C = NO_ID;
                        f64 best_delta = 0.0;

                        auto try_candidate = [&](const partition_t C) {
                            if (C == A) { return; }
                            if (p_manager.bweights[C] + group_weight > p_manager.get_lmax(C)) { return; }
                            if (p_manager.bweights[A] - group_weight < p_manager.get_lmin(A)) { return; }
                            ++n_cands;
                            // the same delta as compute_group_delta, with the terms of the group taken from above
                            f64 d = removal_gain + hop_base;
                            bool pair_A_C_removed = false;
                            const int32_t c_slot = ext_slot[C];
                            if (c_slot >= 0) {
                                d += beta_end * static_cast<f64>(ext_neighbors[c_slot].second);
                                pair_A_C_removed = ext_removed[c_slot];
                            }
                            for (const auto &[D, w]: ext_neighbors) {
                                if (D == C) { continue; }
                                const f64 h = static_cast<f64>(d_oracle.get(C, D));
                                if (quotient.weight(C, D) == 0) { d -= alpha_end + alpha_link * h; }
                                d -= beta_link * static_cast<f64>(w) * h;
                            }
                            if (weight_to_A > 0) {
                                const f64 h = static_cast<f64>(d_oracle.get(C, A));
                                const f64 w = static_cast<f64>(weight_to_A);
                                if (quotient.weight(C, A) == 0 || pair_A_C_removed) { d -= alpha_end + alpha_link * h; }
                                d -= beta_end * w + beta_link * w * h;
                            }
                            if (d > best_delta + kMinGain) {
                                best_delta = d;
                                best_C = C;
                            }
                        };

                        // the rows of the candidates are read for every external block: request them all first
                        quotient.prefetch(B);
                        for (const auto &he: quotient.neighbors(B)) { quotient.prefetch(he.target); }
                        try_candidate(B); // move senders INTO the receiver block
                        for (const auto &he: quotient.neighbors(B)) {
                            try_candidate(he.target);
                        }

                        t_cands += since(t_cand0);
                        for (const auto &[D, w]: ext_neighbors) { ext_slot[D] = -1; }

                        // -----------------------------------------------------------
                        // Apply best move
                        // -----------------------------------------------------------
                        if (best_C != NO_ID) {
                            ++n_moves;
                            for (const vertex_t u: group) {
                                apply_move(g, bv_manager, p_manager, u, g.v_weight(u), A, best_C);
                            }
                            quotient.apply_group_move(A, best_C, ext_neighbors, weight_to_A);
                            last_touched[A] = last_touched[best_C] = iter + 1;
                            for (const auto &[D, w_group_to_D]: ext_neighbors) { last_touched[D] = iter + 1; }
                            any_move = true;
                            // The groups of the other neighbors keep their vertices, except the ones that moved. Only
                            // the group towards best_C gains vertices (their edges to the moved ones are cut now).
                            for (size_t i = idx + 1; i < targets.size(); ++i) {
                                if (!group_valid[i]) { continue; }
                                if (targets[i] == best_C) { group_valid[i] = 0; continue; }
                                std::vector<vertex_t> &other = groups[i];
                                other.erase(std::remove_if(other.begin(), other.end(),
                                                           [&](const vertex_t u) { return p_manager[u] != A; }),
                                            other.end());
                            }
                        }

                        for (vertex_t u: group) { in_group[u] = false; }
                    }
                }

                if (config.verbose) {
                    std::cout << "[message] iter " << iter << ": " << since(iter_start) << " ms, pairs " << n_pairs
                              << " (no room for any group " << n_no_move << ", group scans " << n_scans
                              << " " << t_groups << " ms, empty " << n_empty << ", no candidate " << n_no_room
                              << ", evaluated " << n_evaluated << ": edge scan " << t_ext << " ms, " << n_cands
                              << " candidates " << t_cands << " ms), moves " << n_moves << std::endl;
                }
            }
        }
    };
} // namespace HeiProMap

#endif //HEIPROMAP_WAVER_MESSAGE_REFINEMENT_H
