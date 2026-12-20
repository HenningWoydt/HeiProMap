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

// Swap refinement (Waver). Every block is tried against the blocks within a Manhattan radius on the PE grid, and the
// best strictly improving swap of the two blocks' contents is applied; rounds repeat until no swap improves. Optionally the
// neighborhoods of the block's communication partners are searched too. Changes the PE labels (p_manager only). Options:
// --swap-radius, --swap-extended-neighborhood.


#ifndef HEIPROMAP_WAVER_SWAP_REFINEMENT_H
#define HEIPROMAP_WAVER_SWAP_REFINEMENT_H

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
#include <malloc.h>
#include <omp.h>

#include "../definitions.h"
#include "../datastructures/csr_graph.h"
#include "../datastructures/partition_manager.h"
#include "../distance_oracles/grid_distance_oracle.h"
#include "../utility/aligned_array.h"
#include "../utility/grid_utils.h"
#include "../utility/memory_pool.h"
#include "../utility/profiler.h"
#include "waver_candidate_sort.h"

namespace HeiProMap {

    // Hyperparameters of the swap refinement (and of the vertex-move variant): every block is tried against the
    // blocks within a Manhattan radius on the PE grid, and the best strictly improving swap is applied.
    class WaverSwapRefinementConfiguration {
    public:
        explicit WaverSwapRefinementConfiguration(std::string t_name) : name(std::move(t_name)) {}

        std::string name;
        bool enabled = false;
        // The swaps are tried in three stages, each up to its maximum number of swaps (0: the stage is skipped): all PEs
        // (the contents of two PEs are exchanged), then all sender groups (a group of each of two PEs), then all
        // vertices (a vertex of each of two PEs).
        u64 max_pe_swaps = std::numeric_limits<u64>::max();
        u64 max_group_swaps = 0;
        u64 max_vertex_swaps = 0;
        u64 radius = 1;          // neighborhood radius around a block (1 = direct neighbors)
        bool extended = false;   // also consider the neighborhoods of the block's communication partners
        u64 max_rounds = 100;    // rounds over all blocks; stops earlier once a round finds no improvement
        f64 min_gain = 1e-6;     // a swap/move must improve the cost by more than this
        u64 threads = 1;         // number of worker threads for parallel two-phase refinement
    };

    // An entry of the quotient row of a block: a block it has edges to, that block's grid position (x, y), and the cost
    // of one hop of their message.
    struct WaverSwapQEntry {
        partition_t block;
        int32_t x;
        int32_t y;
        f64 cost;
    };

    // The thread-local scratch for building the quotient rows: summed edge weight per block, its stamp, and the blocks
    // touched for the current row.
    struct WaverSwapQuotScratch {
        AlignedArray<f64> weight;
        AlignedArray<u32> stamp;
        std::vector<partition_t> touched;
        explicit WaverSwapQuotScratch(MemoryPool *p) : weight(p), stamp(p) {}
    };

    // A swap of the contents of blocks p and q, and its gain (cost before minus cost after).
    struct WaverSwapCandidate {
        partition_t p;
        partition_t q;
        f64 gain;
    };

    // The thread-local scratch of swap refinement: the candidate partners of a block, their seen flags, and the swaps
    // found.
    struct WaverSwapScratch {
        std::vector<partition_t> nbrs;
        AlignedArray<u8> seen;
        std::vector<WaverSwapCandidate> candidates;
        explicit WaverSwapScratch(MemoryPool *p) : seen(p) {}
    };

    // Orders the swaps by highest gain first; ties broken by (p, q), p unique per candidate: (p, q) and (q, p) have
    // equal gain, and the thread schedule of phase 1 decides their order otherwise.
    struct WaverSwapCandidateOrder {
        bool operator()(const WaverSwapCandidate &a, const WaverSwapCandidate &b) const {
            if (a.gain != b.gain) { return a.gain > b.gain; }
            if (a.p != b.p) { return a.p < b.p; }
            return a.q < b.q;
        }
    };

    class WaverSwapRefinement {
        using graph_t     = CSRGraph;
        using p_manager_t = PartitionManager;

        graph_t &g;
        p_manager_t &p_manager;
        const WaverSwapRefinementConfiguration &config;
        const f64 alpha_link;
        const f64 beta_link;
        MemoryPool *pool;
        const size_t W;
        const GridIndex grid;
        const size_t H;
        const partition_t k;
        const int n_threads;

        // Track non-empty blocks and block permutation (orig_of[cur_blk] = orig_blk) instead of
        // keeping 862k blk_verts vectors alive and relabeling vertices on every swap.
        std::vector<u8> blk_nonempty;
        std::vector<partition_t> orig_of;

        // The quotient graph: for every block the other blocks it has edges to, with the cost of one hop of that
        // message (alpha_link + beta_link * the weight of the edges between the two blocks; the cost of a message is
        // linear in its distance). Swapping the contents of p and q only changes the distance of their messages to
        // third blocks, so the gain of a swap is computed from the two lists instead of from the vertices.
        std::vector<std::vector<WaverSwapQEntry>> quot;

        std::vector<WaverSwapScratch> t_sc;
        AlignedArray<char> swapped;

        // Exact dirty tracking: only re-evaluate blocks whose own quotient row or a candidate's
        // quotient row changed in the previous round.
        std::vector<u8> quot_changed;
        std::vector<u8> near_changed;
        std::vector<partition_t> changed_list;
        std::vector<partition_t> partner;
        std::vector<std::pair<partition_t, partition_t>> committed_swaps;

    public:
        static void swap_refine(graph_t              &g,
                                p_manager_t          &p_manager,
                                const GridDistanceOracle &d_oracle,
                                const WaverSwapRefinementConfiguration &config,
                                f64                   alpha_end,
                                f64                   beta_end,
                                f64                   alpha_link,
                                f64                   beta_link,
                                MemoryPool           *pool = nullptr) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSwapRefinement", "swap_refine");
            {
                WaverSwapRefinement refinement(g, p_manager, d_oracle, config, alpha_link, beta_link, pool);
                refinement.run();
            }
            malloc_trim(0);
        }

    private:
        WaverSwapRefinement(graph_t &t_g, p_manager_t &t_p_manager, const GridDistanceOracle &d_oracle,
                            const WaverSwapRefinementConfiguration &t_config, const f64 t_alpha_link,
                            const f64 t_beta_link, MemoryPool *t_pool)
            : g(t_g), p_manager(t_p_manager), config(t_config), alpha_link(t_alpha_link), beta_link(t_beta_link),
              pool(t_pool), W(static_cast<size_t>(d_oracle.current_W())), grid(W),
              H((t_p_manager.get_k() + W - 1) / W), k(t_p_manager.get_k()),
              n_threads(std::max(1, static_cast<int>(t_config.threads))), blk_nonempty(k, 0), orig_of(k), quot(k),
              swapped(t_pool) {
            #pragma omp parallel for schedule(static) num_threads(n_threads) if(k >= 4096)
            for (partition_t p = 0; p < k; ++p) { orig_of[p] = p; }
        }

        // Adds the blocks within config.radius (Manhattan) of center on the grid, except skip_p and those already seen,
        // to nbrs and marks them as seen.
        void add_grid_nbrs(const partition_t center, const partition_t skip_p, std::vector<partition_t> &nbrs,
                           AlignedArray<u8> &seen) const {
            size_t cx, cy;
            grid.xy(center, cx, cy);
            if (config.radius == 1) {
                if (cx + 1 < W) try_add(center + 1, skip_p, nbrs, seen);
                if (cx > 0)     try_add(center - 1, skip_p, nbrs, seen);
                if (cy + 1 < H) try_add(center + W, skip_p, nbrs, seen);
                if (cy > 0)     try_add(center - W, skip_p, nbrs, seen);
                return;
            }
            for (size_t dy = 0; dy <= config.radius; ++dy) {
                const size_t dx_max = config.radius - dy;
                for (size_t dx = 0; dx <= dx_max; ++dx) {
                    if (dx == 0 && dy == 0) continue;
                    size_t coords[4][2];
                    size_t n_coords = 0;
                    if (cx + dx < W && cy + dy < H) coords[n_coords][0] = cx + dx, coords[n_coords][1] = cy + dy, n_coords++;
                    if (dx > 0 && cx >= dx && cy + dy < H) coords[n_coords][0] = cx - dx, coords[n_coords][1] = cy + dy, n_coords++;
                    if (dy > 0 && cx + dx < W && cy >= dy) coords[n_coords][0] = cx + dx, coords[n_coords][1] = cy - dy, n_coords++;
                    if (dx > 0 && dy > 0 && cx >= dx && cy >= dy) coords[n_coords][0] = cx - dx, coords[n_coords][1] = cy - dy, n_coords++;
                    if (dx == 0 && cy + dy < H) { coords[0][0] = cx; coords[0][1] = cy + dy; n_coords = 1; }
                    if (dx == 0 && dy > 0 && cy >= dy) { coords[n_coords][0] = cx; coords[n_coords][1] = cy - dy; n_coords++; }
                    for (size_t c = 0; c < n_coords; ++c) {
                        partition_t q = static_cast<partition_t>(coords[c][1] * W + coords[c][0]);
                        if (q < k && q != skip_p && !seen[q]) {
                            seen[q] = 1;
                            nbrs.push_back(q);
                        }
                    }
                }
            }
        }

        // Adds block q to nbrs (and marks it as seen) if it exists, is not skip_p and was not seen yet.
        void try_add(const partition_t q, const partition_t skip_p, std::vector<partition_t> &nbrs,
                     AlignedArray<u8> &seen) const {
            if (q < k && q != skip_p && !seen[q]) {
                seen[q] = 1;
                nbrs.push_back(q);
            }
        }

        // The swap partners of block p into nbrs: the blocks within the radius of p and, if extended, of each block p
        // has edges to. seen is all zero before and after.
        void get_candidates(const partition_t p, std::vector<partition_t> &nbrs, AlignedArray<u8> &seen) const {
            nbrs.clear();
            add_grid_nbrs(p, p, nbrs, seen);
            if (config.extended) {
                for (const WaverSwapQEntry &e : quot[p]) {
                    add_grid_nbrs(e.block, p, nbrs, seen);
                }
            }
            for (const partition_t q : nbrs) seen[q] = 0;
        }

        // cost before minus cost after of exchanging the contents of the blocks p and q
        f64 swap_gain(const partition_t p, const int32_t px, const int32_t py, const partition_t q) const {
            int32_t qx, qy;
            grid.xy(q, qx, qy);
            f64 gain = 0.0;
            for (const WaverSwapQEntry &e : quot[p]) {
                if (e.block == q) continue;
                const int32_t dp = std::abs(px - e.x) + std::abs(py - e.y);
                const int32_t dq = std::abs(qx - e.x) + std::abs(qy - e.y);
                gain += static_cast<f64>(dp - dq) * e.cost;
            }
            for (const WaverSwapQEntry &e : quot[q]) {
                if (e.block == p) continue;
                const int32_t dq = std::abs(qx - e.x) + std::abs(qy - e.y);
                const int32_t dp = std::abs(px - e.x) + std::abs(py - e.y);
                gain += static_cast<f64>(dq - dp) * e.cost;
            }
            return gain;
        }

        // Adds block b to changed_list once (marked in quot_changed).
        void mark_changed(const partition_t b) {
            if (!quot_changed[b]) {
                quot_changed[b] = 1;
                changed_list.push_back(b);
            }
        }

        // The quotient rows quot of all blocks (and blk_nonempty), from a temporary flat CSR of the vertices per block
        // that is freed right after.
        void build_quotient() {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSwapRefinement", "csr_quot");
            std::vector<size_t> csr_off(k + 1, 0);
            std::vector<vertex_t> csr_verts(g.n);
            block_vertices(csr_off, csr_verts);
            quotient_rows(csr_off, csr_verts);
        }

        // The vertices of every block p as csr_verts[csr_off[p] .. csr_off[p + 1]) (in parallel, by per-thread counts),
        // and whether the block is non-empty.
        void block_vertices(std::vector<size_t> &csr_off, std::vector<vertex_t> &csr_verts) {
            std::vector<std::vector<size_t>> t_cnt(n_threads, std::vector<size_t>(k, 0));
            #pragma omp parallel num_threads(n_threads)
            {
                const int tid = omp_get_thread_num();
                auto &lc = t_cnt[tid];
                #pragma omp for schedule(static)
                for (vertex_t u = 0; u < g.n; ++u) {
                    ++lc[p_manager.partition[u]];
                }
            }
            for (partition_t p = 0; p < k; ++p) {
                size_t sum = 0;
                for (int t = 0; t < n_threads; ++t) {
                    const size_t c = t_cnt[t][p];
                    t_cnt[t][p] = csr_off[p] + sum;
                    sum += c;
                }
                csr_off[p + 1] = csr_off[p] + sum;
                blk_nonempty[p] = (sum > 0) ? 1 : 0;
            }
            #pragma omp parallel num_threads(n_threads)
            {
                const int tid = omp_get_thread_num();
                auto &lo = t_cnt[tid];
                #pragma omp for schedule(static)
                for (vertex_t u = 0; u < g.n; ++u) {
                    csr_verts[lo[p_manager.partition[u]]++] = u;
                }
            }
            t_cnt.clear();
            t_cnt.shrink_to_fit();
        }

        // The quotient row of every non-empty block: the blocks its vertices have edges to, with the cost of one hop.
        void quotient_rows(const std::vector<size_t> &csr_off, const std::vector<vertex_t> &csr_verts) {
            std::vector<WaverSwapQuotScratch> q_sc;
            q_sc.reserve(n_threads);
            for (int t = 0; t < n_threads; ++t) {
                q_sc.emplace_back(pool);
                q_sc.back().weight.initialize(k, 0.0);
                q_sc.back().stamp.initialize(k, 0);
            }

            #pragma omp parallel for schedule(dynamic, 64) num_threads(n_threads)
            for (partition_t p = 0; p < k; ++p) {
                const size_t b_beg = csr_off[p], b_end = csr_off[p + 1];
                if (b_beg == b_end) continue;
                const int tid = omp_get_thread_num();
                auto &sc = q_sc[tid];
                const u32 cur_stamp = static_cast<u32>(p + 1);

                for (size_t idx = b_beg; idx < b_end; ++idx) {
                    const vertex_t u = csr_verts[idx];
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const partition_t nb = p_manager.partition[g.edges_v[j]];
                        if (nb == p) continue;
                        if (sc.stamp[nb] != cur_stamp) {
                            sc.stamp[nb] = cur_stamp;
                            sc.weight[nb] = 0.0;
                            sc.touched.push_back(nb);
                        }
                        sc.weight[nb] += static_cast<f64>(g.edge_w(j));
                    }
                }
                quot[p].reserve(sc.touched.size());
                for (const partition_t nb : sc.touched) {
                    quot[p].push_back({nb, static_cast<int32_t>(nb % W), static_cast<int32_t>(nb / W),
                                       alpha_link + beta_link * sc.weight[nb]});
                }
                sc.touched.clear();
            }
            for (int t = 0; t < n_threads; ++t) {
                q_sc[t].weight.free_memory();
                q_sc[t].stamp.free_memory();
            }
        }

        // The thread-local scratch, the swapped flags and the dirty tracking (all blocks changed) for the rounds.
        void init_scratch() {
            t_sc.reserve(n_threads);
            for (int t = 0; t < n_threads; ++t) {
                t_sc.emplace_back(pool);
                t_sc.back().seen.initialize(k, 0);
            }

            swapped.initialize(k, 0);

            quot_changed.assign(k, 1);
            near_changed.assign(k, 1);
            partner.assign(k, 0);
        }

        // Marks the blocks within the radius of every block in changed_list (changed in the previous round) in
        // near_changed.
        void mark_near_changed() {
            std::fill(near_changed.begin(), near_changed.end(), 0);
            #pragma omp parallel for schedule(static) num_threads(n_threads) if(changed_list.size() >= 1024)
            for (size_t ci = 0; ci < changed_list.size(); ++ci) {
                const partition_t y = changed_list[ci];
                size_t cx, cy;
                grid.xy(y, cx, cy);
                if (config.radius == 1) {
                    if (cx + 1 < W && y + 1 < k) near_changed[y + 1] = 1;
                    if (cx > 0)                  near_changed[y - 1] = 1;
                    if (cy + 1 < H && y + W < k) near_changed[y + W] = 1;
                    if (cy > 0)                  near_changed[y - W] = 1;
                } else {
                    for (size_t dy = 0; dy <= config.radius; ++dy) {
                        const size_t dx_max = config.radius - dy;
                        for (size_t dx = 0; dx <= dx_max; ++dx) {
                            if (dx == 0 && dy == 0) continue;
                            if (cx + dx < W && cy + dy < H) { const partition_t z = (cy + dy) * W + (cx + dx); if (z < k) near_changed[z] = 1; }
                            if (dx > 0 && cx >= dx && cy + dy < H) { const partition_t z = (cy + dy) * W + (cx - dx); if (z < k) near_changed[z] = 1; }
                            if (dy > 0 && cx + dx < W && cy >= dy) { const partition_t z = (cy - dy) * W + (cx + dx); if (z < k) near_changed[z] = 1; }
                            if (dx > 0 && dy > 0 && cx >= dx && cy >= dy) { const partition_t z = (cy - dy) * W + (cx - dx); if (z < k) near_changed[z] = 1; }
                        }
                    }
                }
            }
        }

        // Phase 1: the best swap of every active block, into the thread-local candidate lists (in parallel).
        void speculate(const size_t round) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSwapRefinement", "phase1");
            #pragma omp parallel for schedule(dynamic, 64) num_threads(n_threads)
            for (partition_t p = 0; p < k; ++p) {
                if (!block_active(p, round)) continue;
                best_swap(p, t_sc[omp_get_thread_num()]);
            }
        }

        // Whether block p is non-empty and, after the first round, its own quotient row changed or a block near it (or,
        // if extended, near one of its partners) changed.
        bool block_active(const partition_t p, const size_t round) const {
            if (!blk_nonempty[p]) return false;
            if (round > 0 && !quot_changed[p] && !near_changed[p]) {
                bool ext_hit = false;
                if (config.extended) {
                    for (const WaverSwapQEntry &e : quot[p]) {
                        if (near_changed[e.block]) { ext_hit = true; break; }
                    }
                }
                if (!ext_hit) return false;
            }
            return true;
        }

        // The swap of block p with the highest gain (above min_gain) among its candidate partners; appended to
        // sc.candidates if there is one.
        void best_swap(const partition_t p, WaverSwapScratch &sc) const {
            get_candidates(p, sc.nbrs, sc.seen);

            int32_t px, py;
            grid.xy(p, px, py);
            partition_t best_q = NO_ID;
            f64 best_gain = config.min_gain;

            for (const partition_t q : sc.nbrs) {
                if (!blk_nonempty[q]) continue;
                if (!swap_fits(p, q)) continue;

                const f64 gain = swap_gain(p, px, py, q);
                if (gain > best_gain) {
                    best_gain = gain;
                    best_q = q;
                }
            }

            if (best_q != NO_ID) {
                sc.candidates.push_back({p, best_q, best_gain});
            }
        }

        // Whether blocks p and q can exchange their contents: each block takes the weight of the other: within its
        // upper limit, and not below its lower limit unless it is not lower than before.
        bool swap_fits(const partition_t p, const partition_t q) const {
            const weight_t wp = p_manager.bweights[p];
            const weight_t wq = p_manager.bweights[q];
            if (wq > p_manager.get_lmax(p) || wp > p_manager.get_lmax(q)) return false;
            if ((wq < p_manager.get_lmin(p) && wq < wp) || (wp < p_manager.get_lmin(q) && wp < wq)) return false;
            return true;
        }

        // Greedily commits the candidates (best first) whose blocks were not swapped yet in this round and still fit,
        // up to max_pe_swaps in total (total_swaps so far); each in O(1) via the permutation table. Returns the number
        // of swaps.
        size_t commit_swaps(const std::vector<WaverSwapCandidate> &all_candidates, const size_t total_swaps,
                            const size_t round) {
            std::fill_n(swapped.data(), k, 0);
            if (round == 0) {
                std::fill(quot_changed.begin(), quot_changed.end(), 0);
            } else {
                for (const partition_t y : changed_list) quot_changed[y] = 0;
            }
            changed_list.clear();
            committed_swaps.clear();

            size_t swaps = 0;
            for (const auto &cand : all_candidates) {
                if (total_swaps + swaps >= config.max_pe_swaps) break;

                const partition_t p = cand.p;
                const partition_t q = cand.q;

                // If either p or q was already involved in a swap this round, skip to prevent conflict
                if (swapped[p] || swapped[q]) continue;

                // Verify capacity bounds remain satisfied
                if (!swap_fits(p, q)) continue;

                // Commit swap between p and q in O(1) via permutation table
                std::swap(p_manager.bweights[p], p_manager.bweights[q]);
                std::swap(blk_nonempty[p], blk_nonempty[q]);
                std::swap(orig_of[p], orig_of[q]);
                std::swap(quot[p], quot[q]);

                swapped[p] = 1;
                swapped[q] = 1;
                partner[p] = q;
                partner[q] = p;
                committed_swaps.emplace_back(p, q);
                swaps++;
            }
            return swaps;
        }

        // Marks every block whose quotient row contains a swapped block (in changed_list, exact, zero duplicates) and
        // applies the disjoint swap involution to those rows in parallel.
        void update_quotient_rows() {
            for (const auto &[p, q] : committed_swaps) {
                mark_changed(p);
                mark_changed(q);
                for (const WaverSwapQEntry &e : quot[p]) {
                    if (!swapped[e.block]) { mark_changed(e.block); }
                }
                for (const WaverSwapQEntry &e : quot[q]) {
                    if (!swapped[e.block]) { mark_changed(e.block); }
                }
            }
            #pragma omp parallel for schedule(static) num_threads(n_threads) if(changed_list.size() >= 2048)
            for (size_t ci = 0; ci < changed_list.size(); ++ci) {
                const partition_t b = changed_list[ci];
                for (WaverSwapQEntry &e : quot[b]) {
                    if (swapped[e.block]) {
                        const partition_t nb = partner[e.block];
                        e.block = nb;
                        grid.xy(nb, e.x, e.y);
                    }
                }
            }
        }

        // Relabels the vertices from their original block to the block it was swapped to (orig_of inverted).
        void relabel_partition() {
            std::vector<partition_t> inv_perm(k);
            #pragma omp parallel for schedule(static) num_threads(n_threads) if(k >= 4096)
            for (partition_t p = 0; p < k; ++p) { inv_perm[orig_of[p]] = p; }
            #pragma omp parallel for schedule(static) num_threads(n_threads) if(g.n >= 16384)
            for (vertex_t u = 0; u < g.n; ++u) {
                p_manager.partition[u] = inv_perm[p_manager.partition[u]];
            }
        }

        void run() {
            build_quotient();
            init_scratch();

            const size_t max_rounds = config.max_rounds;
            size_t total_swaps = 0;
            bool progress = true;
            size_t round = 0;

            while (progress && round < max_rounds && total_swaps < config.max_pe_swaps) {
                if (round > 0) {
                    mark_near_changed();
                }

                for (int t = 0; t < n_threads; ++t) {
                    t_sc[t].candidates.clear();
                }

                speculate(round);

                // Phase 2: Parallel per-thread sort + merge, conflict check, and batched quotient update
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSwapRefinement", "phase2");
                size_t total_cands = 0;
                for (int t = 0; t < n_threads; ++t) total_cands += t_sc[t].candidates.size();
                if (total_cands == 0) break;

                std::vector<WaverSwapCandidate> all_candidates;
                waver_sort_candidates(t_sc, n_threads, total_cands, all_candidates, WaverSwapCandidateOrder());

                const size_t swaps = commit_swaps(all_candidates, total_swaps, round);
                progress = swaps > 0;
                if (swaps > 0) {
                    update_quotient_rows();
                }

                total_swaps += swaps;
                round++;
            }

            if (total_swaps > 0) {
                relabel_partition();
            }

            for (int t = 0; t < n_threads; ++t) {
                t_sc[t].seen.free_memory();
            }
            swapped.free_memory();
        }
    };

} // namespace HeiProMap

#endif //HEIPROMAP_WAVER_SWAP_REFINEMENT_H
