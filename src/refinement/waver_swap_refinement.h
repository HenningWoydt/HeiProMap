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
// neighborhoods of the block's communication partners are searched too. A vertex-move variant (vertex_move_refine) moves
// single vertices between blocks instead. Changes the PE labels (p_manager only). Options: --swap-radius,
// --swap-extended-neighborhood.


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
#include "../utility/aligned_array.h"
#include "../utility/memory_pool.h"
#include "../utility/profiler.h"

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

    class WaverSwapRefinement {
        using graph_t     = CSRGraph;
        using p_manager_t = PartitionManager;

        static void add_radius_nbrs(size_t cx, size_t cy, size_t r,
                                    partition_t p, size_t W, size_t H, partition_t k,
                                    std::vector<partition_t> &nbrs,
                                    std::vector<bool> &seen) {
            for (size_t dy = 0; dy <= r; ++dy) {
                const size_t dx_max = r - dy;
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
                        if (q < k && q != p && !seen[q]) {
                            seen[q] = true;
                            nbrs.push_back(q);
                        }
                    }
                }
            }
        }

    public:
        template<typename DistanceOracleT>
        static void swap_refine(graph_t              &g,
                                p_manager_t          &p_manager,
                                const DistanceOracleT &d_oracle,
                                const WaverSwapRefinementConfiguration &config,
                                f64                   alpha_end,
                                f64                   beta_end,
                                f64                   alpha_link,
                                f64                   beta_link,
                                MemoryPool           *pool = nullptr) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSwapRefinement", "swap_refine");
            const size_t W = static_cast<size_t>(d_oracle.current_W());
            const size_t H = (p_manager.get_k() + W - 1) / W;
            const partition_t k = p_manager.get_k();
            const int n_threads = std::max(1, static_cast<int>(config.threads));

            {
            // Track non-empty blocks and block permutation (orig_of[cur_blk] = orig_blk) instead of
            // keeping 862k blk_verts vectors alive and relabeling vertices on every swap.
            std::vector<u8> blk_nonempty(k, 0);
            std::vector<partition_t> orig_of(k);
            #pragma omp parallel for schedule(static) num_threads(n_threads) if(k >= 4096)
            for (partition_t p = 0; p < k; ++p) { orig_of[p] = p; }

            // The quotient graph: for every block the other blocks it has edges to, with the cost of one hop of that
            // message (alpha_link + beta_link * the weight of the edges between the two blocks; the cost of a message is
            // linear in its distance). Swapping the contents of p and q only changes the distance of their messages to
            // third blocks, so the gain of a swap is computed from the two lists instead of from the vertices.
            struct QEntry { partition_t block; int32_t x; int32_t y; f64 cost; };
            std::vector<std::vector<QEntry>> quot(k);
            {
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSwapRefinement", "csr_quot");
                // Build temporary parallel flat CSR of vertices per block, construct quot, then free CSR immediately.
                std::vector<size_t> csr_off(k + 1, 0);
                std::vector<vertex_t> csr_verts(g.n);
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

                struct QuotThreadScratch {
                    AlignedArray<f64> weight;
                    AlignedArray<u32> stamp;
                    std::vector<partition_t> touched;
                    explicit QuotThreadScratch(MemoryPool *p) : weight(p), stamp(p) {}
                };
                std::vector<QuotThreadScratch> q_sc;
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

            auto add_grid_nbrs = [&](partition_t center, partition_t skip_p,
                                     std::vector<partition_t> &nbrs, AlignedArray<u8> &seen) {
                const size_t cx = center % W, cy = center / W;
                if (config.radius == 1) {
                    auto try_q = [&](partition_t q) {
                        if (q < k && q != skip_p && !seen[q]) {
                            seen[q] = 1;
                            nbrs.push_back(q);
                        }
                    };
                    if (cx + 1 < W) try_q(center + 1);
                    if (cx > 0)     try_q(center - 1);
                    if (cy + 1 < H) try_q(center + W);
                    if (cy > 0)     try_q(center - W);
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
            };

            auto get_candidates = [&](partition_t p, std::vector<partition_t> &nbrs,
                                      AlignedArray<u8> &seen) {
                nbrs.clear();
                add_grid_nbrs(p, p, nbrs, seen);
                if (config.extended) {
                    for (const QEntry &e : quot[p]) {
                        add_grid_nbrs(e.block, p, nbrs, seen);
                    }
                }
                for (const partition_t q : nbrs) seen[q] = 0;
            };

            // cost before minus cost after of exchanging the contents of the blocks p and q
            auto swap_gain = [&](partition_t p, int32_t px, int32_t py, partition_t q) -> f64 {
                const int32_t qx = static_cast<int32_t>(q % W), qy = static_cast<int32_t>(q / W);
                f64 gain = 0.0;
                for (const QEntry &e : quot[p]) {
                    if (e.block == q) continue;
                    const int32_t dp = std::abs(px - e.x) + std::abs(py - e.y);
                    const int32_t dq = std::abs(qx - e.x) + std::abs(qy - e.y);
                    gain += static_cast<f64>(dp - dq) * e.cost;
                }
                for (const QEntry &e : quot[q]) {
                    if (e.block == p) continue;
                    const int32_t dq = std::abs(qx - e.x) + std::abs(qy - e.y);
                    const int32_t dp = std::abs(px - e.x) + std::abs(py - e.y);
                    gain += static_cast<f64>(dq - dp) * e.cost;
                }
                return gain;
            };

            struct CandidateSwap {
                partition_t p;
                partition_t q;
                f64 gain;
            };

            struct ThreadScratch {
                std::vector<partition_t> nbrs;
                AlignedArray<u8> seen;
                std::vector<CandidateSwap> candidates;
                explicit ThreadScratch(MemoryPool *p) : seen(p) {}
            };
            std::vector<ThreadScratch> t_sc;
            t_sc.reserve(n_threads);
            for (int t = 0; t < n_threads; ++t) {
                t_sc.emplace_back(pool);
                t_sc.back().seen.initialize(k, 0);
            }

            AlignedArray<char> swapped(pool);
            swapped.initialize(k, 0);

            // Exact dirty tracking: only re-evaluate blocks whose own quotient row or a candidate's
            // quotient row changed in the previous round.
            std::vector<u8> quot_changed(k, 1);
            std::vector<u8> near_changed(k, 1);
            std::vector<partition_t> changed_list;
            std::vector<partition_t> partner(k, 0);
            std::vector<std::pair<partition_t, partition_t>> committed_swaps;

            const size_t max_rounds = config.max_rounds;
            size_t total_swaps = 0;
            bool progress = true;
            size_t round = 0;

            while (progress && round < max_rounds && total_swaps < config.max_pe_swaps) {
                progress = false;

                if (round > 0) {
                    std::fill(near_changed.begin(), near_changed.end(), 0);
                    #pragma omp parallel for schedule(static) num_threads(n_threads) if(changed_list.size() >= 1024)
                    for (size_t ci = 0; ci < changed_list.size(); ++ci) {
                        const partition_t y = changed_list[ci];
                        const size_t cy = y / W, cx = y % W;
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

                for (int t = 0; t < n_threads; ++t) {
                    t_sc[t].candidates.clear();
                }

                // Phase 1: Parallel speculative exploration across active blocks
                {
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSwapRefinement", "phase1");
                #pragma omp parallel for schedule(dynamic, 64) num_threads(n_threads)
                for (partition_t p = 0; p < k; ++p) {
                    if (!blk_nonempty[p]) continue;
                    if (round > 0 && !quot_changed[p] && !near_changed[p]) {
                        bool ext_hit = false;
                        if (config.extended) {
                            for (const QEntry &e : quot[p]) {
                                if (near_changed[e.block]) { ext_hit = true; break; }
                            }
                        }
                        if (!ext_hit) continue;
                    }

                    const int tid = omp_get_thread_num();
                    auto &sc = t_sc[tid];

                    get_candidates(p, sc.nbrs, sc.seen);

                    const int32_t px = static_cast<int32_t>(p % W), py = static_cast<int32_t>(p / W);
                    partition_t best_q = NO_ID;
                    f64 best_gain = config.min_gain;

                    for (const partition_t q : sc.nbrs) {
                        if (!blk_nonempty[q]) continue;

                        const weight_t wp = p_manager.bweights[p];
                        const weight_t wq = p_manager.bweights[q];
                        // each block takes the weight of the other: within its upper limit, and not below its lower limit
                        // unless it is not lower than before
                        if (wq > p_manager.get_lmax(p) || wp > p_manager.get_lmax(q)) continue;
                        if ((wq < p_manager.get_lmin(p) && wq < wp) || (wp < p_manager.get_lmin(q) && wp < wq)) continue;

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
                }

                // Phase 2: Parallel per-thread sort + merge, conflict check, and batched quotient update
                HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSwapRefinement", "phase2");
                auto cmp_cand = [](const CandidateSwap &a, const CandidateSwap &b) {
                    // highest gain first; ties broken by (p, q), p unique per candidate: (p, q) and (q, p) have equal
                    // gain, and the thread schedule of phase 1 decides their order otherwise
                    if (a.gain != b.gain) { return a.gain > b.gain; }
                    if (a.p != b.p) { return a.p < b.p; }
                    return a.q < b.q;
                };
                size_t total_cands = 0;
                for (int t = 0; t < n_threads; ++t) total_cands += t_sc[t].candidates.size();
                if (total_cands == 0) break;

                std::vector<CandidateSwap> all_candidates;
                if (n_threads > 1 && total_cands >= 16384) {
                    #pragma omp parallel for schedule(static) num_threads(n_threads)
                    for (int t = 0; t < n_threads; ++t) {
                        std::sort(t_sc[t].candidates.begin(), t_sc[t].candidates.end(), cmp_cand);
                    }
                    // Parallel binary-tree merge of sorted thread lists
                    std::vector<std::vector<CandidateSwap>> cur(n_threads);
                    for (int t = 0; t < n_threads; ++t) cur[t] = std::move(t_sc[t].candidates);
                    while (cur.size() > 1) {
                        const size_t pairs = cur.size() / 2;
                        const size_t next_sz = (cur.size() + 1) / 2;
                        std::vector<std::vector<CandidateSwap>> nxt(next_sz);
                        #pragma omp parallel for schedule(static) num_threads(std::min(n_threads, static_cast<int>(pairs)))
                        for (size_t i = 0; i < pairs; ++i) {
                            nxt[i].resize(cur[2 * i].size() + cur[2 * i + 1].size());
                            std::merge(cur[2 * i].begin(), cur[2 * i].end(),
                                       cur[2 * i + 1].begin(), cur[2 * i + 1].end(),
                                       nxt[i].begin(), cmp_cand);
                        }
                        if (cur.size() % 2 == 1) { nxt[next_sz - 1] = std::move(cur.back()); }
                        cur = std::move(nxt);
                    }
                    all_candidates = std::move(cur[0]);
                } else {
                    all_candidates.reserve(total_cands);
                    for (int t = 0; t < n_threads; ++t) {
                        all_candidates.insert(all_candidates.end(),
                                              t_sc[t].candidates.begin(),
                                              t_sc[t].candidates.end());
                        t_sc[t].candidates.clear();
                    }
                    std::sort(all_candidates.begin(), all_candidates.end(), cmp_cand);
                }

                std::fill_n(swapped.data(), k, 0);
                if (round == 0) {
                    std::fill(quot_changed.begin(), quot_changed.end(), 0);
                } else {
                    for (const partition_t y : changed_list) quot_changed[y] = 0;
                }
                changed_list.clear();
                committed_swaps.clear();
                auto mark_changed = [&](const partition_t b) {
                    if (!quot_changed[b]) {
                        quot_changed[b] = 1;
                        changed_list.push_back(b);
                    }
                };

                size_t swaps = 0;
                for (const auto &cand : all_candidates) {
                    if (total_swaps + swaps >= config.max_pe_swaps) break;

                    const partition_t p = cand.p;
                    const partition_t q = cand.q;

                    // If either p or q was already involved in a swap this round, skip to prevent conflict
                    if (swapped[p] || swapped[q]) continue;

                    // Verify capacity bounds remain satisfied
                    const weight_t wp = p_manager.bweights[p];
                    const weight_t wq = p_manager.bweights[q];
                    if (wq > p_manager.get_lmax(p) || wp > p_manager.get_lmax(q)) continue;
                    if ((wq < p_manager.get_lmin(p) && wq < wp) || (wp < p_manager.get_lmin(q) && wp < wq)) continue;

                    // Commit swap between p and q in O(1) via permutation table
                    p_manager.bweights[p] = wq;
                    p_manager.bweights[q] = wp;
                    std::swap(blk_nonempty[p], blk_nonempty[q]);
                    std::swap(orig_of[p], orig_of[q]);
                    std::swap(quot[p], quot[q]);

                    swapped[p] = 1;
                    swapped[q] = 1;
                    partner[p] = q;
                    partner[q] = p;
                    committed_swaps.emplace_back(p, q);
                    swaps++;
                    progress = true;
                }

                if (swaps > 0) {
                    // Collect all blocks whose quotient row contains any swapped block (exact, zero duplicates)
                    for (const auto &[p, q] : committed_swaps) {
                        mark_changed(p);
                        mark_changed(q);
                        for (const QEntry &e : quot[p]) {
                            if (!swapped[e.block]) { mark_changed(e.block); }
                        }
                        for (const QEntry &e : quot[q]) {
                            if (!swapped[e.block]) { mark_changed(e.block); }
                        }
                    }
                    // Apply the disjoint swap involution to every affected quotient row in parallel
                    #pragma omp parallel for schedule(static) num_threads(n_threads) if(changed_list.size() >= 2048)
                    for (size_t ci = 0; ci < changed_list.size(); ++ci) {
                        const partition_t b = changed_list[ci];
                        for (QEntry &e : quot[b]) {
                            if (swapped[e.block]) {
                                const partition_t nb = partner[e.block];
                                e.block = nb;
                                e.x = static_cast<int32_t>(nb % W);
                                e.y = static_cast<int32_t>(nb / W);
                            }
                        }
                    }
                }

                total_swaps += swaps;
                round++;
            }

            if (total_swaps > 0) {
                std::vector<partition_t> inv_perm(k);
                #pragma omp parallel for schedule(static) num_threads(n_threads) if(k >= 4096)
                for (partition_t p = 0; p < k; ++p) { inv_perm[orig_of[p]] = p; }
                #pragma omp parallel for schedule(static) num_threads(n_threads) if(g.n >= 16384)
                for (vertex_t u = 0; u < g.n; ++u) {
                    p_manager.partition[u] = inv_perm[p_manager.partition[u]];
                }
            }

            for (int t = 0; t < n_threads; ++t) {
                t_sc[t].seen.free_memory();
            }
            swapped.free_memory();
            }
            malloc_trim(0);
        }

        template<typename DistanceOracleT>
        static void vertex_move_refine(graph_t              &g,
                                       p_manager_t          &p_manager,
                                       const DistanceOracleT &d_oracle,
                                       const WaverSwapRefinementConfiguration &config,
                                       f64                   alpha_end,
                                       f64                   beta_end,
                                       f64                   alpha_link,
                                       f64                   beta_link) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverSwapRefinement", "vertex_move_refine");
            const size_t W = static_cast<size_t>(d_oracle.current_W());
            const size_t H = (p_manager.get_k() + W - 1) / W;
            const partition_t k = p_manager.get_k();

            std::vector<std::vector<vertex_t>> blk_verts(k);
            for (vertex_t u = 0; u < g.n; ++u) {
                blk_verts[p_manager.partition[u]].push_back(u);
            }

            auto get_candidates = [&](partition_t p, vertex_t u,
                                      std::vector<partition_t> &nbrs,
                                      std::vector<bool> &seen) {
                nbrs.clear();
                add_radius_nbrs(p % W, p / W, config.radius, p, W, H, k, nbrs, seen);

                if (config.extended) {
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const partition_t nb = p_manager.partition[g.edges_v[j]];
                        if (nb != p) {
                            add_radius_nbrs(nb % W, nb / W, config.radius, p, W, H, k, nbrs, seen);
                        }
                    }
                }

                for (const partition_t q : nbrs) seen[q] = false;
            };

            auto vertex_cost = [&](vertex_t u, partition_t block) -> f64 {
                f64 cost = 0.0;
                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                    const partition_t nb = p_manager.partition[g.edges_v[j]];
                    const f64 w = static_cast<f64>(g.edge_w(j));
                    const f64 dist = static_cast<f64>(d_oracle.get(block, nb));
                    if (block != nb) {
                        cost += alpha_end + beta_end * w;
                    }
                    cost += alpha_link * dist + beta_link * w * dist;
                }
                return cost;
            };

            const size_t max_rounds = config.max_rounds;
            size_t total_moves = 0;
            bool progress = true;
            size_t round = 0;
            std::vector<partition_t> nbrs;
            std::vector<bool> seen(k, false);
            while (progress && round < max_rounds) {
                progress = false;
                size_t moves = 0;
                for (partition_t p = 0; p < k; ++p) {
                    if (blk_verts[p].size() <= 1) continue;

                    for (size_t vi = 0; vi < blk_verts[p].size(); ++vi) {
                        const vertex_t u = blk_verts[p][vi];
                        const weight_t u_w = g.v_weight(u);

                        if (p_manager.bweights[p] - u_w < p_manager.get_lmin(p)) continue;

                        get_candidates(p, u, nbrs, seen);

                        const f64 cost_here = vertex_cost(u, p);
                        partition_t best_q = NO_ID;
                        f64 best_gain = config.min_gain;

                        for (const partition_t q : nbrs) {
                            if (p_manager.bweights[q] + u_w > p_manager.get_lmax(q)) continue;

                            const f64 cost_there = vertex_cost(u, q);
                            const f64 gain = cost_here - cost_there;
                            if (gain > best_gain) {
                                best_gain = gain;
                                best_q = q;
                            }
                        }

                        if (best_q != NO_ID) {
                            p_manager.partition[u] = best_q;
                            p_manager.bweights[p] -= u_w;
                            p_manager.bweights[best_q] += u_w;
                            blk_verts[best_q].push_back(u);
                            blk_verts[p][vi] = blk_verts[p].back();
                            blk_verts[p].pop_back();
                            --vi;
                            moves++;
                            progress = true;
                        }
                    }
                }
                total_moves += moves;
                round++;
            }
        }
    };

} // namespace HeiProMap

#endif //HEIPROMAP_WAVER_SWAP_REFINEMENT_H
