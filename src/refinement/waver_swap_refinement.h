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

            std::vector<std::vector<vertex_t>> blk_verts(k);
            {
                std::vector<std::vector<vertex_t>> thread_blk_verts(n_threads);
                for (int t = 0; t < n_threads; ++t) {
                    thread_blk_verts[t].resize(k, 0);
                }
                #pragma omp parallel num_threads(n_threads)
                {
                    const int tid = omp_get_thread_num();
                    auto &local_cnt = thread_blk_verts[tid];
                    #pragma omp for schedule(static)
                    for (vertex_t u = 0; u < g.n; ++u) {
                        ++local_cnt[p_manager.partition[u]];
                    }
                }
                #pragma omp parallel for schedule(static) num_threads(n_threads)
                for (partition_t p = 0; p < k; ++p) {
                    size_t tot = 0;
                    for (int t = 0; t < n_threads; ++t) tot += thread_blk_verts[t][p];
                    blk_verts[p].reserve(tot);
                }
                for (vertex_t u = 0; u < g.n; ++u) {
                    blk_verts[p_manager.partition[u]].push_back(u);
                }
            }

            // The quotient graph: for every block the other blocks it has edges to, with the cost of one hop of that
            // message (alpha_link + beta_link * the weight of the edges between the two blocks; the cost of a message is
            // linear in its distance). Swapping the contents of p and q only changes the distance of their messages to
            // third blocks, so the gain of a swap is computed from the two lists instead of from the vertices.
            struct QEntry { partition_t block; f64 cost; };
            std::vector<std::vector<QEntry>> quot(k);
            {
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
                    if (blk_verts[p].empty()) continue;
                    const int tid = omp_get_thread_num();
                    auto &sc = q_sc[tid];
                    const u32 cur_stamp = p + 1;

                    for (const vertex_t u : blk_verts[p]) {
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
                        quot[p].push_back({nb, alpha_link + beta_link * sc.weight[nb]});
                    }
                    sc.touched.clear();
                }
                for (int t = 0; t < n_threads; ++t) {
                    q_sc[t].weight.free_memory();
                    q_sc[t].stamp.free_memory();
                }
            }

            auto get_candidates = [&](partition_t p, std::vector<partition_t> &nbrs,
                                      AlignedArray<u8> &seen) {
                nbrs.clear();
                for (size_t dy = 0; dy <= config.radius; ++dy) {
                    const size_t dx_max = config.radius - dy;
                    for (size_t dx = 0; dx <= dx_max; ++dx) {
                        if (dx == 0 && dy == 0) continue;
                        size_t coords[4][2];
                        size_t n_coords = 0;
                        size_t cx = p % W, cy = p / W;
                        if (cx + dx < W && cy + dy < H) coords[n_coords][0] = cx + dx, coords[n_coords][1] = cy + dy, n_coords++;
                        if (dx > 0 && cx >= dx && cy + dy < H) coords[n_coords][0] = cx - dx, coords[n_coords][1] = cy + dy, n_coords++;
                        if (dy > 0 && cx + dx < W && cy >= dy) coords[n_coords][0] = cx + dx, coords[n_coords][1] = cy - dy, n_coords++;
                        if (dx > 0 && dy > 0 && cx >= dx && cy >= dy) coords[n_coords][0] = cx - dx, coords[n_coords][1] = cy - dy, n_coords++;
                        if (dx == 0 && cy + dy < H) { coords[0][0] = cx; coords[0][1] = cy + dy; n_coords = 1; }
                        if (dx == 0 && dy > 0 && cy >= dy) { coords[n_coords][0] = cx; coords[n_coords][1] = cy - dy; n_coords++; }
                        for (size_t c = 0; c < n_coords; ++c) {
                            partition_t q = static_cast<partition_t>(coords[c][1] * W + coords[c][0]);
                            if (q < k && q != p && !seen[q]) {
                                seen[q] = 1;
                                nbrs.push_back(q);
                            }
                        }
                    }
                }

                if (config.extended) {
                    for (const QEntry &e : quot[p]) {
                        size_t cx = e.block % W, cy = e.block / W;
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
                                    if (q < k && q != p && !seen[q]) {
                                        seen[q] = 1;
                                        nbrs.push_back(q);
                                    }
                                }
                            }
                        }
                    }
                }

                for (const partition_t q : nbrs) seen[q] = 0;
            };

            // cost before minus cost after of exchanging the contents of the blocks p and q
            auto swap_gain = [&](partition_t p, partition_t q) -> f64 {
                f64 gain = 0.0;
                for (const QEntry &e : quot[p]) {
                    if (e.block == q) continue;
                    gain += (static_cast<f64>(d_oracle.get(p, e.block)) - static_cast<f64>(d_oracle.get(q, e.block))) * e.cost;
                }
                for (const QEntry &e : quot[q]) {
                    if (e.block == p) continue;
                    gain += (static_cast<f64>(d_oracle.get(q, e.block)) - static_cast<f64>(d_oracle.get(p, e.block))) * e.cost;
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

            const size_t max_rounds = config.max_rounds;
            size_t total_swaps = 0;
            bool progress = true;
            size_t round = 0;

            while (progress && round < max_rounds && total_swaps < config.max_pe_swaps) {
                progress = false;

                for (int t = 0; t < n_threads; ++t) {
                    t_sc[t].candidates.clear();
                }

                // Phase 1: Parallel speculative exploration across all k blocks
                #pragma omp parallel for schedule(dynamic, 64) num_threads(n_threads)
                for (partition_t p = 0; p < k; ++p) {
                    if (blk_verts[p].empty()) continue;

                    const int tid = omp_get_thread_num();
                    auto &sc = t_sc[tid];

                    get_candidates(p, sc.nbrs, sc.seen);

                    partition_t best_q = NO_ID;
                    f64 best_gain = config.min_gain;

                    for (const partition_t q : sc.nbrs) {
                        if (blk_verts[q].empty()) continue;

                        const weight_t wp = p_manager.bweights[p];
                        const weight_t wq = p_manager.bweights[q];
                        // each block takes the weight of the other: within its upper limit, and not below its lower limit
                        // unless it is not lower than before
                        if (wq > p_manager.get_lmax(p) || wp > p_manager.get_lmax(q)) continue;
                        if ((wq < p_manager.get_lmin(p) && wq < wp) || (wp < p_manager.get_lmin(q) && wp < wq)) continue;

                        const f64 gain = swap_gain(p, q);
                        if (gain > best_gain) {
                            best_gain = gain;
                            best_q = q;
                        }
                    }

                    if (best_q != NO_ID) {
                        sc.candidates.push_back({p, best_q, best_gain});
                    }
                }

                // Phase 2: Serial merge, sort by gain descending, conflict check and commit
                std::vector<CandidateSwap> all_candidates;
                size_t total_cands = 0;
                for (int t = 0; t < n_threads; ++t) total_cands += t_sc[t].candidates.size();
                all_candidates.reserve(total_cands);
                for (int t = 0; t < n_threads; ++t) {
                    all_candidates.insert(all_candidates.end(),
                                          t_sc[t].candidates.begin(),
                                          t_sc[t].candidates.end());
                    t_sc[t].candidates.clear();
                }

                if (all_candidates.empty()) break;

                std::sort(all_candidates.begin(), all_candidates.end(),
                          [](const CandidateSwap &a, const CandidateSwap &b) {
                              return a.gain > b.gain; // highest gain first
                          });

                std::fill_n(swapped.data(), k, 0);
                std::vector<partition_t> thirds;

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

                    // Commit swap between p and q
                    for (const vertex_t u : blk_verts[p]) p_manager.partition[u] = q;
                    for (const vertex_t v : blk_verts[q]) p_manager.partition[v] = p;

                    p_manager.bweights[p] = wq;
                    p_manager.bweights[q] = wp;
                    std::swap(blk_verts[p], blk_verts[q]);

                    // Update quotient graph: swap quot[p] and quot[q], and fix cross-references
                    std::swap(quot[p], quot[q]);
                    thirds.clear();
                    for (const partition_t x : {p, q}) {
                        for (QEntry &e : quot[x]) {
                            if (e.block == p) { e.block = q; }
                            else if (e.block == q) { e.block = p; }
                            else { thirds.push_back(e.block); }
                        }
                    }
                    std::sort(thirds.begin(), thirds.end());
                    thirds.erase(std::unique(thirds.begin(), thirds.end()), thirds.end());
                    for (const partition_t b : thirds) {
                        for (QEntry &f : quot[b]) {
                            if (f.block == p) { f.block = q; }
                            else if (f.block == q) { f.block = p; }
                        }
                    }

                    swapped[p] = 1;
                    swapped[q] = 1;
                    swaps++;
                    progress = true;
                }

                total_swaps += swaps;
                round++;
            }

            for (int t = 0; t < n_threads; ++t) {
                t_sc[t].seen.free_memory();
            }
            swapped.free_memory();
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
