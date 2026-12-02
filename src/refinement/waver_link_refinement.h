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

// Link congestion refinement (Waver). Reduces peak directed link load on the 2D mesh
// topology by performing targeted whole-PE swaps.
// 
// On large meshes (such as WSE-2 / WSE-3 with 862,500 PEs), mapping quality can be limited
// by physical link bottlenecks where traffic funnels across bisections, inflating makespan
// due to flit queuing stalls even when vertex cut and average hop count are low.
//
// This refinement:
// 1. Builds the quotient communication graph across all k PEs in parallel.
// 2. Accumulates exact directed link loads under dimension-order (X-then-Y) routing.
// 3. Identifies the top hottest bottleneck links and communicating PE pairs traversing them.
// 4. Generates candidate PE swaps targeting congestion reduction (e.g. stepping toward desired coordinates).
// 5. Evaluates swaps with an objective that heavily penalizes peak link load (maximum load & sum of load^2).
// 6. Applies non-conflicting improvements.

#ifndef HEIPROMAP_WAVER_LINK_REFINEMENT_H
#define HEIPROMAP_WAVER_LINK_REFINEMENT_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <string>
#include <unordered_set>
#include <utility>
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

    class WaverLinkRefinementConfiguration {
    public:
        explicit WaverLinkRefinementConfiguration(std::string t_name) : name(std::move(t_name)) {}

        std::string name;
        bool enabled = false;
        u64 max_passes = 4;              // passes of hot-link identification & swap search
        u64 hot_links = 32;              // number of highest-load directed links to seed search
        u64 hot_blocks = 128;            // maximum number of link-contributing PEs examined per pass
        u64 random_candidates = 2;       // additional random swap partners tried per hot PE
        f64 min_threshold = 0.0;         // optional absolute threshold: only activate if max_link_load >= min_threshold
        f64 min_ratio = 0.75;            // scale-invariant threshold: only activate if max_link_load / max_endpoint_load >= min_ratio
        bool finest_topology = true;     // run only on finest topology level (depth == 0)
        u64 threads = 1;                 // number of threads for parallel quotient and scoring
        bool verbose = false;
    };

    class WaverLinkRefinement {
        using graph_t     = CSRGraph;
        using p_manager_t = PartitionManager;

        struct Arc {
            partition_t source = 0;
            partition_t target = 0;
            f64 volume = 0.0;
            f64 end_cost = 0.0;
        };

        struct Objective {
            f64 maximum_load = 0.0;
            long double squared_load = 0.0;
            f64 weighted_hops = 0.0;
        };

        static inline bool is_better(const Objective &cand, const Objective &curr) {
            if (cand.maximum_load < curr.maximum_load - 1e-6) return true;
            if (cand.maximum_load > curr.maximum_load + 1e-6) return false;
            if (cand.squared_load < curr.squared_load - 1e-6) return true;
            if (cand.squared_load > curr.squared_load + 1e-6) return false;
            return cand.weighted_hops < curr.weighted_hops - 1e-6;
        }

    public:
        template<typename DistanceOracleT>
        static void refine(graph_t              &g,
                           p_manager_t          &p_manager,
                           const DistanceOracleT &d_oracle,
                           const WaverLinkRefinementConfiguration &config,
                           f64                   alpha_link,
                           f64                   beta_link,
                           MemoryPool           *pool = nullptr,
                           f64                   alpha_end = 0.0,
                           f64                   beta_end = 0.0) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "WaverLinkRefinement", "refine");
            const size_t W = static_cast<size_t>(d_oracle.current_W());
            const partition_t k = p_manager.get_k();
            if (k == 0 || W == 0) return;
            const size_t H = (k + W - 1) / W;
            if (H <= 1 && W <= 1) return;

            const int n_threads = std::max(1, static_cast<int>(config.threads));

            // Build parallel quotient graph communication arcs using a temporary flat CSR of vertices per PE
            std::vector<Arc> arcs;
            std::vector<std::vector<size_t>> incident_arcs(k);
            {
                std::vector<size_t> blk_offset(k + 1, 0);
                std::vector<vertex_t> blk_verts(g.n);
                {
                    std::vector<std::vector<size_t>> thread_cnt(n_threads, std::vector<size_t>(k, 0));
                    #pragma omp parallel num_threads(n_threads)
                    {
                        const int tid = omp_get_thread_num();
                        auto &local_cnt = thread_cnt[tid];
                        #pragma omp for schedule(static)
                        for (vertex_t u = 0; u < g.n; ++u) {
                            ++local_cnt[p_manager.partition[u]];
                        }
                    }
                    size_t run = 0;
                    for (partition_t p = 0; p < k; ++p) {
                        blk_offset[p] = run;
                        for (int t = 0; t < n_threads; ++t) {
                            const size_t c = thread_cnt[t][p];
                            thread_cnt[t][p] = run;
                            run += c;
                        }
                    }
                    blk_offset[k] = run;

                    #pragma omp parallel num_threads(n_threads)
                    {
                        const int tid = omp_get_thread_num();
                        auto &local_off = thread_cnt[tid];
                        #pragma omp for schedule(static)
                        for (vertex_t u = 0; u < g.n; ++u) {
                            blk_verts[local_off[p_manager.partition[u]]++] = u;
                        }
                    }
                }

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

                std::vector<std::vector<Arc>> thread_arcs(n_threads);

                #pragma omp parallel for schedule(dynamic, 64) num_threads(n_threads)
                for (partition_t p = 0; p < k; ++p) {
                    const size_t beg = blk_offset[p], end = blk_offset[p + 1];
                    if (beg == end) continue;
                    const int tid = omp_get_thread_num();
                    auto &sc = q_sc[tid];
                    const u32 cur_stamp = p + 1;

                    for (size_t idx = beg; idx < end; ++idx) {
                        const vertex_t u = blk_verts[idx];
                        for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                            const partition_t nb = p_manager.partition[g.edges_v[j]];
                            if (nb <= p) continue; // record undirected pair once (p < nb)
                            if (sc.stamp[nb] != cur_stamp) {
                                sc.stamp[nb] = cur_stamp;
                                sc.weight[nb] = 0.0;
                                sc.touched.push_back(nb);
                            }
                            sc.weight[nb] += static_cast<f64>(g.edge_w(j));
                        }
                    }

                    for (const partition_t nb : sc.touched) {
                        const f64 cost = alpha_link + beta_link * sc.weight[nb];
                        const f64 e_cost = alpha_end + beta_end * sc.weight[nb];
                        thread_arcs[tid].push_back({p, nb, cost, e_cost});
                    }
                    sc.touched.clear();
                }

                for (int t = 0; t < n_threads; ++t) {
                    q_sc[t].weight.free_memory();
                    q_sc[t].stamp.free_memory();
                }

                size_t total_arcs = 0;
                for (int t = 0; t < n_threads; ++t) total_arcs += thread_arcs[t].size();
                arcs.reserve(total_arcs);
                for (int t = 0; t < n_threads; ++t) {
                    arcs.insert(arcs.end(), thread_arcs[t].begin(), thread_arcs[t].end());
                    thread_arcs[t].clear();
                }

                for (size_t arc_id = 0; arc_id < arcs.size(); ++arc_id) {
                    incident_arcs[arcs[arc_id].source].push_back(arc_id);
                    incident_arcs[arcs[arc_id].target].push_back(arc_id);
                }
            }

            if (arcs.empty()) return;

            // Directed 2D mesh link indexing
            // East:  r * (W - 1) + c             where c in [0, W - 2]
            // West:  H*(W - 1) + r * (W - 1) + (c - 1) where c in [1, W - 1]
            // South: 2*H*(W - 1) + c * (H - 1) + r     where r in [0, H - 2]
            // North: 2*H*(W - 1) + W*(H - 1) + c * (H - 1) + (r - 1) where r in [1, H - 1]
            const size_t num_ew_per_dir = H * (W > 1 ? (W - 1) : 0);
            const size_t num_ns_per_dir = W * (H > 1 ? (H - 1) : 0);
            const size_t num_links = 2 * num_ew_per_dir + 2 * num_ns_per_dir;

            auto east_id = [=](size_t r, size_t c) -> size_t {
                return r * (W - 1) + c;
            };
            auto west_id = [=](size_t r, size_t c) -> size_t {
                return num_ew_per_dir + r * (W - 1) + (c - 1);
            };
            auto south_id = [=](size_t c, size_t r) -> size_t {
                return 2 * num_ew_per_dir + c * (H - 1) + r;
            };
            auto north_id = [=](size_t c, size_t r) -> size_t {
                return 2 * num_ew_per_dir + num_ns_per_dir + c * (H - 1) + (r - 1);
            };

            auto route_for_each = [&](size_t src, size_t dst, auto &&func) {
                const size_t sx = src % W, sy = src / W;
                const size_t dx = dst % W, dy = dst / W;
                if (W > 1) {
                    for (size_t c = sx; c < dx; ++c) func(east_id(sy, c));
                    for (size_t c = sx; c > dx; --c) func(west_id(sy, c));
                }
                if (H > 1) {
                    for (size_t r = sy; r < dy; ++r) func(south_id(dx, r));
                    for (size_t r = sy; r > dy; --r) func(north_id(dx, r));
                }
            };

            auto route_hops = [&](size_t src, size_t dst) -> size_t {
                const size_t sx = src % W, sy = src / W;
                const size_t dx = dst % W, dy = dst / W;
                return (sx > dx ? sx - dx : dx - sx) + (sy > dy ? sy - dy : dy - sy);
            };

            // Mapping positions: pos[block] = current cell, blk_at_pos[cell] = block
            std::vector<partition_t> pos(k);
            std::iota(pos.begin(), pos.end(), 0);
            std::vector<partition_t> blk_at_pos(k);
            std::iota(blk_at_pos.begin(), blk_at_pos.end(), 0);

            // Compute initial link loads
            std::vector<f64> link_loads(num_links, 0.0);
            {
                std::vector<std::vector<f64>> thread_loads(n_threads, std::vector<f64>(num_links, 0.0));
                #pragma omp parallel for schedule(static) num_threads(n_threads)
                for (size_t arc_id = 0; arc_id < arcs.size(); ++arc_id) {
                    const int tid = omp_get_thread_num();
                    auto &tl = thread_loads[tid];
                    const Arc &arc = arcs[arc_id];
                    const size_t s_cell = pos[arc.source];
                    const size_t t_cell = pos[arc.target];
                    const f64 v = arc.volume;
                    route_for_each(s_cell, t_cell, [&](size_t link) { tl[link] += v; });
                    route_for_each(t_cell, s_cell, [&](size_t link) { tl[link] += v; });
                }

                for (int t = 0; t < n_threads; ++t) {
                    for (size_t l = 0; l < num_links; ++l) {
                        link_loads[l] += thread_loads[t][l];
                    }
                }
            }

            // Compute max PE endpoint load for scale-invariant link/endpoint ratio guarding
            f64 max_endpoint_load = 0.0;
            if (alpha_end > 0.0 || beta_end > 0.0) {
                std::vector<f64> ep_load(k, 0.0);
                for (const Arc &arc : arcs) {
                    ep_load[arc.source] += arc.end_cost;
                    ep_load[arc.target] += arc.end_cost;
                }
                for (partition_t p = 0; p < k; ++p) {
                    if (ep_load[p] > max_endpoint_load) max_endpoint_load = ep_load[p];
                }
            }

            // Initial objective calculation
            Objective current_obj;
            for (size_t l = 0; l < num_links; ++l) {
                const f64 load = link_loads[l];
                if (load > current_obj.maximum_load) current_obj.maximum_load = load;
                current_obj.squared_load += static_cast<long double>(load) * static_cast<long double>(load);
            }
            const f64 link_ep_ratio = max_endpoint_load > 0.0 ? (current_obj.maximum_load / max_endpoint_load) : 0.0;
            if (config.min_threshold > 0.0 && current_obj.maximum_load < config.min_threshold) {
                if (config.verbose) {
                    std::cout << "[LinkRefine] Bypassing: max_link_load=" << current_obj.maximum_load
                              << " < min_threshold=" << config.min_threshold << std::endl;
                }
                return;
            }
            if (config.min_ratio > 0.0 && max_endpoint_load > 0.0 && link_ep_ratio < config.min_ratio) {
                if (config.verbose) {
                    std::cout << "[LinkRefine] Bypassing: max_link_load=" << current_obj.maximum_load
                              << " max_endpoint_load=" << max_endpoint_load
                              << " ratio=" << link_ep_ratio << " < min_ratio=" << config.min_ratio << std::endl;
                }
                return;
            }
            for (const Arc &arc : arcs) {
                current_obj.weighted_hops += 2.0 * arc.volume * static_cast<f64>(route_hops(pos[arc.source], pos[arc.target]));
            }

            std::map<f64, size_t> load_hist;
            for (size_t l = 0; l < num_links; ++l) {
                ++load_hist[link_loads[l]];
            }

            if (config.verbose) {
                std::cout << "[LinkRefine] Initial: max_link_load=" << current_obj.maximum_load
                          << " squared_load=" << static_cast<f64>(current_obj.squared_load)
                          << " hops=" << current_obj.weighted_hops << std::endl;
            }

            // Scratch workspace for evaluating candidate swaps
            struct Workspace {
                std::vector<f64> link_delta;
                std::vector<u32> link_stamp;
                std::vector<u32> arc_stamp;
                std::vector<size_t> touched_links;
                std::vector<size_t> affected_arcs;
                u32 gen = 0;

                Workspace(size_t n_l, size_t n_a) : link_delta(n_l, 0.0), link_stamp(n_l, 0), arc_stamp(n_a, 0) {}

                void reset() {
                    ++gen;
                    if (gen == 0) {
                        std::fill(link_stamp.begin(), link_stamp.end(), 0);
                        std::fill(arc_stamp.begin(), arc_stamp.end(), 0);
                        gen = 1;
                    }
                    touched_links.clear();
                    affected_arcs.clear();
                }

                void add_arc(size_t arc) {
                    if (arc_stamp[arc] != gen) {
                        arc_stamp[arc] = gen;
                        affected_arcs.push_back(arc);
                    }
                }

                void add_delta(size_t link, f64 d) {
                    if (link_stamp[link] != gen) {
                        link_stamp[link] = gen;
                        link_delta[link] = 0.0;
                        touched_links.push_back(link);
                    }
                    link_delta[link] += d;
                }
            };

            Workspace ws(num_links, arcs.size());
            std::mt19937_64 rng(1337);

            size_t total_swaps_accepted = 0;

            for (size_t pass = 0; pass < config.max_passes; ++pass) {
                if (current_obj.maximum_load <= 0.0) break;

                // Identify top hot links
                std::vector<size_t> hot_link_indices(num_links);
                std::iota(hot_link_indices.begin(), hot_link_indices.end(), 0);
                const size_t num_hot = std::min(static_cast<size_t>(config.hot_links), num_links);
                std::partial_sort(hot_link_indices.begin(), hot_link_indices.begin() + num_hot, hot_link_indices.end(),
                                  [&](size_t a, size_t b) {
                                      if (link_loads[a] != link_loads[b]) return link_loads[a] > link_loads[b];
                                      return a < b;
                                  });

                std::vector<u8> is_hot_link(num_links, 0);
                for (size_t i = 0; i < num_hot; ++i) {
                    if (link_loads[hot_link_indices[i]] > 0.0) {
                        is_hot_link[hot_link_indices[i]] = 1;
                    }
                }

                // Score hot block contributions
                std::vector<f64> block_contrib(k, 0.0);
                std::vector<u8> is_hot_arc(arcs.size(), 0);
                for (size_t arc_id = 0; arc_id < arcs.size(); ++arc_id) {
                    const Arc &arc = arcs[arc_id];
                    const size_t s_cell = pos[arc.source];
                    const size_t t_cell = pos[arc.target];
                    f64 hot_contrib = 0.0;
                    route_for_each(s_cell, t_cell, [&](size_t link) {
                        if (is_hot_link[link]) hot_contrib = std::max(hot_contrib, arc.volume);
                    });
                    route_for_each(t_cell, s_cell, [&](size_t link) {
                        if (is_hot_link[link]) hot_contrib = std::max(hot_contrib, arc.volume);
                    });

                    if (hot_contrib > 0.0) {
                        is_hot_arc[arc_id] = 1;
                        block_contrib[arc.source] += hot_contrib;
                        block_contrib[arc.target] += hot_contrib;
                    }
                }

                // Rank blocks by hot link contribution
                std::vector<partition_t> ranked_blocks(k);
                std::iota(ranked_blocks.begin(), ranked_blocks.end(), 0);
                const size_t num_hb = std::min(static_cast<size_t>(config.hot_blocks), static_cast<size_t>(k));
                std::partial_sort(ranked_blocks.begin(), ranked_blocks.begin() + num_hb, ranked_blocks.end(),
                                  [&](partition_t a, partition_t b) {
                                      if (block_contrib[a] != block_contrib[b]) return block_contrib[a] > block_contrib[b];
                                      return a < b;
                                  });

                // Generate candidate swaps
                std::vector<std::pair<partition_t, partition_t>> candidates;
                std::unordered_set<u64> seen_pairs;

                auto add_cand = [&](partition_t b1, partition_t b2) {
                    if (b1 == b2 || b1 >= k || b2 >= k) return;
                    // Check capacity balance constraints
                    const weight_t wp = p_manager.bweights[b1];
                    const weight_t wq = p_manager.bweights[b2];
                    if (wq > p_manager.get_lmax(b1) || wp > p_manager.get_lmax(b2)) return;
                    if ((wq < p_manager.get_lmin(b1) && wq < wp) || (wp < p_manager.get_lmin(b2) && wp < wq)) return;

                    const partition_t lo = std::min(b1, b2);
                    const partition_t hi = std::max(b1, b2);
                    const u64 key = (static_cast<u64>(lo) << 32) | static_cast<u64>(hi);
                    if (seen_pairs.insert(key).second) {
                        candidates.emplace_back(lo, hi);
                    }
                };

                auto step_coord = [](size_t from, size_t to) -> size_t {
                    if (from < to) return from + 1;
                    if (from > to) return from - 1;
                    return from;
                };

                for (size_t idx = 0; idx < num_hb; ++idx) {
                    const partition_t b = ranked_blocks[idx];
                    if (block_contrib[b] <= 0.0) break;
                    const size_t curr_cell = pos[b];
                    const size_t curr_x = curr_cell % W;
                    const size_t curr_y = curr_cell / W;

                    // Weighted median coordinate from incident arcs
                    std::vector<std::pair<size_t, f64>> cols, rows;
                    cols.reserve(incident_arcs[b].size());
                    rows.reserve(incident_arcs[b].size());
                    for (const size_t arc_id : incident_arcs[b]) {
                        const Arc &arc = arcs[arc_id];
                        const partition_t peer = (arc.source == b) ? arc.target : arc.source;
                        const size_t p_cell = pos[peer];
                        cols.emplace_back(p_cell % W, arc.volume);
                        rows.emplace_back(p_cell / W, arc.volume);
                    }

                    if (!cols.empty()) {
                        auto get_median = [](std::vector<std::pair<size_t, f64>> &vals) -> size_t {
                            std::sort(vals.begin(), vals.end());
                            f64 tot = 0.0;
                            for (const auto &v : vals) tot += v.second;
                            f64 prefix = 0.0;
                            for (const auto &v : vals) {
                                prefix += v.second;
                                if (2.0 * prefix >= tot) return v.first;
                            }
                            return vals.back().first;
                        };
                        const size_t med_x = get_median(cols);
                        const size_t med_y = get_median(rows);

                        // Try median cell directly
                        if (med_y * W + med_x < k) add_cand(b, blk_at_pos[med_y * W + med_x]);
                        if (curr_y * W + med_x < k) add_cand(b, blk_at_pos[curr_y * W + med_x]);
                        if (med_y * W + curr_x < k) add_cand(b, blk_at_pos[med_y * W + curr_x]);

                        // Step one hop toward median
                        const size_t step_x = step_coord(curr_x, med_x);
                        const size_t step_y = step_coord(curr_y, med_y);
                        if (step_y * W + step_x < k) add_cand(b, blk_at_pos[step_y * W + step_x]);
                    }

                    // Stepping toward communication partners on hot arcs
                    for (const size_t arc_id : incident_arcs[b]) {
                        if (!is_hot_arc[arc_id]) continue;
                        const Arc &arc = arcs[arc_id];
                        const partition_t peer = (arc.source == b) ? arc.target : arc.source;
                        const size_t p_cell = pos[peer];
                        const size_t px = p_cell % W, py = p_cell / W;

                        const size_t sx = step_coord(curr_x, px);
                        const size_t sy = step_coord(curr_y, py);
                        if (curr_y * W + sx < k) add_cand(b, blk_at_pos[curr_y * W + sx]);
                        if (sy * W + curr_x < k) add_cand(b, blk_at_pos[sy * W + curr_x]);
                        if (sy * W + sx < k)     add_cand(b, blk_at_pos[sy * W + sx]);
                    }

                    // Randomized candidates
                    for (size_t r = 0; r < config.random_candidates; ++r) {
                        const partition_t rand_b = rng() % k;
                        add_cand(b, rand_b);
                    }
                }

                if (candidates.empty()) break;
                std::shuffle(candidates.begin(), candidates.end(), rng);

                size_t pass_accepted = 0;
                for (const auto &[b1, b2] : candidates) {
                    // Capacity bounds recheck
                    const weight_t wp = p_manager.bweights[b1];
                    const weight_t wq = p_manager.bweights[b2];
                    if (wq > p_manager.get_lmax(b1) || wp > p_manager.get_lmax(b2)) continue;
                    if ((wq < p_manager.get_lmin(b1) && wq < wp) || (wp < p_manager.get_lmin(b2) && wp < wq)) continue;

                    ws.reset();
                    for (const size_t a : incident_arcs[b1]) ws.add_arc(a);
                    for (const size_t a : incident_arcs[b2]) ws.add_arc(a);

                    const size_t p1 = pos[b1];
                    const size_t p2 = pos[b2];

                    f64 hop_delta = 0.0;
                    for (const size_t arc_id : ws.affected_arcs) {
                        const Arc &arc = arcs[arc_id];
                        const size_t old_s = pos[arc.source];
                        const size_t old_t = pos[arc.target];
                        const size_t new_s = (arc.source == b1) ? p2 : ((arc.source == b2) ? p1 : old_s);
                        const size_t new_t = (arc.target == b1) ? p2 : ((arc.target == b2) ? p1 : old_t);

                        const f64 v = arc.volume;
                        hop_delta += 2.0 * v * static_cast<f64>(route_hops(new_s, new_t) - route_hops(old_s, old_t));

                        route_for_each(old_s, old_t, [&](size_t link) { ws.add_delta(link, -v); });
                        route_for_each(old_t, old_s, [&](size_t link) { ws.add_delta(link, -v); });
                        route_for_each(new_s, new_t, [&](size_t link) { ws.add_delta(link, v); });
                        route_for_each(new_t, new_s, [&](size_t link) { ws.add_delta(link, v); });
                    }

                    Objective cand_obj = current_obj;
                    cand_obj.weighted_hops += hop_delta;

                    std::map<f64, size_t> affected_counts;
                    std::vector<std::pair<size_t, f64>> new_loads;
                    new_loads.reserve(ws.touched_links.size());

                    for (const size_t link : ws.touched_links) {
                        const f64 delta = ws.link_delta[link];
                        if (std::abs(delta) < 1e-9) continue;
                        const f64 old_load = link_loads[link];
                        f64 new_load = old_load + delta;
                        if (new_load < 0.0) new_load = 0.0;

                        cand_obj.squared_load += static_cast<long double>(new_load) * new_load
                                               - static_cast<long double>(old_load) * old_load;
                        ++affected_counts[old_load];
                        new_loads.emplace_back(link, new_load);
                    }

                    if (new_loads.empty()) continue;

                    f64 unaffected_max = 0.0;
                    for (auto it = load_hist.rbegin(); it != load_hist.rend(); ++it) {
                        const auto aff_it = affected_counts.find(it->first);
                        const size_t removed = (aff_it == affected_counts.end()) ? 0 : aff_it->second;
                        if (it->second > removed) {
                            unaffected_max = it->first;
                            break;
                        }
                    }

                    cand_obj.maximum_load = unaffected_max;
                    for (const auto &[link, load] : new_loads) {
                        if (load > cand_obj.maximum_load) cand_obj.maximum_load = load;
                    }

                    if (is_better(cand_obj, current_obj)) {
                        // Commit swap
                        for (const auto &[link, new_load] : new_loads) {
                            const f64 old_load = link_loads[link];
                            auto old_it = load_hist.find(old_load);
                            if (old_it != load_hist.end()) {
                                if (--old_it->second == 0) load_hist.erase(old_it);
                            }
                            ++load_hist[new_load];
                            link_loads[link] = new_load;
                        }

                        pos[b1] = p2;
                        pos[b2] = p1;
                        blk_at_pos[p1] = b2;
                        blk_at_pos[p2] = b1;

                        current_obj = cand_obj;
                        ++pass_accepted;
                        ++total_swaps_accepted;
                    }
                }

                if (config.verbose) {
                    std::cout << "[LinkRefine] Pass " << pass + 1 << ": accepted " << pass_accepted << " swaps; "
                              << "max_link_load=" << current_obj.maximum_load
                              << " squared_load=" << static_cast<f64>(current_obj.squared_load) << std::endl;
                }

                if (pass_accepted == 0) break;
                if (config.min_ratio > 0.0 && max_endpoint_load > 0.0 &&
                    current_obj.maximum_load < config.min_ratio * max_endpoint_load) {
                    break;
                }
            }

            // Apply final block placement permutation to partition_manager
            if (total_swaps_accepted > 0) {
                #pragma omp parallel for schedule(static) num_threads(n_threads)
                for (vertex_t u = 0; u < g.n; ++u) {
                    const partition_t b = p_manager.partition[u];
                    const partition_t target_cell = pos[b];
                    if (target_cell != b) {
                        p_manager.partition[u] = target_cell;
                    }
                }
                p_manager.recalculate_weights(g);
                malloc_trim(0);
            }

            if (config.verbose) {
                std::cout << "[LinkRefine] Finished: " << total_swaps_accepted << " total swaps accepted, "
                          << "final max_link_load=" << current_obj.maximum_load << std::endl;
            }
        }
    };

} // namespace HeiProMap

#endif // HEIPROMAP_WAVER_LINK_REFINEMENT_H
