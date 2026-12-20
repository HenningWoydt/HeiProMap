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

#ifndef HEIPROMAP_SIMPLE_QUOTIENT_GRAPH_REFINEMENT_H
#define HEIPROMAP_SIMPLE_QUOTIENT_GRAPH_REFINEMENT_H

#include <cmath>
#include <limits>
#include <vector>

#include <omp.h>

#include "../definitions.h"
#include "../datastructures/boundary_vertex_manger.h"
#include "../datastructures/csr_graph.h"
#include "../distance_oracles/matrix_distance_oracle.h"
#include "../datastructures/partition_manager.h"
#include "../datastructures/distance_1_matching.h"
#include "../datastructures/active_block_scheduling.h"
#include "../datastructures/block_adjacency.h"
#include "../utility/aligned_array.h"
#include "../utility/profiler.h"
#include "../utility/random_engine.h"
#include "../utility/indexed_max_heap.h"
#include "label_propagation_refinement.h"

namespace HeiProMap {
    class QuotientGraphRefinerConfiguration {
    public:
        explicit QuotientGraphRefinerConfiguration(std::string t_name) : name(std::move(t_name)) {}

        std::string name;
        bool enabled = false;
        u64 max_iteration = 1;
        u64 min_n_steps = 3;
        f64 alpha = 5.0;
        bool use_preemptive_exit = true;
        bool use_edge_cut = true;
        // levels with fewer than coarse_n_per_block * k vertices run at most coarse_iterations iterations (0 = off)
        u64 coarse_iterations = 0;
        f64 coarse_n_per_block = 0.0;
    };

    template<bool LARGE_K>
    class QuotientGraphRefinement {
        vertex_t m_n = 0;
        vertex_t m_m = 0;
        partition_t m_k = 0;
        u64 m_threads = 1;

        std::vector<RandomEngine> rnd_engines;
        QuotientGraphRefinerConfiguration config = QuotientGraphRefinerConfiguration("quotient_graph");

        ActiveBlockScheduling active_block_scheduling;
        Distance1Matching<LARGE_K> d1_matcher;
        BlockAdjacency block_adjacency;

        AlignedArray<u32> vertex_used;
        // Per vertex: superset bitmask (CONN_WORDS * 64 bits, bit = block id % (64 * CONN_WORDS)) of the blocks its
        // neighbors may be in. Lets the pair seeding skip boundary vertices that cannot touch the partner block;
        // the wider the mask, the fewer false positives (a false positive costs a scan of the whole neighborhood).
        static constexpr size_t CONN_WORDS = 4;
        AlignedArray<u64> m_conn_mask;

        // Uniform edge weights: per vertex the number of its arcs into every block (at most GT_MAX_BLOCKS blocks), built
        // by one scan of the neighborhood on first use and dropped when a neighbor moves. The gain of moving the vertex
        // to any adjacent block is then a sum over these entries instead of a scan over all arcs, and the pair seeding
        // evaluates every boundary vertex once per adjacent block. The gains are the same integers as without the table.
        static constexpr u16 GT_INVALID = 0xFFFF;      // not built, or a neighbor moved
        static constexpr u16 GT_UNCACHEABLE = 0xFFFE;  // too many blocks / small degree: always scan
        static constexpr u32 GT_MAX_BLOCKS = 32;
        static constexpr size_t GT_MIN_DEG = 12;
        static constexpr size_t GT_MAX_ENTRIES = (size_t) 32 << 20; // 8 bytes each
        static constexpr u32 GT_SLACK = 2; // free entries behind a table (a move can bring a new block)
        bool m_gt_enabled = false; // the tables are updated in place when a vertex of the same block pair moves
        AlignedArray<u16> m_gt_len, m_gt_cap;
        // threads > 1: set when a vertex of another block pair moved next to this vertex; the owner rebuilds its table
        AlignedArray<u8> m_gt_dirty;
        AlignedArray<u32> m_gt_off;
        AlignedArray<u64> m_gt_arena; // entry: block (low 32 bits), number of arcs into it (high 32 bits)
        size_t m_gt_arena_n = 0;
        size_t m_gt_top = 0;
        u32 global_vertex_mark = 0;

        // Dense ID mapping: shared across threads (matching ensures disjoint vertex sets)
        AlignedArray<vertex_t> m_dense_id;
        AlignedArray<u32> m_dense_epoch;
        u32 m_dense_global_epoch = 0;

        std::vector<AlignedArray<vertex_t>> thread_moves;
        std::vector<IndexedMaxHeap<weight_t>> thread_heap_u;
        std::vector<IndexedMaxHeap<weight_t>> thread_heap_v;
        std::vector<AlignedArray<std::pair<size_t, weight_t>>> thread_seed_u;
        std::vector<AlignedArray<std::pair<size_t, weight_t>>> thread_seed_v;
        std::vector<AlignedArray<vertex_t>> thread_dense_to_vertex;

        template<bool t_uniform_e_weights, typename DistanceOracleT>
        static inline __attribute__((always_inline)) weight_t compute_qap_delta(const graph_t &g,
                                                                                const vertex_t u,
                                                                                const partition_t old_id,
                                                                                const partition_t new_id,
                                                                                const p_manager_t &p_manager,
                                                                                DistanceOracleT &d_oracle) {
            weight_t qap_delta = 0;
            for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                const vertex_t v = g.edges_v[i];
                const partition_t v_id = p_manager[v];
                if constexpr (t_uniform_e_weights) {
                    qap_delta += d_oracle.get(v_id, old_id) - d_oracle.get(v_id, new_id);
                } else {
                    const weight_t w = g.edge_w(i);
                    qap_delta += (d_oracle.get(v_id, old_id) - d_oracle.get(v_id, new_id)) * w;
                }
            }
            return qap_delta;
        }

        template<bool t_uniform_e_weights>
        static inline __attribute__((always_inline)) weight_t compute_edge_cut_delta(const graph_t &g,
                                                                                     const vertex_t u,
                                                                                     const partition_t old_id,
                                                                                     const partition_t new_id,
                                                                                     const p_manager_t &p_manager) {
            weight_t delta = 0;
            for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                const vertex_t v = g.edges_v[i];
                const partition_t v_id = p_manager[v];
                if constexpr (t_uniform_e_weights) {
                    delta -= (v_id != new_id);
                    delta += (v_id != old_id);
                } else {
                    const weight_t w = g.edge_w(i);
                    delta -= (v_id != new_id) * w;
                    delta += (v_id != old_id) * w;
                }
            }
            return delta;
        }

        template<bool t_uniform_e_weights, bool t_use_edge_cut, typename DistanceOracleT>
        static inline weight_t compute_gain_and_connected(const graph_t &g,
                                                          const vertex_t u,
                                                          const partition_t old_id,
                                                          const partition_t new_id,
                                                          bool &is_connected,
                                                          const p_manager_t &p_manager,
                                                          DistanceOracleT &d_oracle) {
            is_connected = false;
            weight_t delta = 0;
            for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                const vertex_t v = g.edges_v[i];
                const partition_t v_id = p_manager[v];
                is_connected |= (v_id == new_id);
                if constexpr (t_use_edge_cut) {
                    if constexpr (t_uniform_e_weights) {
                        delta -= (v_id != new_id);
                        delta += (v_id != old_id);
                    } else {
                        const weight_t w = g.edge_w(i);
                        delta -= (v_id != new_id) * w;
                        delta += (v_id != old_id) * w;
                    }
                } else {
                    if constexpr (t_uniform_e_weights) {
                        delta += d_oracle.get(v_id, old_id) - d_oracle.get(v_id, new_id);
                    } else {
                        const weight_t w = g.edge_w(i);
                        delta += (d_oracle.get(v_id, old_id) - d_oracle.get(v_id, new_id)) * w;
                    }
                }
            }
            return delta;
        }

        /// builds the block table of u; false if it cannot be cached (the entry is then marked)
        bool gt_build(const graph_t &g, const vertex_t u, const p_manager_t &p_manager) {
            const size_t deg = g.neighborhoods[u + 1] - g.neighborhoods[u];
            if (deg < GT_MIN_DEG) {
                __atomic_store_n(&m_gt_len[u], (u16) (GT_UNCACHEABLE), __ATOMIC_RELAXED);
                return false;
            }
            if (__atomic_load_n(&m_gt_top, __ATOMIC_RELAXED) + GT_MAX_BLOCKS > m_gt_arena_n && m_gt_cap[u] < GT_MAX_BLOCKS) { return false; } // arena full
            u32 blk[GT_MAX_BLOCKS], cnt[GT_MAX_BLOCKS];
            u32 m = 0, last = 0;
            for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                const u32 b = (u32) p_manager[g.edges_v[i]];
                if (m > 0 && blk[last] == b) {
                    ++cnt[last];
                    continue;
                }
                u32 j = 0;
                while (j < m && blk[j] != b) { ++j; }
                if (j == m) {
                    if (m == GT_MAX_BLOCKS) {
                        __atomic_store_n(&m_gt_len[u], (u16) (GT_UNCACHEABLE), __ATOMIC_RELAXED);
                        return false;
                    }
                    blk[m] = b;
                    cnt[m] = 0;
                    ++m;
                }
                ++cnt[j];
                last = j;
            }
            if (m > m_gt_cap[u]) {
                const u32 cap = std::min<u32>(GT_MAX_BLOCKS, m + GT_SLACK);
                const size_t off = __atomic_fetch_add(&m_gt_top, (size_t) cap, __ATOMIC_RELAXED);
                if (off + cap > m_gt_arena_n) { return false; }
                m_gt_off[u] = (u32) off;
                m_gt_cap[u] = (u16) cap;
            }
            u64 *dst = &m_gt_arena[m_gt_off[u]];
            for (u32 j = 0; j < m; ++j) { dst[j] = (u64) blk[j] | ((u64) cnt[j] << 32); }
            __atomic_store_n(&m_gt_len[u], (u16) ((u16) m), __ATOMIC_RELAXED);
            return true;
        }

        /// threads > 1: x has a neighbour that moved in another block pair; its owner rebuilds the table on next use
        inline void gt_mark_dirty(const vertex_t x) {
            if (!__atomic_load_n(&m_gt_dirty[x], __ATOMIC_RELAXED)) { __atomic_store_n(&m_gt_dirty[x], (u8) 1, __ATOMIC_RELAXED); }
        }

        /// the vertex x has an arc to a vertex that moved from block a to block b: updates its table (or drops it)
        inline void gt_update(const vertex_t x, const u32 a, const u32 b) {
            u64 *e = &m_gt_arena[m_gt_off[x]];
            u16 len = m_gt_len[x];
            u16 ia = len;
            for (u16 j = 0; j < len; ++j) {
                if ((u32) e[j] == a) { ia = j; break; }
            }
            if (ia == len) { // cannot happen
                __atomic_store_n(&m_gt_len[x], (u16) (GT_INVALID), __ATOMIC_RELAXED);
                return;
            }
            if ((e[ia] >> 32) == 1) {
                e[ia] = e[len - 1];
                --len;
            } else {
                e[ia] -= (u64) 1 << 32;
            }
            for (u16 j = 0; j < len; ++j) {
                if ((u32) e[j] == b) {
                    e[j] += (u64) 1 << 32;
                    __atomic_store_n(&m_gt_len[x], (u16) (len), __ATOMIC_RELAXED);
                    return;
                }
            }
            if (len < m_gt_cap[x]) {
                e[len] = (u64) b | ((u64) 1 << 32);
                __atomic_store_n(&m_gt_len[x], (u16) (len + 1), __ATOMIC_RELAXED);
            } else {
                __atomic_store_n(&m_gt_len[x], (u16) GT_INVALID, __ATOMIC_RELAXED); // no room: rebuilt (and moved to a larger slot) on the next use
            }
        }

        /// compute_gain_and_connected through the block table of u (uniform edge weights), the scan otherwise
        template<bool t_uniform_e_weights, bool t_use_edge_cut, typename DistanceOracleT>
        inline weight_t gain_and_connected(const graph_t &g, const vertex_t u, const partition_t old_id,
                                           const partition_t new_id, bool &is_connected,
                                           const p_manager_t &p_manager, DistanceOracleT &d_oracle) {
            if constexpr (t_uniform_e_weights) {
                u16 len = m_gt_enabled ? m_gt_len[u] : GT_UNCACHEABLE;
                if (m_threads > 1 && m_gt_enabled && __atomic_load_n(&m_gt_dirty[u], __ATOMIC_RELAXED)) {
                    // clear before rebuilding: a move that lands after the clear sets the flag again
                    __atomic_store_n(&m_gt_dirty[u], (u8) 0, __ATOMIC_RELAXED);
                    __atomic_thread_fence(__ATOMIC_SEQ_CST);
                    if (len != GT_UNCACHEABLE) { len = GT_INVALID; __atomic_store_n(&m_gt_len[u], (u16) GT_INVALID, __ATOMIC_RELAXED); }
                }
                if (len == GT_INVALID && gt_build(g, u, p_manager)) { len = m_gt_len[u]; }
                if (len < GT_UNCACHEABLE) {
                    const u64 *e = &m_gt_arena[m_gt_off[u]];
                    weight_t delta = 0;
                    bool con = false;
                    for (u16 j = 0; j < len; ++j) {
                        const partition_t b = (partition_t) (e[j] & 0xFFFFFFFFULL);
                        const weight_t c = (weight_t) (e[j] >> 32);
                        con |= (b == new_id);
                        if constexpr (t_use_edge_cut) {
                            delta += c * ((weight_t) (b != old_id) - (weight_t) (b != new_id));
                        } else {
                            delta += c * (d_oracle.get(b, old_id) - d_oracle.get(b, new_id));
                        }
                    }
                    is_connected = con;
                    return delta;
                }
            }
            return compute_gain_and_connected<t_uniform_e_weights, t_use_edge_cut>(g, u, old_id, new_id, is_connected, p_manager, d_oracle);
        }

        static inline bool is_connected_to(const graph_t &g,
                                            const p_manager_t &p_manager,
                                            const vertex_t u,
                                            const partition_t id) {
            for (size_t i = g.neighborhoods[u]; i < g.neighborhoods[u + 1]; ++i) {
                if (p_manager[g.edges_v[i]] == id) return true;
            }
            return false;
        }

    public:
        QuotientGraphRefinement() = default;
        ~QuotientGraphRefinement() = default;

        size_t heap_bytes() const {
            size_t bytes = active_block_scheduling.heap_bytes() + d1_matcher.heap_bytes()
                         + block_adjacency.heap_bytes() + vertex_used.heap_bytes()
                         + m_dense_id.heap_bytes() + m_dense_epoch.heap_bytes();
            for (size_t i = 0; i < thread_moves.size(); ++i) {
                bytes += thread_moves[i].heap_bytes();
                bytes += thread_dense_to_vertex[i].heap_bytes();
            }
            for (size_t i = 0; i < thread_heap_u.size(); ++i) {
                bytes += thread_heap_u[i].heap_bytes() + thread_heap_v[i].heap_bytes();
                bytes += thread_seed_u[i].heap_bytes();
                bytes += thread_seed_v[i].heap_bytes();
            }
            return bytes;
        }

        void set_pool(MemoryPool *pool) {
            active_block_scheduling.set_pool(pool);
            d1_matcher.set_pool(pool);
            block_adjacency.set_pool(pool);
            vertex_used.set_pool(pool);
            m_dense_id.set_pool(pool);
            m_dense_epoch.set_pool(pool);
        }

        void initialize(const vertex_t t_n,
                        const vertex_t t_m,
                        const partition_t t_k,
                        const u64 t_threads,
                        const u64 t_seed,
                        const QuotientGraphRefinerConfiguration &t_config,
                        MemoryPool *pool = nullptr) {
            set_pool(pool);
            HEIPROMAP_PROFILE_SCOPE("misc", "SimpleQGRefinement", "initialize");

            m_n = t_n;
            m_m = t_m;
            m_k = t_k;
            m_threads = t_threads;
            config = t_config;

            rnd_engines.resize(m_threads);
            for (u64 t = 0; t < m_threads; ++t) {
                rnd_engines[t] = RandomEngine(t_seed + t);
            }

            active_block_scheduling.initialize(m_k, pool);
            d1_matcher.initialize(m_k, pool);
            block_adjacency.initialize(m_k, m_threads, pool);

            global_vertex_mark = 0;
            vertex_used.initialize(m_n, 0);
            m_conn_mask.initialize(m_n * CONN_WORDS, 0);

            m_dense_id.initialize(m_n);
            m_dense_epoch.initialize(m_n, 0);
            m_dense_global_epoch = 0;

            thread_moves.resize(m_threads);
            thread_heap_u.resize(m_threads);
            thread_heap_v.resize(m_threads);
            for (u64 t = 0; t < m_threads; ++t) {
                thread_moves[t].set_pool(pool);
                thread_heap_u[t].set_pool(pool);
                thread_heap_v[t].set_pool(pool);
            }
            thread_seed_u.resize(m_threads);
            thread_seed_v.resize(m_threads);
            thread_dense_to_vertex.resize(m_threads);
            for (u64 t = 0; t < m_threads; ++t) {
                thread_seed_u[t].set_pool(pool);
                thread_seed_v[t].set_pool(pool);
                thread_dense_to_vertex[t].set_pool(pool);
            }
        }

        template<typename DistanceOracleT>
        void refine(graph_t &g,
                    DistanceOracleT &d_oracle,
                    bv_manager_t &bv_manager,
                    p_manager_t &p_manager) {
            if (g.uniform_v_weights && g.uniform_e_weights) {
                refine_impl<true, true>(g, d_oracle, bv_manager, p_manager);
            } else if (g.uniform_v_weights) {
                refine_impl<true, false>(g, d_oracle, bv_manager, p_manager);
            } else if (g.uniform_e_weights) {
                refine_impl<false, true>(g, d_oracle, bv_manager, p_manager);
            } else {
                refine_impl<false, false>(g, d_oracle, bv_manager, p_manager);
            }
        }

        template<bool t_uniform_v_weights, bool t_uniform_e_weights, typename DistanceOracleT>
        void refine_impl(graph_t &g,
                         DistanceOracleT &d_oracle,
                         bv_manager_t &bv_manager,
                         p_manager_t &p_manager) {
            active_block_scheduling.reset(m_k);
            build_conn_masks(g, bv_manager, p_manager);
            m_gt_enabled = false;
            if constexpr (t_uniform_e_weights) {
                m_gt_enabled = m_k < ((partition_t) 1 << 32);
                if (m_gt_enabled) {
                    m_gt_len.initialize(m_n);
                    m_gt_cap.initialize(m_n);
                    m_gt_off.initialize(m_n);
                    m_gt_dirty.initialize(m_n, 0);
                    m_gt_arena_n = std::min<size_t>(GT_MAX_ENTRIES, (size_t) m_n * 12);
                    m_gt_arena.initialize(m_gt_arena_n);
                    std::fill_n(m_gt_len.get_ptr(), m_n, GT_INVALID);
                    std::fill_n(m_gt_cap.get_ptr(), m_n, (u16) 0);
                    m_gt_top = 0;
                }
            }

            std::vector<std::vector<std::pair<partition_t, partition_t>>> static_matchings;

            const u64 max_iterations = (config.coarse_iterations > 0 && (f64) g.n < config.coarse_n_per_block * (f64) m_k)
                                           ? std::min(config.max_iteration, config.coarse_iterations)
                                           : config.max_iteration;
            for (u64 iteration = 0; iteration < max_iterations; ++iteration) {
                HEIPROMAP_PROFILE_SCOPE("refinement", "SimpleQGRefinement", "recompute_adjacency");
                block_adjacency.compute(g, p_manager, bv_manager, m_threads);

                d1_matcher.reset_used_edges();
                bool positive_move_occurred = false;

                {
                    HEIPROMAP_PROFILE_SCOPE("refinement", "SimpleQGRefinement", "matching");
                    d1_matcher.compute_static_matchings(block_adjacency, p_manager, active_block_scheduling.active_this_round, static_matchings, 512 * 512, 8);
                }

                if (static_matchings.empty()) break;

                for (size_t round = 0; round < static_matchings.size(); ++round) {
                    const auto &matching = static_matchings[round];
                    if (matching.empty()) continue;

                    u32 base_mark = global_vertex_mark + 1;
                    global_vertex_mark += static_cast<u32>(matching.size());
                    m_dense_global_epoch++;
                    if (m_dense_global_epoch == 0) {
                        m_dense_epoch.initialize(m_n, 0);
                        m_dense_global_epoch = 1;
                    }

                    HEIPROMAP_PROFILE_SCOPE("refinement", "SimpleQGRefinement", "fm_pass");

                    #pragma omp parallel for num_threads(m_threads) schedule(dynamic)
                    for (size_t j = 0; j < matching.size(); ++j) {
                        const partition_t u_id = matching[j].first;
                        const partition_t v_id = matching[j].second;
                        const u64 tid = omp_get_thread_num();
                        const u32 mark = base_mark + static_cast<u32>(j);

                        const bool last_level_pair = config.use_edge_cut && d_oracle.last_level_pair(u_id, v_id);

                        bool improved;
                        if (last_level_pair) {
                            improved = refine_pair<t_uniform_v_weights, t_uniform_e_weights, true>(
                                g, d_oracle, bv_manager, p_manager,
                                u_id, v_id, mark,
                                thread_moves[tid], thread_heap_u[tid], thread_heap_v[tid],
                                thread_seed_u[tid], thread_seed_v[tid],
                                thread_dense_to_vertex[tid], rnd_engines[tid]);
                        } else {
                            improved = refine_pair<t_uniform_v_weights, t_uniform_e_weights, false>(
                                g, d_oracle, bv_manager, p_manager,
                                u_id, v_id, mark,
                                thread_moves[tid], thread_heap_u[tid], thread_heap_v[tid],
                                thread_seed_u[tid], thread_seed_v[tid],
                                thread_dense_to_vertex[tid], rnd_engines[tid]);
                        }

                        if (improved) {
                            active_block_scheduling.activate(u_id, v_id);
                            #pragma omp atomic write
                            positive_move_occurred = true;
                        }
                    }
                }

                if (!positive_move_occurred) break;

                active_block_scheduling.next_round();
            }
        }

    private:
        static inline u64 conn_bit(const partition_t id) { return u64(1) << (id & 63); }
        static inline size_t conn_word(const partition_t id) { return (id >> 6) & (CONN_WORDS - 1); }

        // every vertex is on the boundary of its own block only, so the blocks write disjoint masks
        void build_conn_masks(const graph_t &g, const bv_manager_t &bv_manager, const p_manager_t &p_manager) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "SimpleQGRefinement", "build_conn_masks");
            constexpr size_t CHUNK = 1 << 16;
            const size_t words = static_cast<size_t>(m_n) * CONN_WORDS;
            u64 *base = m_conn_mask.get_ptr();
            #pragma omp parallel for num_threads(m_threads) schedule(static) if (m_threads > 1 && words >= 4 * CHUNK)
            for (size_t c = 0; c < (words + CHUNK - 1) / CHUNK; ++c) {
                const size_t b = c * CHUNK, e = std::min(words, b + CHUNK);
                std::memset(base + b, 0, (e - b) * sizeof(u64));
            }
            #pragma omp parallel for num_threads(m_threads) schedule(dynamic, 4) if (m_threads > 1)
            for (partition_t b = 0; b < m_k; ++b) {
                for (const vertex_t x : bv_manager.boundary(b)) {
                    u64 *mask = &m_conn_mask[x * CONN_WORDS];
                    for (size_t i = g.neighborhoods[x]; i < g.neighborhoods[x + 1]; ++i) {
                        const partition_t nb = p_manager[g.edges_v[i]];
                        mask[conn_word(nb)] |= conn_bit(nb);
                    }
                }
            }
        }

        vertex_t get_or_assign_dense(const vertex_t v, AlignedArray<vertex_t> &dense_to_vertex,
                                     vertex_t &dense_counter) {
            if (m_dense_epoch[v] == m_dense_global_epoch) {
                return m_dense_id[v];
            }
            vertex_t did = dense_counter++;
            m_dense_id[v] = did;
            m_dense_epoch[v] = m_dense_global_epoch;
            dense_to_vertex[did] = v;
            return did;
        }

        template<bool t_uniform_v_weights, bool t_uniform_e_weights, bool t_use_edge_cut, typename DistanceOracleT>
        bool refine_pair(graph_t &g,
                         DistanceOracleT &d_oracle,
                         bv_manager_t &bv_manager,
                         p_manager_t &p_manager,
                         const partition_t u_id,
                         const partition_t v_id,
                         const u32 mark,
                         AlignedArray<vertex_t> &moves,
                         IndexedMaxHeap<weight_t> &heap_u,
                         IndexedMaxHeap<weight_t> &heap_v,
                         AlignedArray<std::pair<size_t, weight_t>> &seed_u,
                         AlignedArray<std::pair<size_t, weight_t>> &seed_v,
                         AlignedArray<vertex_t> &dense_to_vertex,
                         RandomEngine &rng) {
            const f64 alpha = config.alpha * (f64) d_oracle.get(u_id, v_id);
            const f64 beta = std::log(g.n) * (f64) d_oracle.get(u_id, v_id);

            const size_t estimated_capacity = p_manager.n_vertices[u_id] + p_manager.n_vertices[v_id];
            heap_u.ensure_capacity(estimated_capacity);
            heap_v.ensure_capacity(estimated_capacity);

            vertex_t dense_counter = 0;
            if (dense_to_vertex.size() < estimated_capacity) {
                dense_to_vertex.initialize(estimated_capacity);
            }
            if (seed_u.size() < estimated_capacity) {
                seed_u.initialize(estimated_capacity);
            }
            if (seed_v.size() < estimated_capacity) {
                seed_v.initialize(estimated_capacity);
            }

            // Seed heaps: batch insert with O(n) heapify
            vertex_t seed_u_size = 0;
            vertex_t seed_v_size = 0;
            const u64 bit_v = conn_bit(v_id);
            const u64 bit_u = conn_bit(u_id);
            const size_t word_v = conn_word(v_id);
            const size_t word_u = conn_word(u_id);
            for (const vertex_t u : bv_manager.boundary(u_id)) {
                if (!(m_conn_mask[u * CONN_WORDS + word_v] & bit_v)) continue;
                bool connected;
                weight_t delta = gain_and_connected<t_uniform_e_weights, t_use_edge_cut>(
                    g, u, u_id, v_id, connected, p_manager, d_oracle);
                if (connected) {
                    vertex_t did = get_or_assign_dense(u, dense_to_vertex, dense_counter);
                    seed_u[seed_u_size++] = {did, delta};
                }
            }

            for (const vertex_t v : bv_manager.boundary(v_id)) {
                if (!(m_conn_mask[v * CONN_WORDS + word_u] & bit_u)) continue;
                bool connected;
                weight_t delta = gain_and_connected<t_uniform_e_weights, t_use_edge_cut>(
                    g, v, v_id, u_id, connected, p_manager, d_oracle);
                if (connected) {
                    vertex_t did = get_or_assign_dense(v, dense_to_vertex, dense_counter);
                    seed_v[seed_v_size++] = {did, delta};
                }
            }

            heap_u.push_many_heapify(seed_u.get_ptr(), seed_u_size);
            heap_v.push_many_heapify(seed_v.get_ptr(), seed_v_size);
            const u64 n_init_moves = seed_u_size + seed_v_size;

            if (n_init_moves == 0) return false;

            weight_t curr_qap_gain = 0;
            weight_t max_qap_gain = 0;
            size_t best_idx = 0;

            u64 steps_since_last_improvement = 0;
            f64 qap_gain_mean = 0.0;
            f64 qap_gain_var = 0.0;

            const weight_t u_id_weight_initial = p_manager.get_bweight(u_id);
            const weight_t v_id_weight_initial = p_manager.get_bweight(v_id);
            bool best_is_balanced = (u_id_weight_initial <= p_manager.lmax[u_id] && v_id_weight_initial <= p_manager.lmax[v_id]);

            vertex_t moves_size = 0;
            if (moves.size() < estimated_capacity) {
                moves.initialize(estimated_capacity);
            }

            // FM exploration with lazy connectivity check
            while ((!heap_u.empty() || !heap_v.empty()) && moves_size < n_init_moves) {
                while (!heap_u.empty() && !is_connected_to(g, p_manager, dense_to_vertex[heap_u.top_key()], v_id)) { heap_u.pop(); }
                while (!heap_v.empty() && !is_connected_to(g, p_manager, dense_to_vertex[heap_v.top_key()], u_id)) { heap_v.pop(); }
                if (heap_u.empty() && heap_v.empty()) break;

                bool choose_u = true;

                if (heap_u.empty() || heap_v.empty()) {
                    choose_u = heap_v.empty();
                } else {
                    if (heap_v.top() > heap_u.top()) {
                        choose_u = false;
                    } else if (heap_v.top() == heap_u.top()) {
                        choose_u = rng.get_f32() < 0.5f;
                    }

                    const weight_t u_w = p_manager.get_bweight(u_id);
                    const weight_t v_w = p_manager.get_bweight(v_id);
                    if (u_w > p_manager.lmax[u_id] && u_w > v_w) { choose_u = true; }
                    if (v_w > p_manager.lmax[v_id] && v_w > u_w) { choose_u = false; }
                    if (u_w > p_manager.lmax[u_id] && v_w > p_manager.lmax[v_id] && u_w == v_w) {
                        choose_u = rng.get_f32() < 0.5f;
                    }
                }

                IndexedMaxHeap<weight_t> &heap = choose_u ? heap_u : heap_v;

                const vertex_t vertex = dense_to_vertex[heap.top_key()];
                const weight_t qap_delta = heap.top();
                const weight_t vertex_weight = t_uniform_v_weights ? 1 : g.v_weight(vertex);
                const partition_t vertex_id = choose_u ? u_id : v_id;
                const partition_t move_id = choose_u ? v_id : u_id;
                heap.pop();

                moves[moves_size++] = vertex;
                curr_qap_gain += qap_delta;

                const weight_t current_move_w = p_manager.get_bweight(move_id) + vertex_weight;
                const weight_t current_vertex_w = p_manager.get_bweight(vertex_id) - vertex_weight;
                const bool current_is_balanced = (current_move_w <= p_manager.lmax[move_id] && current_vertex_w <= p_manager.lmax[vertex_id]);

                bool update_best = false;
                if (current_is_balanced) {
                    if (!best_is_balanced || curr_qap_gain >= max_qap_gain) {
                        update_best = true;
                    }
                } else if (!best_is_balanced) {
                    const weight_t move_id_weight_initial = move_id == u_id ? u_id_weight_initial : v_id_weight_initial;
                    if (curr_qap_gain >= max_qap_gain && current_move_w <= std::max(move_id_weight_initial, p_manager.lmax[move_id])) {
                        update_best = true;
                    }
                }

                if (update_best) {
                    best_idx = moves_size;
                    max_qap_gain = curr_qap_gain;
                    best_is_balanced = current_is_balanced;
                    steps_since_last_improvement = 0;
                    qap_gain_mean = 0.0;
                    qap_gain_var = 0.0;
                }

                p_manager.move_serial(vertex, vertex_weight, vertex_id, move_id);
                vertex_used[vertex] = mark;

                steps_since_last_improvement++;
                const f64 new_mean = qap_gain_mean + ((f64) qap_delta - qap_gain_mean) / (f64) steps_since_last_improvement;
                const f64 new_var = (qap_gain_var + ((f64) qap_delta - qap_gain_mean) * ((f64) qap_delta - new_mean)) / (f64) steps_since_last_improvement;
                qap_gain_mean = new_mean;
                qap_gain_var = new_var;

                if (config.use_preemptive_exit) {
                    if (steps_since_last_improvement > config.min_n_steps &&
                        (f64) steps_since_last_improvement * qap_gain_mean * qap_gain_mean > alpha * qap_gain_var + beta) {
                        break;
                    }
                }

                // Update neighbor gains
                for (size_t i = g.neighborhoods[vertex]; i < g.neighborhoods[vertex + 1]; ++i) {
                    const vertex_t neighbor = g.edges_v[i];
                    if (vertex_used[neighbor] == mark) continue;

                    const partition_t neighbor_id = p_manager[neighbor];
                    if (neighbor_id != u_id && neighbor_id != v_id) continue;

                    const partition_t new_id = neighbor_id == vertex_id ? move_id : vertex_id;

                    // Neighbor already queued: its gain only changes through the edge to the moved
                    // vertex (vertex_id -> move_id), so update it in O(1) instead of rescanning.
                    // Stale connectivity is handled lazily when the entry reaches the top.
                    IndexedMaxHeap<weight_t> &nheap = neighbor_id == u_id ? heap_u : heap_v;
                    if (m_dense_epoch[neighbor] == m_dense_global_epoch) {
                        const vertex_t qid = m_dense_id[neighbor];
                        if (qid < nheap.capacity() && nheap.entry_exists(qid)) {
                            auto term = [&](const partition_t p) -> weight_t {
                                if constexpr (t_use_edge_cut) {
                                    return (weight_t) (p != neighbor_id) - (weight_t) (p != new_id);
                                } else {
                                    return d_oracle.get(p, neighbor_id) - d_oracle.get(p, new_id);
                                }
                            };
                            weight_t inc = term(move_id) - term(vertex_id);
                            if constexpr (!t_uniform_e_weights) { inc *= g.edge_w(i); }
                            if (inc != 0) { nheap.increment(qid, inc); }
                            continue;
                        }
                    }
                    // Not queued: it can only have become connected if the moved vertex entered new_id.
                    if (move_id != new_id) continue;

                    bool is_connected;
                    weight_t new_delta = compute_gain_and_connected<t_uniform_e_weights, t_use_edge_cut>(
                        g, neighbor, neighbor_id, new_id, is_connected, p_manager, d_oracle);

                    if (!is_connected) continue;

                    if (dense_counter >= dense_to_vertex.size()) {
                        AlignedArray<vertex_t> new_dtv(dense_to_vertex.get_pool());
                        new_dtv.initialize(dense_counter * 2);
                        std::memcpy(new_dtv.get_ptr(), dense_to_vertex.get_ptr(), dense_counter * sizeof(vertex_t));
                        dense_to_vertex = std::move(new_dtv);
                    }
                    vertex_t ndid = get_or_assign_dense(neighbor, dense_to_vertex, dense_counter);
                    if (ndid >= heap_u.capacity()) {
                        heap_u.grow(dense_counter);
                        heap_v.grow(dense_counter);
                    }

                    if (neighbor_id == u_id) {
                        heap_u.push_update(ndid, new_delta);
                    } else {
                        heap_v.push_update(ndid, new_delta);
                    }
                }
            }

            // Revert all moves
            for (size_t i = 0; i < moves_size; i++) {
                const vertex_t vertex = moves[moves_size - 1 - i];
                const weight_t vertex_weight = t_uniform_v_weights ? 1 : g.v_weight(vertex);
                const partition_t vertex_id = p_manager[vertex];
                const partition_t move_id = u_id == vertex_id ? v_id : u_id;
                vertex_used[vertex] = global_vertex_mark - 1;
                p_manager.move_serial(vertex, vertex_weight, vertex_id, move_id);
            }

            // Apply moves up to best_idx
            for (size_t i = 0; i < best_idx; ++i) {
                const vertex_t vertex = moves[i];
                const weight_t vertex_weight = t_uniform_v_weights ? 1 : g.v_weight(vertex);
                const partition_t vertex_id = p_manager[vertex];
                const partition_t move_id = u_id == vertex_id ? v_id : u_id;
                vertex_used[vertex] = mark;

                bv_manager.move(g, p_manager, vertex, vertex_id, move_id);
                p_manager.move_serial(vertex, vertex_weight, vertex_id, move_id);
                const u64 nb = conn_bit(move_id);
                const size_t nb_word = conn_word(move_id);
                // the moved vertex's neighbors may all sit in the block it just left
                __atomic_fetch_or(&m_conn_mask[vertex * CONN_WORDS + conn_word(vertex_id)], conn_bit(vertex_id), __ATOMIC_RELAXED);
                for (size_t e = g.neighborhoods[vertex]; e < g.neighborhoods[vertex + 1]; ++e) {
                    const vertex_t x = g.edges_v[e];
                    __atomic_fetch_or(&m_conn_mask[x * CONN_WORDS + nb_word], nb, __ATOMIC_RELAXED);
                    if constexpr (t_uniform_e_weights) {
                        // only the owner of x's block may touch its table; others flag it below
                        if (m_gt_enabled && __atomic_load_n(&m_gt_len[x], __ATOMIC_RELAXED) < GT_UNCACHEABLE) {
                            const partition_t xb = p_manager[x];
                            if (m_threads == 1 || ((xb == u_id || xb == v_id) && !__atomic_load_n(&m_gt_dirty[x], __ATOMIC_RELAXED))) {
                                gt_update(x, (u32) vertex_id, (u32) move_id);
                            }
                        }
                    }
                }
            }

            if constexpr (t_uniform_e_weights) {
                if (m_gt_enabled && m_threads > 1) {
                    // tables that other threads built while our (tentative, partly reverted) moves were in flight
                    // are stale once these vertices settle: flag every foreign neighbour of every vertex we touched
                    __atomic_thread_fence(__ATOMIC_SEQ_CST);
                    for (size_t i = 0; i < moves_size; ++i) {
                        const vertex_t vertex = moves[i];
                        for (size_t e = g.neighborhoods[vertex]; e < g.neighborhoods[vertex + 1]; ++e) {
                            const vertex_t x = g.edges_v[e];
                            const partition_t xb = p_manager[x];
                            if (xb != u_id && xb != v_id) { gt_mark_dirty(x); }
                        }
                    }
                }
            }

            return max_qap_gain > 0;
        }
    };
}

#endif //HEIPROMAP_SIMPLE_QUOTIENT_GRAPH_REFINEMENT_H
