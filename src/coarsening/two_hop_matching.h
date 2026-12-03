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

#ifndef HEIPROMAP_TWO_HOP_MATCHING_H
#define HEIPROMAP_TWO_HOP_MATCHING_H

#include <vector>

#include "../definitions.h"
#include "../datastructures/csr_graph.h"
#include "../datastructures/partition_manager.h"
#include "../utility/profiler.h"

namespace HeiProMap {
    // Two-hop matching for stalled levels, ported from GPU-HeiPa (coarsening/two_hop_matching.h). Post-pass over a
    // matching given as mate[] (NONE = unmatched). Each stage only runs while more than a quarter of the vertices is
    // unmatched: leaves (degree 1) sharing their neighbour, twins (same neighbourhood hash), and relatives (sharing
    // their lowest-degree neighbour). Hubs are not excluded: on the CPU the atomic contention is harmless.
    class TwoHopMatching {
        static constexpr vertex_t NONE = static_cast<vertex_t>(-1);
        std::vector<vertex_t> slot; // per key vertex: one vertex waiting for a partner

        static vertex_t count_unmatched(const std::vector<vertex_t> &mate, u64 threads) {
            vertex_t c = 0;
            #pragma omp parallel for num_threads(threads) reduction(+ : c)
            for (size_t u = 0; u < mate.size(); ++u) c += mate[u] == NONE;
            return c;
        }

        // pairs u with the vertex waiting in the slot, or lets u wait there
        static void pair_at(const graph_t &g, const p_manager_t &p_manager, std::vector<vertex_t> &mate, weight_t lmax, vertex_t &slot_ref, vertex_t u) {
            while (true) {
                vertex_t w = __atomic_load_n(&slot_ref, __ATOMIC_ACQUIRE);
                if (w == NONE) {
                    if (__atomic_compare_exchange_n(&slot_ref, &w, u, false, __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE)) return;
                } else {
                    if (p_manager[u] != p_manager[w] || g.v_weight(u) + g.v_weight(w) > lmax) return;
                    if (__atomic_compare_exchange_n(&slot_ref, &w, NONE, false, __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE)) {
                        __atomic_store_n(&mate[u], w, __ATOMIC_RELAXED);
                        __atomic_store_n(&mate[w], u, __ATOMIC_RELAXED);
                        return;
                    }
                }
            }
        }

        // pairs unmatched vertices with equal key(u); key(u) is a vertex id or NONE
        template<typename Key>
        void match_by_vertex_key(const graph_t &g, const p_manager_t &p_manager, std::vector<vertex_t> &mate, weight_t lmax, u64 threads, Key &&key) {
            slot.assign(g.n, NONE);
            #pragma omp parallel for num_threads(threads) schedule(dynamic, 4096)
            for (vertex_t u = 0; u < g.n; ++u) {
                if (__atomic_load_n(&mate[u], __ATOMIC_RELAXED) != NONE) continue;
                const vertex_t x = key(u);
                if (x == NONE) continue;
                pair_at(g, p_manager, mate, lmax, slot[x], u);
            }
        }

        std::vector<u64> m_hash;          // per vertex: hash of its neighbourhood, 0 = not a candidate
        std::vector<u64> m_table_hash;    // open addressing, 0 = empty
        std::vector<vertex_t> m_table_v;  // per table entry: one vertex waiting for a partner

        void match_twins(const graph_t &g, const p_manager_t &p_manager, std::vector<vertex_t> &mate, weight_t lmax, u64 threads) {
            m_hash.resize(g.n);
            size_t candidates = 0;
            #pragma omp parallel for num_threads(threads) schedule(dynamic, 1024) reduction(+ : candidates)
            for (vertex_t u = 0; u < g.n; ++u) {
                m_hash[u] = 0;
                if (mate[u] != NONE || g.neighborhoods[u + 1] - g.neighborhoods[u] < 2) continue;
                u64 h = 0;
                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                    u64 x = (static_cast<u64>(g.edges_v[j]) + 1) * 0x9E3779B97F4A7C15ULL;
                    h += x ^ (x >> 29);
                }
                m_hash[u] = h | 1;
                ++candidates;
            }
            if (candidates < 2) return;

            size_t size = 1;
            while (size < 2 * candidates) size <<= 1;
            const size_t mask = size - 1;
            m_table_hash.resize(size);
            m_table_v.resize(size);
            #pragma omp parallel for num_threads(threads) schedule(static)
            for (size_t i = 0; i < size; ++i) {
                m_table_hash[i] = 0;
                m_table_v[i] = NONE;
            }

            #pragma omp parallel for num_threads(threads) schedule(dynamic, 1024)
            for (vertex_t u = 0; u < g.n; ++u) {
                const u64 h = m_hash[u];
                if (h == 0) continue;
                size_t i = (h >> 17) & mask;
                while (true) {
                    u64 cur = __atomic_load_n(&m_table_hash[i], __ATOMIC_ACQUIRE);
                    if (cur == 0 && __atomic_compare_exchange_n(&m_table_hash[i], &cur, h, false, __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE)) break;
                    if (cur == h) break;
                    i = (i + 1) & mask;
                }
                pair_at(g, p_manager, mate, lmax, m_table_v[i], u);
            }
        }

    public:
        void match(const graph_t &g, const p_manager_t &p_manager, std::vector<vertex_t> &mate, weight_t lmax, u64 threads) {
            const auto stalled = [&] { return count_unmatched(mate, threads) > g.n / 4; };
            if (!stalled()) return;

            {
            HEIPROMAP_PROFILE_SCOPE("coarsening", "TwoHop", "leaf");
            match_by_vertex_key(g, p_manager, mate, lmax, threads, [&](vertex_t u) {
                return g.neighborhoods[u + 1] - g.neighborhoods[u] == 1 ? static_cast<vertex_t>(g.edges_v[g.neighborhoods[u]]) : NONE;
            });
            }
            if (!stalled()) return;

            {
            HEIPROMAP_PROFILE_SCOPE("coarsening", "TwoHop", "twin");
            match_twins(g, p_manager, mate, lmax, threads);
            }
            if (!stalled()) return;

            HEIPROMAP_PROFILE_SCOPE("coarsening", "TwoHop", "relative");
            match_by_vertex_key(g, p_manager, mate, lmax, threads, [&](vertex_t u) {
                vertex_t best = NONE;
                size_t best_deg = 0;
                weight_t best_w = 0;
                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                    const vertex_t v = g.edges_v[j];
                    const size_t deg = g.neighborhoods[v + 1] - g.neighborhoods[v];
                    if (best == NONE || deg < best_deg || (deg == best_deg && g.edge_w(j) > best_w)) {
                        best = v;
                        best_deg = deg;
                        best_w = g.edge_w(j);
                    }
                }
                return best;
            });
        }
    };
}

#endif
