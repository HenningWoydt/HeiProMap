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

#ifndef HEIPROMAP_GRID_DISTANCE_ORACLE_H
#define HEIPROMAP_GRID_DISTANCE_ORACLE_H

#include <vector>
#include <cmath>

#include "../utility/aligned_array.h"
#include "../utility/mapping.h"
#include "../definitions.h"
#include "../utility/macros.h"
#include "../utility/utils.h"
#include "../utility/profiler.h"
#include "../datastructures/csr_graph.h"

namespace HeiProMap {
    class GridDistanceOracle {
        struct Level {
            CSRGraph topology;
            size_t W = 1;
            u64 inv_W = 0; // ceil(2^64 / W) for fast exact division when W >= 2 and id < 2^32
        };

        static u64 compute_inv_W(const size_t W) {
            if (W < 2) { return 0; }
            return static_cast<u64>(((__uint128_t{1} << 64) + static_cast<__uint128_t>(W) - 1) /
                                    static_cast<__uint128_t>(W));
        }

        std::vector<Level> m_levels;
        std::vector<Mapping> m_mappings; // m_mappings[i]: level[i] (fine) -> level[i+1] (coarse)

        // Smallest prime factor of n (1 for n <= 1).
        static size_t smallest_prime_factor(const size_t n) {
            if (n <= 1) { return 1; }
            for (size_t p = 2; p * p <= n; ++p) {
                if (n % p == 0) { return p; }
            }
            return n;
        }

        // Largest prime factor used as a block size. Beyond it (and for prime lengths, where the factor would
        // merge the whole axis) an axis is halved instead, rounding up.
        static constexpr size_t kMaxBlock = 5;

        // Number of cells merged along an axis of the given length in one coarsening step: its smallest prime factor,
        // so that the axis divides evenly, or 2 if that factor is too large or the length is prime.
        static size_t block_size(const size_t length) {
            if (length <= 1) { return 1; }
            const size_t p = smallest_prime_factor(length);
            return (p < length && p <= kMaxBlock) ? p : 2;
        }

        static size_t height(const Level &lvl) { return (lvl.topology.n + lvl.W - 1) / lvl.W; }

        static size_t infer_W(const CSRGraph &g) {
            for (size_t i = 1; i < g.n; ++i) {
                if (g.neighborhoods[i + 1] - g.neighborhoods[i] == 2) {
                    return i + 1;
                }
            }
            return 1;
        }

    public:
        // Grid width of a topology graph given in row-major cell order.
        static size_t grid_width(const CSRGraph &topology) { return infer_W(topology); }

        void initialize(CSRGraph topology, size_t /*max_threads*/) {
            HEIPROMAP_PROFILE_SCOPE("misc", "GridDistanceOracle", "initialize");
            m_levels.clear();
            m_mappings.clear();

            Level lvl;
            lvl.topology = std::move(topology);
            lvl.topology.infer_grid_coords();
            lvl.W = infer_W(lvl.topology);
            lvl.inv_W = compute_inv_W(lvl.W);
            m_levels.push_back(std::move(lvl));
        }

        // Current number of partitions (= topology nodes at current level).
        partition_t current_k() const { return m_levels.back().topology.n; }

        // Width of the current grid level (number of columns).
        partition_t current_W() const { return static_cast<partition_t>(m_levels.back().W); }

        // k at the next finer level (valid only when depth() > 0).
        partition_t fine_k() const { return m_levels[m_levels.size() - 2].topology.n; }

        const CSRGraph &current_topology() const { return m_levels.back().topology; }

        // Topology at the next finer level (valid only when depth() > 0).
        const CSRGraph &fine_topology() const { return m_levels[m_levels.size() - 2].topology; }

        // Number of coarsenings applied so far.
        size_t depth() const { return m_levels.size() - 1; }

        bool can_coarsen(const size_t min_k = 64) const { return m_levels.back().topology.n > min_k; }

        // Push one coarser level onto the stack. Every axis is merged in blocks of its smallest prime factor (see
        // block_size), so a W x H grid becomes ceil(W / bx) x ceil(H / by); each coarse cell has up to bx * by children.
        void coarsen() {
            HEIPROMAP_PROFILE_SCOPE("misc", "GridDistanceOracle", "coarsen");
            const Level &cur = m_levels.back();
            const size_t W_old = cur.W;
            const size_t H_old = height(cur);
            const size_t bx = block_size(W_old);
            const size_t by = block_size(H_old);
            const size_t W_new = (W_old + bx - 1) / bx;
            const size_t H_new = (H_old + by - 1) / by;
            const size_t coarse_n = W_new * H_new;

            Mapping mapping;
            mapping.initialize(cur.topology.n);
            mapping.set_coarse_n(coarse_n);
            for (vertex_t u = 0; u < cur.topology.n; ++u) {
                vertex_t x_new = (u % W_old) / bx;
                vertex_t y_new = (u / W_old) / by;
                mapping.set(u, y_new * W_new + x_new);
            }

            Level coarse_lvl;
            coarse_lvl.topology.contract_topology(cur.topology, mapping, CSRGraph::ContractionMode::MAX);
            coarse_lvl.W = W_new;
            coarse_lvl.inv_W = compute_inv_W(W_new);

            m_mappings.push_back(std::move(mapping));
            m_levels.push_back(std::move(coarse_lvl));
        }

        // The mapping from the current finest level to the next coarser level.
        // Valid only when depth() > 0. Use before calling uncoarsen().
        const Mapping &top_mapping() const { return m_mappings.back(); }

        // Pop the current coarsest level, returning to the previous finer one.
        void uncoarsen() {
            HEIPROMAP_PROFILE_SCOPE("misc", "GridDistanceOracle", "uncoarsen");
            m_levels.pop_back();
            m_mappings.pop_back();
        }

        weight_t get(partition_t u_id, partition_t v_id) const {
            return get(u_id, v_id, 0);
        }

        weight_t get(partition_t u_id, partition_t v_id, size_t /*thread_id*/) const {
            if (u_id == v_id) return 0;
            const Level &lvl = m_levels.back();
            const size_t W = lvl.W;
            if (__builtin_expect(W >= 2 && static_cast<u64>(u_id) < (u64{1} << 32) && static_cast<u64>(v_id) < (u64{1} << 32), 1)) {
                const u64 inv = lvl.inv_W;
                const partition_t uy = static_cast<partition_t>((static_cast<__uint128_t>(u_id) * inv) >> 64);
                const partition_t vy = static_cast<partition_t>((static_cast<__uint128_t>(v_id) * inv) >> 64);
                const partition_t ux = u_id - uy * W;
                const partition_t vx = v_id - vy * W;
                const partition_t dx = (ux > vx) ? (ux - vx) : (vx - ux);
                const partition_t dy = (uy > vy) ? (uy - vy) : (vy - uy);
                return static_cast<weight_t>(dx + dy);
            }
            if (W > 0) {
                partition_t dx = (u_id % W > v_id % W) ? (u_id % W - v_id % W) : (v_id % W - u_id % W);
                partition_t dy = (u_id / W > v_id / W) ? (u_id / W - v_id / W) : (v_id / W - u_id / W);
                return static_cast<weight_t>(dx + dy);
            }
            return 1;
        }

        partition_t get_h(partition_t /*u_id*/, partition_t /*v_id*/) const { return 0; }
        partition_t get_k() const { return current_k(); }
        bool last_level_pair(partition_t /*u_id*/, partition_t /*v_id*/) const { return false; }
    };
}

#endif //HEIPROMAP_GRID_DISTANCE_ORACLE_H
