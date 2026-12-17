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

#ifndef HEIPROMAP_JET_REFINEMENT_H
#define HEIPROMAP_JET_REFINEMENT_H

#include <algorithm>
#include <limits>
#include <memory>
#include <vector>
#include <omp.h>
#include <parallel/algorithm>

#include "../definitions.h"
#include "../datastructures/csr_graph.h"
#include "../datastructures/partition_manager.h"
#include "../datastructures/boundary_vertex_manger.h"
#include "../utility/profiler.h"

namespace HeiProMap {
    // CPU port of GPU-HeiPa's ProMap Jet label propagation (refinement/promap_jet_label_propagation.h). In every
    // iteration all unlocked vertices pick their best adjacent block (small losses allowed), an "afterburner" keeps
    // the moves that still pay off if the higher-gain neighbours move first, and the kept moves are applied at once.
    // The best partition seen is returned. Overload is repaired by a rebalancing step (one routine here: candidates
    // ranked by loss per weight, applied in order while the target has room).
    class JetRefinement {
        static constexpr u32 NO_PART = std::numeric_limits<u32>::max();
        static constexpr weight_t NO_GAIN = std::numeric_limits<weight_t>::min();
        static constexpr u32 MAX_ITERATIONS = 3;  // iterations without a clear improvement; GPU-HeiPa uses 12, too slow here (k = 128: 3 costs no extra time)
        static constexpr f64 PHI = 0.999;
        static constexpr f64 GAMMA = 1.0;         // a move with loss L is kept if L < GAMMA * (current cost of u)

        static constexpr size_t PARALLEL_MIN = 4096; // shorter loops stay serial
        static constexpr size_t FILTER_BLOCKS_PER_THREAD = 8;
        static constexpr size_t RB_CHUNKS_PER_THREAD = 4;

        // grow-only array without initialization: no serial zero-fill, pages are first touched by the parallel loops
        template<typename T>
        struct Buffer {
            std::unique_ptr<T[]> data;
            size_t capacity = 0;

            void ensure(const size_t n) {
                if (n <= capacity) return;
                data.reset(new T[n]);
                capacity = n;
            }

            T &operator[](const size_t i) { return data[i]; }
            const T &operator[](const size_t i) const { return data[i]; }
        };

        u64 m_threads = 1;
        u64 m_seed = 0;
        partition_t m_k = 0;

        Buffer<u32> m_part, m_best, m_old, m_dest, m_cache;
        Buffer<weight_t> m_gain, m_cache_gain;
        std::vector<weight_t> m_bweight;
        Buffer<u8> m_locked, m_in_moves, m_is_active;
        // vertices that may have a move: all that are not known to prefer their own block (superset of the boundary)
        std::vector<vertex_t> m_active;
        std::vector<vertex_t> m_candidates, m_moves, m_scratch;
        std::vector<std::vector<vertex_t> > m_chunks;
        std::vector<u32> m_rb_bucket, m_rb_dest;
        std::vector<weight_t> m_rb_local, m_rb_hist;
        weight_t m_rb_opt = 0;

        u64 tie_hash(const vertex_t u, const u32 b) const {
            u64 x = (static_cast<u64>(u) * 0x9E3779B97F4A7C15ULL) ^ (static_cast<u64>(b) + m_seed);
            x ^= x >> 30; x *= 0xBF58476D1CE4E5B9ULL;
            x ^= x >> 27; x *= 0x94D049BB133111EBULL;
            return x ^ (x >> 31);
        }

        // out = the elements get(0), ..., get(n - 1) that satisfy take, in this order; out must not be the input
        template<typename G, typename F>
        void filter(const size_t n, G &&get, std::vector<vertex_t> &out, F &&take) {
            if (m_threads == 1 || n < PARALLEL_MIN) {
                out.clear();
                for (size_t i = 0; i < n; ++i) if (const vertex_t u = get(i); take(u)) out.push_back(u);
                return;
            }
            // blocks of consecutive elements, handed out dynamically (the cost per element varies a lot); the results are
            // concatenated in block order, so the output does not depend on the number of threads
            const size_t blocks = m_threads * FILTER_BLOCKS_PER_THREAD;
            const size_t block_size = (n + blocks - 1) / blocks;
            m_chunks.resize(blocks);
            std::vector<size_t> offset(blocks + 1, 0);
            #pragma omp parallel num_threads(m_threads)
            {
                std::vector<vertex_t> local; // private: the headers of m_chunks share cache lines
                #pragma omp for schedule(dynamic, 1)
                for (size_t b = 0; b < blocks; ++b) {
                    local.swap(m_chunks[b]);
                    local.clear();
                    const size_t hi = std::min(n, (b + 1) * block_size);
                    for (size_t i = std::min(n, b * block_size); i < hi; ++i) if (const vertex_t u = get(i); take(u)) local.push_back(u);
                    m_chunks[b].swap(local);
                }
                #pragma omp single
                {
                    for (size_t b = 0; b < blocks; ++b) offset[b + 1] = offset[b] + m_chunks[b].size();
                    out.resize(offset[blocks]);
                }
                #pragma omp for schedule(static, 1)
                for (size_t b = 0; b < blocks; ++b) std::copy(m_chunks[b].begin(), m_chunks[b].end(), out.begin() + offset[b]);
            }
        }

        template<typename T>
        void copy_array(const Buffer<T> &from, Buffer<T> &to, const size_t n) const {
            #pragma omp parallel for num_threads(m_threads) schedule(static) if (n >= PARALLEL_MIN)
            for (size_t i = 0; i < n; ++i) to[i] = from[i];
        }

        // adjacent blocks of one vertex, rebuilt from the neighbor list whenever they are needed
        struct Conn {
            std::vector<u32> slot, ids;
            std::vector<weight_t> weights;
            u32 size = 0;

            explicit Conn(const partition_t k) : slot(k, 0), ids(k), weights(k) {}
        };

        void connect(const graph_t &g, const vertex_t u, Conn &c) const {
            u32 size = 0;
            for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                const u32 b = m_part[g.edges_v[j]];
                const weight_t w = g.uniform_e_weights ? 1 : g.edge_w(j);
                if (c.slot[b] == 0) {
                    c.ids[size] = b;
                    c.weights[size] = w;
                    c.slot[b] = ++size;
                } else {
                    c.weights[c.slot[b] - 1] += w;
                }
            }
            for (u32 i = 0; i < size; ++i) c.slot[c.ids[i]] = 0;
            c.size = size;
        }

        bool is_inner(const graph_t &g, const vertex_t u) const {
            const u32 own = m_part[u];
            for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                if (m_part[g.edges_v[j]] != own) return false;
            }
            return true;
        }

        template<typename DistanceOracleT>
        weight_t cost_in(const Conn &c, const u32 b, DistanceOracleT &d_oracle) const {
            weight_t cost = 0;
            for (u32 i = 0; i < c.size; ++i) cost += c.weights[i] * d_oracle.get(b, c.ids[i]);
            return cost;
        }

        // label propagation step: fills m_moves, m_dest
        template<typename DistanceOracleT>
        void select_lp(const graph_t &g, DistanceOracleT &d_oracle) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "Jet", "select");
            const size_t na = m_active.size();
            {
            HEIPROMAP_PROFILE_SCOPE("refinement", "Jet", "pick");
            #pragma omp parallel num_threads(m_threads)
            {
            Conn conn(m_k);
            #pragma omp for schedule(dynamic, 1024)
            for (size_t a = 0; a < na; ++a) {
                const vertex_t u = m_active[a];
                u32 best = m_cache[u];
                weight_t gain = m_cache_gain[u];
                if (best == NO_PART) { // not cached
                    const u32 own = m_part[u];
                    connect(g, u, conn);
                    best = own;
                    if (!(conn.size == 0 || (conn.size == 1 && conn.ids[0] == own))) {
                        const weight_t own_cost = cost_in(conn, own, d_oracle);
                        weight_t best_delta = NO_GAIN;
                        u64 best_hash = 0;
                        for (u32 i = 0; i < conn.size; ++i) {
                            const u32 b = conn.ids[i];
                            if (b == own) continue;
                            const weight_t delta = own_cost - cost_in(conn, b, d_oracle);
                            if (delta < best_delta) continue;
                            const u64 h = tie_hash(u, b);
                            if (delta > best_delta || h > best_hash) { best_delta = delta; best = b; best_hash = h; }
                        }
                        if (best != own && (best_delta >= 0 || static_cast<f64>(-best_delta) < GAMMA * static_cast<f64>(own_cost))) {
                            gain = best_delta;
                        } else {
                            best = own;
                        }
                    }
                    m_cache[u] = best;
                    m_cache_gain[u] = gain;
                }
                m_dest[u] = best;
                if (best != m_part[u] && !m_locked[u]) {
                    m_gain[u] = gain;
                } else {
                    m_gain[u] = NO_GAIN;
                    m_locked[u] = 0;
                }
            }
            }
            }
            filter(na, [&](const size_t i) { return m_active[i]; }, m_candidates, [&](const vertex_t u) { return m_gain[u] != NO_GAIN; });

            // afterburner: would the move still pay off if all higher-priority neighbours moved first?
            const size_t nc = m_candidates.size();
            {
            HEIPROMAP_PROFILE_SCOPE("refinement", "Jet", "afterburner");
            #pragma omp parallel for num_threads(m_threads) schedule(dynamic, 256)
            for (size_t c = 0; c < nc; ++c) {
                const vertex_t u = m_candidates[c];
                const weight_t u_gain = m_gain[u];
                const u32 from = m_part[u], to = m_dest[u];
                weight_t change = 0;
                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                    const vertex_t v = g.edges_v[j];
                    const weight_t v_gain = m_gain[v];
                    if (v_gain == NO_GAIN || !(v_gain > u_gain || (v_gain == u_gain && v < u))) continue;
                    const u32 v_from = m_part[v], v_to = m_dest[v];
                    const weight_t w = g.uniform_e_weights ? 1 : g.edge_w(j);
                    change += w * ((d_oracle.get(from, v_to) - d_oracle.get(to, v_to)) - (d_oracle.get(from, v_from) - d_oracle.get(to, v_from)));
                }
                m_in_moves[u] = u_gain + change >= 0;
            }
            }
            filter(nc, [&](const size_t i) { return m_candidates[i]; }, m_moves, [&](const vertex_t u) { return m_in_moves[u] != 0; });
            const size_t nm = m_moves.size();
            #pragma omp parallel for num_threads(m_threads) schedule(static) if (nm >= PARALLEL_MIN)
            for (size_t i = 0; i < nm; ++i) {
                m_locked[m_moves[i]] = 1;
                m_in_moves[m_moves[i]] = 0;
            }
            // drop the vertices that prefer their own block; they come back when a neighbour moves
            filter(na, [&](const size_t i) { return m_active[i]; }, m_scratch, [&](const vertex_t u) {
                const bool keep = m_dest[u] != m_part[u] || m_locked[u];
                if (!keep) m_is_active[u] = 0;
                return keep;
            });
            m_active.swap(m_scratch);
        }

        static constexpr u32 RB_BUCKETS = 50, RB_MID = 25;

        // GPU-HeiPa's ProMap_gain_bucket: log_1.5 buckets of the loss per unit weight; 0: gain > 0, 1: gain == 0
        static u32 gain_bucket(const weight_t gx, const weight_t vw) {
            if (gx > 0) return 0;
            if (gx == 0) return 1;
            const float gm = static_cast<float>(-gx) / static_cast<float>(std::max<weight_t>(vw, 1));
            constexpr float INV_LOG2_1P5 = 1.0f / 0.5849625007211562f;
            constexpr float EPS = 1e-6f;
            int bk = RB_MID;
            if (gm < 1.0f) {
                bk -= static_cast<int>(std::ceil(-std::log2(gm) * INV_LOG2_1P5 - EPS));
                if (bk < 2) bk = 2;
            } else {
                bk += static_cast<int>(std::ceil(std::log2(gm) * INV_LOG2_1P5 - EPS));
                if (bk > static_cast<int>(RB_BUCKETS) - 1) bk = RB_BUCKETS - 1;
            }
            return static_cast<u32>(bk);
        }

        // Port of GPU-HeiPa's ProMap_rebalance_strong, no sorting: the candidates of an overloaded block are ranked by
        // histogram buckets of their loss (prefix sums over the buckets), the lowest ranks are evicted until the excess
        // is gone, and the evicted weight is laid out over the free space of the other blocks in block order.
        // weak variant (GPU-HeiPa ProMap_rebalance_weak, used for the first rebalancing round): the destination is the best
        // adjacent block with room (else an underloaded block), all candidates are ranked and evicted the same way.
        // The ranks do not depend on the number of threads.
        template<typename DistanceOracleT>
        void select_rebalance(const graph_t &g, const p_manager_t &p_manager, DistanceOracleT &d_oracle, const bool weak) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "Jet", "rebalance");
            const vertex_t n = g.n;
            const size_t k = m_k;
            const size_t NB = static_cast<size_t>(k) * RB_BUCKETS;
            std::vector<weight_t> excess(k, 0), border(k, 0), cap(k, 0), lmaxv(k, 0), tops(k, 0);
            std::vector<u32> under;
            weight_t max_cap = 0;
            {
            HEIPROMAP_PROFILE_SCOPE("refinement", "JetRb", "1_setup");
            weight_t total = 0;
            for (u32 b = 0; b < k; ++b) total += m_bweight[b];
            const weight_t opt = (total + static_cast<weight_t>(k) - 1) / static_cast<weight_t>(k);
            for (u32 b = 0; b < k; ++b) {
                lmaxv[b] = p_manager.lmax[b];
                excess[b] = std::max<weight_t>(0, m_bweight[b] - lmaxv[b]);
                const weight_t top = weak ? std::max<weight_t>(static_cast<weight_t>(0.99 * static_cast<f64>(lmaxv[b])), lmaxv[b] - 100)
                                          : std::max<weight_t>(opt + 1, static_cast<weight_t>(0.99 * static_cast<f64>(lmaxv[b])));
                tops[b] = top;
                if (weak && m_bweight[b] < top) under.push_back(b);
                cap[b] = std::max<weight_t>(0, top - m_bweight[b]);
                max_cap = std::max(max_cap, cap[b]);
            }
            m_rb_opt = opt;
            }
            {
            HEIPROMAP_PROFILE_SCOPE("refinement", "JetRb", "2_border_candidates");
            {
            HEIPROMAP_PROFILE_SCOPE("refinement", "JetRb", "2a_filter_border");
            filter(m_active.size(), [&](const size_t i) { return m_active[i]; }, m_candidates, [&](const vertex_t u) { return excess[m_part[u]] > 0 && !is_inner(g, u); });
            }
            const size_t n_border = m_candidates.size();
            weight_t *border_ptr = border.data();
            {
            HEIPROMAP_PROFILE_SCOPE("refinement", "JetRb", "2b_border_weight");
            #pragma omp parallel for num_threads(m_threads) schedule(static) reduction(+ : border_ptr[:m_k]) if (n_border >= PARALLEL_MIN)
            for (size_t i = 0; i < n_border; ++i) {
                const vertex_t u = m_candidates[i];
                border_ptr[m_part[u]] += g.uniform_v_weights ? 1 : g.v_weight(u);
            }
            }
            bool short_of_weight = false;
            for (u32 b = 0; b < k; ++b) short_of_weight |= excess[b] > 0 && border[b] < 2 * excess[b];
            if (short_of_weight) {
                HEIPROMAP_PROFILE_SCOPE("refinement", "JetRb", "2c_filter_all");
                filter(n, [](const size_t i) { return static_cast<vertex_t>(i); }, m_candidates, [&](const vertex_t u) { return excess[m_part[u]] > 0; });
            }
            }

            const size_t nc = m_candidates.size();
            const u64 T = nc >= PARALLEL_MIN ? m_threads * RB_CHUNKS_PER_THREAD : 1; // chunks, not threads
            const size_t chunk = (nc + T - 1) / std::max<u64>(T, 1);
            const weight_t opt = m_rb_opt;
            m_rb_bucket.resize(nc);
            m_rb_dest.resize(nc);
            m_rb_local.resize(nc);
            m_rb_hist.resize(static_cast<size_t>(T) * NB);
            {
                weight_t *h = m_rb_hist.data();
                const size_t nh = static_cast<size_t>(T) * NB;
                #pragma omp parallel for num_threads(m_threads) schedule(static) if (nh >= PARALLEL_MIN)
                for (size_t i = 0; i < nh; ++i) h[i] = 0;
            }
            auto for_chunks = [&](auto &&body) {
                #pragma omp parallel for num_threads(T > 1 ? m_threads : 1) schedule(dynamic, 1)
                for (size_t t = 0; t < T; ++t) body(t, std::min(nc, t * chunk), std::min(nc, (t + 1) * chunk));
            };
            {
            HEIPROMAP_PROFILE_SCOPE("refinement", "JetRb", "3_score");
            for_chunks([&](const size_t t, const size_t lo, const size_t hi) {
                Conn conn(m_k);
                weight_t *hist = m_rb_hist.data() + t * NB;
                for (size_t c = lo; c < hi; ++c) {
                    const vertex_t u = m_candidates[c];
                    const u32 own = m_part[u];
                    const weight_t uw = g.uniform_v_weights ? 1 : g.v_weight(u);
                    m_dest[u] = own;
                    m_rb_bucket[c] = NO_PART;
                    weight_t gain_for_bucket, weight_for_bucket;
                    if (weak) {
                        if (excess[own] <= 0 || under.empty() || static_cast<f64>(uw) >= 1.5 * static_cast<f64>(m_bweight[own] - opt)) continue;
                        connect(g, u, conn);
                        const weight_t own_cost = cost_in(conn, own, d_oracle);
                        u32 best = own;
                        weight_t best_delta = std::numeric_limits<weight_t>::min();
                        for (u32 i = 0; i < conn.size; ++i) {
                            const u32 b = conn.ids[i];
                            if (b == own || m_bweight[b] >= tops[b]) continue;
                            const weight_t delta = own_cost - cost_in(conn, b, d_oracle);
                            if (delta > best_delta) { best_delta = delta; best = b; }
                        }
                        if (best == own) {
                            best = under[u % under.size()];
                            best_delta = own_cost - cost_in(conn, best, d_oracle);
                        }
                        m_rb_dest[c] = best;
                        gain_for_bucket = best_delta;
                        weight_for_bucket = uw;
                    } else {
                        if (uw > 2 * max_cap || uw >= 2 * (m_bweight[own] - opt)) continue;
                        connect(g, u, conn);
                        gain_for_bucket = -cost_in(conn, own, d_oracle);
                        weight_for_bucket = std::min<weight_t>(uw, m_bweight[own] - lmaxv[own]);
                    }
                    const size_t bk = static_cast<size_t>(own) * RB_BUCKETS + gain_bucket(gain_for_bucket, weight_for_bucket);
                    m_rb_bucket[c] = static_cast<u32>(bk);
                    m_rb_local[c] = hist[bk];
                    hist[bk] += uw;
                }
            });
            }
            std::vector<weight_t> base(NB, 0), block_total(k, 0), straddle(k, 0), evict_total(k, 0);
            {
            HEIPROMAP_PROFILE_SCOPE("refinement", "JetRb", "4_prefix");
            // per bucket: offsets of the thread chunks; per block: exclusive prefix over its buckets
            #pragma omp parallel for num_threads(m_threads) schedule(static) if (NB * T >= PARALLEL_MIN)
            for (size_t p = 0; p < k; ++p) {
                weight_t run_block = 0;
                for (size_t i = p * RB_BUCKETS; i < (p + 1) * RB_BUCKETS; ++i) {
                    weight_t run = 0;
                    for (size_t t = 0; t < T; ++t) {
                        const weight_t x = m_rb_hist[t * NB + i];
                        m_rb_hist[t * NB + i] = run;
                        run += x;
                    }
                    base[i] = run_block;
                    run_block += run;
                }
                block_total[p] = run_block;
            }
            }
            {
            HEIPROMAP_PROFILE_SCOPE("refinement", "JetRb", "5_evict");
            // rank of u within its block = base + chunk offset + local; evicted below the excess
            for_chunks([&](const size_t t, const size_t lo, const size_t hi) {
                const weight_t *hist = m_rb_hist.data() + t * NB;
                for (size_t c = lo; c < hi; ++c) {
                    const vertex_t u = m_candidates[c];
                    m_in_moves[u] = 0;
                    if (m_rb_bucket[c] == NO_PART) continue;
                    const u32 own = m_part[u];
                    const weight_t uw = g.uniform_v_weights ? 1 : g.v_weight(u);
                    const weight_t score = base[m_rb_bucket[c]] + hist[m_rb_bucket[c]] + m_rb_local[c];
                    const weight_t limit = m_bweight[own] - lmaxv[own];
                    if (score < limit) {
                        m_rb_local[c] = score;
                        m_in_moves[u] = 1; // evicted (reused as a flag, cleared below)
                        if (weak) m_dest[u] = m_rb_dest[c];
                        if (score + uw >= limit) straddle[own] = score + uw;
                    }
                }
            });
            }
            {
            HEIPROMAP_PROFILE_SCOPE("refinement", "JetRb", "6_cookie_cutter");
            std::vector<weight_t> block_start(k, 0), evict_start(k + 1, 0);
            weight_t run = 0, run_cap = 0;
            for (u32 p = 0; p < k; ++p) {
                const weight_t e = straddle[p] > 0 ? straddle[p] : block_total[p];
                block_start[p] = run;
                run += e;
                evict_start[p] = run_cap;
                run_cap += cap[p];
            }
            evict_start[k] = run_cap;
            weight_t tail = run;
            // destination: the chunk of free space holding the evicted weight's position; a vertex that straddles
            // a chunk border mostly outside is moved to the end of the evicted weight and tried again
            if (!weak) for_chunks([&](const size_t, const size_t lo, const size_t hi) {
                for (size_t c = lo; c < hi; ++c) {
                    const vertex_t u = m_candidates[c];
                    if (!m_in_moves[u]) continue;
                    const u32 own = m_part[u];
                    const weight_t uw = g.uniform_v_weights ? 1 : g.v_weight(u);
                    weight_t pos = block_start[own] + m_rb_local[c];
                    for (;;) {
                        const size_t id = static_cast<size_t>(std::upper_bound(evict_start.begin(), evict_start.end(), pos) - evict_start.begin()) - 1;
                        if (id >= k) break;
                        if (uw / 2 <= evict_start[id + 1] - pos) { m_dest[u] = static_cast<u32>(id); break; }
                        pos = __atomic_fetch_add(&tail, uw, __ATOMIC_RELAXED);
                    }
                }
            });
            }
            filter(nc, [&](const size_t i) { return m_candidates[i]; }, m_moves, [&](const vertex_t u) { return m_dest[u] != m_part[u]; });
            #pragma omp parallel for num_threads(m_threads) schedule(static) if (nc >= PARALLEL_MIN)
            for (size_t c = 0; c < nc; ++c) m_in_moves[m_candidates[c]] = 0;
        }

        // applies m_moves and returns the change of the communication cost
        template<typename DistanceOracleT>
        weight_t perform_moves(const graph_t &g, DistanceOracleT &d_oracle) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "Jet", "perform_moves");
            const size_t nm = m_moves.size();
            {
            HEIPROMAP_PROFILE_SCOPE("refinement", "JetPm", "1_apply_serial");
            for (const vertex_t u: m_moves) {
                const weight_t uw = g.uniform_v_weights ? 1 : g.v_weight(u);
                m_old[u] = m_part[u];
                m_bweight[m_part[u]] -= uw;
                m_bweight[m_dest[u]] += uw;
                m_part[u] = m_dest[u];
                m_cache[u] = NO_PART;
                m_in_moves[u] = 1;
                if (!m_is_active[u]) { m_is_active[u] = 1; m_active.push_back(u); }
            }
            }
            weight_t delta = 0;
            HEIPROMAP_PROFILE_SCOPE("refinement", "JetPm", "2_delta_wake_parallel");
            std::vector<std::vector<vertex_t> > woken(m_threads);
            #pragma omp parallel num_threads(m_threads)
            {
            std::vector<vertex_t> woken_local; // private: the headers of woken share cache lines
            #pragma omp for schedule(dynamic, 256) reduction(+ : delta)
            for (size_t c = 0; c < nm; ++c) {
                const vertex_t u = m_moves[c];
                const u32 from = m_old[u], to = m_part[u];
                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                    const vertex_t v = g.edges_v[j];
                    const weight_t w = g.uniform_e_weights ? 1 : g.edge_w(j);
                    const bool v_moved = m_in_moves[v];
                    const u32 v_to = m_part[v];
                    const u32 v_from = v_moved ? m_old[v] : v_to;
                    // both directions of an edge to an unmoved vertex are counted here
                    delta += (v_moved ? 1 : 2) * w * (d_oracle.get(to, v_to) - d_oracle.get(from, v_from));

                    // read first: an unconditional store / exchange takes the cache line exclusively on every edge
                    if (__atomic_load_n(&m_cache[v], __ATOMIC_RELAXED) != NO_PART) __atomic_store_n(&m_cache[v], NO_PART, __ATOMIC_RELAXED);
                    if (!__atomic_load_n(&m_is_active[v], __ATOMIC_RELAXED) && !__atomic_exchange_n(&m_is_active[v], 1, __ATOMIC_RELAXED)) woken_local.push_back(v);
                }
            }
            woken[omp_get_thread_num()] = std::move(woken_local);
            }
            for (const vertex_t u: m_moves) m_in_moves[u] = 0;
            for (const auto &w: woken) m_active.insert(m_active.end(), w.begin(), w.end());
            return delta;
        }

        weight_t overload(const p_manager_t &p_manager) const {
            weight_t over = 0;
            for (u32 b = 0; b < m_k; ++b) over = std::max<weight_t>(over, m_bweight[b] - p_manager.lmax[b]);
            return over;
        }

    public:
        void initialize(const partition_t k, const u64 threads, const u64 seed) {
            m_k = k;
            m_threads = threads;
            m_seed = seed;
        }

        template<typename DistanceOracleT>
        void refine(const graph_t &g, DistanceOracleT &d_oracle, bv_manager_t &bv_manager, p_manager_t &p_manager) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "Jet", "refine");
            const vertex_t n = g.n;
            for (auto *buffer: {&m_part, &m_best, &m_old, &m_dest, &m_cache}) buffer->ensure(n);
            for (auto *buffer: {&m_gain, &m_cache_gain}) buffer->ensure(n);
            for (auto *buffer: {&m_locked, &m_in_moves, &m_is_active}) buffer->ensure(n);
            #pragma omp parallel for num_threads(m_threads) schedule(static)
            for (vertex_t u = 0; u < n; ++u) {
                m_part[u] = m_best[u] = static_cast<u32>(p_manager[u]);
                m_cache[u] = NO_PART;
                m_cache_gain[u] = 0;
                m_gain[u] = NO_GAIN;
                m_locked[u] = 0;
                m_in_moves[u] = 0;
            }
            m_bweight.resize(m_k);
            for (u32 b = 0; b < m_k; ++b) m_bweight[b] = p_manager.get_bweight(b);
            filter(n, [](const size_t i) { return static_cast<vertex_t>(i); }, m_active, [&](const vertex_t u) {
                m_is_active[u] = !is_inner(g, u);
                return m_is_active[u] != 0;
            });

            // costs are relative to the input partition
            weight_t cost = 0, best_cost = 0;
            weight_t over = overload(p_manager), best_over = over;
            u32 iteration = 0, empty_rounds = 0, balance_rounds = 0;
            while (iteration < MAX_ITERATIONS) {
                ++iteration;
                if (over <= 0) { balance_rounds = 0; select_lp(g, d_oracle); }
                else select_rebalance(g, p_manager, d_oracle, ++balance_rounds == 1);
                if (m_moves.empty()) {
                    if (over <= 0) break;
                    if (++empty_rounds > 2) break; // no vertex fits anywhere
                    continue;
                }
                empty_rounds = 0;
                cost += perform_moves(g, d_oracle);
                over = overload(p_manager);

                const bool better_balance = best_over > 0 && over < best_over;
                const bool better_cost = cost < best_cost && (over <= 0 || over < best_over);
                if (better_balance) {
                    iteration = 0;
                } else if (!better_cost) {
                    continue;
                } else if (static_cast<f64>(best_cost - cost) > (1.0 - PHI) * static_cast<f64>(std::max<weight_t>(std::abs(best_cost), 1))) {
                    iteration = 0;
                }
                {
                HEIPROMAP_PROFILE_SCOPE("refinement", "JetRefine", "copy_best");
                copy_array(m_part, m_best, n);
                }
                best_cost = cost;
                best_over = over;
            }

            write_back(g, bv_manager, p_manager);
        }

    private:
        // writes the best partition into the partition manager and rebuilds the boundary information
        void write_back(const graph_t &g, bv_manager_t &bv_manager, p_manager_t &p_manager) {
            HEIPROMAP_PROFILE_SCOPE("refinement", "Jet", "write_back");
            const vertex_t n = g.n;
            filter(n, [](const size_t i) { return static_cast<vertex_t>(i); }, m_scratch,
                   [&](const vertex_t u) { return static_cast<u32>(p_manager[u]) != m_best[u]; });
            for (const vertex_t u: m_scratch) {
                const partition_t from = p_manager[u];
                p_manager.move_serial(u, g.uniform_v_weights ? 1 : g.v_weight(u), from, m_best[u]);
            }
            bv_manager.parallel_reset(m_threads);
            std::vector<std::vector<std::vector<vertex_t> > > boundaries(m_threads, std::vector<std::vector<vertex_t> >(m_k));
            #pragma omp parallel num_threads(m_threads)
            {
                const u64 tid = omp_get_thread_num();
                #pragma omp for schedule(static)
                for (vertex_t u = 0; u < n; ++u) {
                    const u32 own = m_best[u];
                    size_t n_different = 0;
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) n_different += m_best[g.edges_v[j]] != own;
                    if (n_different > 0) {
                        bv_manager.set_boundary_edges_count(u, n_different);
                        boundaries[tid][own].push_back(u);
                    }
                }
            }
            bv_manager.parallel_import_boundary_vertices(boundaries, m_threads);
        }
    };
}

#endif // HEIPROMAP_JET_REFINEMENT_H
