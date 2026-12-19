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

#ifndef HEIPROMAP_GPU_HEIPA_MATCHING_H
#define HEIPROMAP_GPU_HEIPA_MATCHING_H

#include <vector>

#include "../definitions.h"
#include "../datastructures/csr_graph.h"
#include "../datastructures/partition_manager.h"
#include "../utility/matching.h"
#include "../utility/mapping.h"
#include "../utility/profiler.h"
#include "edge_rating.h"
#include "heavy_edge_matching.h"
#include "two_hop_matching.h"
#include "first_fit_matching.h"

namespace HeiProMap {
    // CPU port of the matcher of GPU-HeiPa (coarsening/two_hop_matching.h). Every vertex picks its best-rated
    // neighbour (hashed tie-break; with uniform edge weights a random one first). In each of four commit sub-rounds
    // the vertices are split into proposers and receivers by comparing them with their pick, and a receiver accepts
    // the first proposer. Unmatched vertices whose pick got matched pick again. Two-hop stages follow.
    class GpuHeiPaMatching {
        static constexpr vertex_t NONE = static_cast<vertex_t>(-1);
        static constexpr vertex_t RECEIVER = static_cast<vertex_t>(-2);

        std::vector<vertex_t> mate, hn, active, next_active;
        TwoHopMatching m_two_hop;
        FirstFitMatching m_first_fit;

        // Fraction of the vertices without a neighbour of higher id. First-fit only looks at higher ids, so these
        // vertices can never start a match. KKT systems (nlpkkt: all constraint rows come last and only touch
        // lower ids) have about half of them; meshes have almost none. There first-fit pairs the variables with each
        // other and the coarse graphs are 8-13% worse than with the rated matching.
        static double id_sink_fraction(const graph_t &g, u64 threads) {
            if (g.n == 0) return 0.0;
            u64 sinks = 0;
            #pragma omp parallel for num_threads(threads) schedule(static) reduction(+ : sinks) if (threads > 1 && g.n >= 65536)
            for (vertex_t u = 0; u < g.n; ++u) {
                bool higher = false;
                for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1] && !higher; ++j) higher = g.edges_v[j] > u;
                sinks += !higher;
            }
            return static_cast<double>(sinks) / static_cast<double>(g.n);
        }
        static constexpr double FIRST_FIT_MAX_SINK_FRACTION = 0.45;

        // all vertex weights equal and all edge weights equal: every neighbour has the same rating
        static bool all_weights_equal(const graph_t &g, u64 threads) {
            if (g.n == 0) return true;
            bool equal = true;
            if (!g.uniform_v_weights) {
                const weight_t w0 = g.v_weight(0);
                #pragma omp parallel for num_threads(threads) reduction(&& : equal)
                for (vertex_t u = 0; u < g.n; ++u) equal = equal && g.v_weight(u) == w0;
            }
            if (equal && !g.uniform_e_weights && g.m > 0) {
                const weight_t w0 = g.edge_w(0);
                #pragma omp parallel for num_threads(threads) reduction(&& : equal)
                for (size_t j = 0; j < g.m; ++j) equal = equal && g.edge_w(j) == w0;
            }
            return equal;
        }

        static u32 xorshift(u32 x) {
            x ^= x << 13;
            x ^= x >> 17;
            x ^= x << 5;
            return x;
        }

        static u32 mix(u32 x) {
            x ^= x >> 16; x *= 0x85ebca6bu;
            x ^= x >> 13; x *= 0xc2b2ae35u;
            return x ^ (x >> 16);
        }

        // next_active = the vertices of active[0 .. na) that are still unmatched and have a pick, in order
        void compact_active(const size_t na, const u64 threads) {
            auto keep = [&](const vertex_t u) { return mate[u] == NONE && hn[u] != NONE; };
            const u64 T = (threads > 1 && na >= 65536) ? threads : 1;
            if (T == 1) {
                next_active.clear();
                for (size_t i = 0; i < na; ++i) if (keep(active[i])) next_active.push_back(active[i]);
                return;
            }
            std::vector<size_t> off(T + 1, 0);
            auto lo = [&](const u64 t) -> size_t { return na * t / T; };
            #pragma omp parallel for num_threads(T) schedule(static, 1)
            for (u64 t = 0; t < T; ++t) {
                size_t c = 0;
                for (size_t i = lo(t); i < lo(t + 1); ++i) c += keep(active[i]);
                off[t + 1] = c;
            }
            for (u64 t = 0; t < T; ++t) off[t + 1] += off[t];
            next_active.resize(off[T]); // no clear: shrinking is free, only the first (largest) round initializes
            #pragma omp parallel for num_threads(T) schedule(static, 1)
            for (u64 t = 0; t < T; ++t) {
                size_t w = off[t];
                for (size_t i = lo(t); i < lo(t + 1); ++i) if (keep(active[i])) next_active[w++] = active[i];
            }
        }

        template<bool UV, bool UE, EdgeRatingFunction R>
        void pick(const graph_t &g, const p_manager_t &p_manager, vertex_t u, u32 seed, weight_t lmax) {
            const weight_t uw = UV ? 1 : g.v_weight(u);
            const partition_t uid = p_manager[u];
            const u32 r = xorshift(static_cast<u32>(u) ^ seed);
            vertex_t best = NONE;
            f32 best_rating = 0.0f;
            u32 tiebreaker = 0;
            for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                const vertex_t v = g.edges_v[j];
                if (v == u || p_manager[v] != uid || mate[v] != NONE) continue;
                const weight_t vw = UV ? 1 : g.v_weight(v);
                if (uw + vw > lmax) continue;
                if constexpr (!UE) {
                    const f32 rating = compute_edge_rating<UV, UE, R>(g, u, v, uw, vw, g.edge_w(j));
                    if (best_rating < rating) {
                        best_rating = rating;
                        best = v;
                        tiebreaker = xorshift(static_cast<u32>(v) + r);
                        continue;
                    }
                    if (best_rating != rating) continue;
                }
                const u32 t = xorshift(static_cast<u32>(v) + r);
                if (t >= tiebreaker) {
                    best = v;
                    tiebreaker = t;
                }
            }
            hn[u] = best;
        }

        template<bool UV, bool UE, EdgeRatingFunction R>
        void run(const graph_t &g, const p_manager_t &p_manager, weight_t lmax, u64 threads, u32 seed) {
            const vertex_t n = g.n;
            {
            HEIPROMAP_PROFILE_SCOPE("coarsening", "GpuHeiPaMatching", "initial_pick");
            #pragma omp parallel for num_threads(threads) schedule(dynamic, 1024)
            for (vertex_t u = 0; u < n; ++u) {
                if constexpr (UE) {
                    const size_t deg = g.neighborhoods[u + 1] - g.neighborhoods[u];
                    if (deg == 0) continue;
                    const vertex_t v = g.edges_v[g.neighborhoods[u] + xorshift(static_cast<u32>(u) ^ seed) % deg];
                    if (v != u && p_manager[u] == p_manager[v] && g.v_weight(u) + g.v_weight(v) <= lmax) hn[u] = v;
                    else pick<UV, UE, R>(g, p_manager, u, seed, lmax);
                } else {
                    pick<UV, UE, R>(g, p_manager, u, seed, lmax);
                }
            }

            }

            HEIPROMAP_PROFILE_SCOPE("coarsening", "GpuHeiPaMatching", "rounds");
            active.resize(n);
            #pragma omp parallel for num_threads(threads) schedule(static) if (threads > 1 && n >= 65536)
            for (vertex_t u = 0; u < n; ++u) active[u] = u;

            u32 round = 0, stalled = 0;
            while (!active.empty()) {
                const size_t na = active.size();
                const u32 round_seed = seed ^ (round * 0x9e3779b1u);

                {
                HEIPROMAP_PROFILE_SCOPE("coarsening", "GpuHeiPaMatching", "rounds_commit");
                for (u32 r = 0; r < 4; ++r) {
                    #pragma omp parallel num_threads(threads)
                    {
                        #pragma omp for schedule(static)
                        for (size_t i = 0; i < na; ++i) {
                            const vertex_t u = active[i];
                            const vertex_t v = hn[u];
                            if (v == NONE || mate[u] != NONE) continue;
                            const bool proposer = r > 0 ? mix(static_cast<u32>(u) + r) < mix(static_cast<u32>(v) + r) : u < v;
                            if (!proposer) mate[u] = RECEIVER;
                        }
                        #pragma omp for schedule(dynamic, 1024)
                        for (size_t i = 0; i < na; ++i) {
                            const vertex_t u = active[i];
                            const vertex_t v = hn[u];
                            if (v == NONE || __atomic_load_n(&mate[u], __ATOMIC_RELAXED) != NONE) continue;
                            vertex_t expected = RECEIVER;
                            if (__atomic_compare_exchange_n(&mate[v], &expected, u, false, __ATOMIC_ACQ_REL, __ATOMIC_RELAXED)) {
                                __atomic_store_n(&mate[u], v, __ATOMIC_RELAXED);
                            }
                        }
                        #pragma omp for schedule(static)
                        for (size_t i = 0; i < na; ++i) {
                            if (mate[active[i]] == RECEIVER) mate[active[i]] = NONE;
                        }
                    }
                }

                }

                // vertices whose pick got matched pick again
                {
                HEIPROMAP_PROFILE_SCOPE("coarsening", "GpuHeiPaMatching", "rounds_repick");
                #pragma omp parallel for num_threads(threads) schedule(dynamic, 1024)
                for (size_t i = 0; i < na; ++i) {
                    const vertex_t u = active[i];
                    if (mate[u] != NONE || hn[u] == NONE || mate[hn[u]] == NONE) continue;
                    pick<UV, UE, R>(g, p_manager, u, round_seed, lmax);
                }

                }

                HEIPROMAP_PROFILE_SCOPE("coarsening", "GpuHeiPaMatching", "rounds_compact");
                compact_active(na, threads);
                active.swap(next_active);

                stalled = active.size() == na ? stalled + 1 : 0;
                if (stalled > 8) break;
                ++round;
            }
        }

    public:
        void match(const graph_t &g, const p_manager_t &p_manager, Mapping &mapping,
                   const HeavyEdgeMatchingConfiguration &config, weight_t lmax, u64 threads, u64 random_seed) {
            HEIPROMAP_PROFILE_SCOPE("coarsening", "GpuHeiPaMatching", "match");
            const vertex_t n = g.n;
            mapping.initialize(n);

            // with equal weights there is nothing to rate: first-fit merges far more parallel edges than random picks
            bool equal_weights;
            {
                HEIPROMAP_PROFILE_SCOPE("coarsening", "GpuHeiPaMatching", "weight_check");
                equal_weights = all_weights_equal(g, threads);
            }
            if (equal_weights && id_sink_fraction(g, threads) < FIRST_FIT_MAX_SINK_FRACTION) {
                HEIPROMAP_PROFILE_SCOPE("coarsening", "GpuHeiPaMatching", "first_fit");
                m_first_fit.match(g, p_manager, mapping, lmax, threads);
                return;
            }
            mate.resize(n);
            hn.resize(n);
            #pragma omp parallel for num_threads(threads) schedule(static) if (threads > 1 && n >= 65536)
            for (vertex_t u = 0; u < n; ++u) { mate[u] = NONE; hn[u] = NONE; }

            const u32 seed = mix(static_cast<u32>(random_seed) ^ static_cast<u32>(random_seed >> 32));

            auto dispatch = [&](auto rating_const) {
                constexpr EdgeRatingFunction R = rating_const;
                if (g.uniform_v_weights && g.uniform_e_weights) run<true, true, R>(g, p_manager, lmax, threads, seed);
                else if (g.uniform_v_weights) run<true, false, R>(g, p_manager, lmax, threads, seed);
                else if (g.uniform_e_weights) run<false, true, R>(g, p_manager, lmax, threads, seed);
                else run<false, false, R>(g, p_manager, lmax, threads, seed);
            };
            switch (config.rating_function) {
                case EdgeRatingFunction::WEIGHT: dispatch(std::integral_constant<EdgeRatingFunction, EdgeRatingFunction::WEIGHT>{}); break;
                case EdgeRatingFunction::EXPANSION: dispatch(std::integral_constant<EdgeRatingFunction, EdgeRatingFunction::EXPANSION>{}); break;
                case EdgeRatingFunction::EXPANSIONSTAR: dispatch(std::integral_constant<EdgeRatingFunction, EdgeRatingFunction::EXPANSIONSTAR>{}); break;
                case EdgeRatingFunction::EXPANSIONSTARSTAR: dispatch(std::integral_constant<EdgeRatingFunction, EdgeRatingFunction::EXPANSIONSTARSTAR>{}); break;
                case EdgeRatingFunction::INNEROUTER: dispatch(std::integral_constant<EdgeRatingFunction, EdgeRatingFunction::INNEROUTER>{}); break;
            }

            {
                HEIPROMAP_PROFILE_SCOPE("coarsening", "GpuHeiPaMatching", "two_hop");
                m_two_hop.match(g, p_manager, mate, lmax, threads);
            }

            HEIPROMAP_PROFILE_SCOPE("coarsening", "GpuHeiPaMatching", "build_mapping");
            mapping.build_from_mates(mate.data(), NONE, threads);
        }
    };
}

#endif
