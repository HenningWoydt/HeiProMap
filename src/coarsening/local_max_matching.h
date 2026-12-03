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

#ifndef HEIPROMAP_LOCAL_MAX_MATCHING_H
#define HEIPROMAP_LOCAL_MAX_MATCHING_H

#include <algorithm>
#include <cmath>
#include <vector>
#include <omp.h>

#include "../definitions.h"
#include "../datastructures/csr_graph.h"
#include "../datastructures/partition_manager.h"
#include "../utility/matching.h"
#include "../utility/mapping.h"
#include "../utility/profiler.h"
#include "edge_rating.h"
#include "heavy_edge_matching.h"

namespace HeiProMap {
    // Locally dominant edge matching ("Local Max", Hoepman 2004; Birn, Osipov, Sanders, Schulz, Sitchinava:
    // "Efficient parallel and external matching", Euro-Par 2013). In every round each unmatched vertex points to its
    // heaviest edge to an unmatched neighbour; an edge that both endpoints point to is locally dominant and matched.
    // Rounds repeat until no vertex has a candidate. Edges are ordered by (rating, hash of the vertex pair), a strict
    // symmetric order, so the result is the same matching the Suitor algorithm computes (1/2-approximation) and does not
    // depend on the thread schedule.
    class LocalMaxMatching {
        static constexpr vertex_t NONE = static_cast<vertex_t>(-1);

        std::vector<f32> rate;      // rating per directed edge, <= 0: not matchable
        std::vector<vertex_t> mate;
        std::vector<vertex_t> cand;
        std::vector<vertex_t> active;
        std::vector<vertex_t> next_active;
        u64 m_seed = 0;
        bool m_midpoint = false;

    public:
        void match(const graph_t &g, const p_manager_t &p_manager, Mapping &mapping,
                   const HeavyEdgeMatchingConfiguration &config, weight_t lmax, u64 threads, u64 seed = 0) {
            m_seed = seed;
            m_midpoint = config.midpoint_order;
            auto run = [&](auto rating_const) {
                constexpr EdgeRatingFunction R = rating_const;
                if (g.uniform_v_weights && g.uniform_e_weights) match_templated<true, true, R>(g, p_manager, mapping, lmax, threads);
                else if (g.uniform_v_weights) match_templated<true, false, R>(g, p_manager, mapping, lmax, threads);
                else if (g.uniform_e_weights) match_templated<false, true, R>(g, p_manager, mapping, lmax, threads);
                else match_templated<false, false, R>(g, p_manager, mapping, lmax, threads);
            };
            switch (config.rating_function) {
                case EdgeRatingFunction::WEIGHT: run(std::integral_constant<EdgeRatingFunction, EdgeRatingFunction::WEIGHT>{}); break;
                case EdgeRatingFunction::EXPANSION: run(std::integral_constant<EdgeRatingFunction, EdgeRatingFunction::EXPANSION>{}); break;
                case EdgeRatingFunction::EXPANSIONSTAR: run(std::integral_constant<EdgeRatingFunction, EdgeRatingFunction::EXPANSIONSTAR>{}); break;
                case EdgeRatingFunction::EXPANSIONSTARSTAR: run(std::integral_constant<EdgeRatingFunction, EdgeRatingFunction::EXPANSIONSTARSTAR>{}); break;
                case EdgeRatingFunction::INNEROUTER: run(std::integral_constant<EdgeRatingFunction, EdgeRatingFunction::INNEROUTER>{}); break;
            }
        }

    private:
        u64 pair_hash(vertex_t a, vertex_t b) const {
            if (a > b) std::swap(a, b);
            u64 x = (static_cast<u64>(a) * 0x9E3779B97F4A7C15ULL) ^ (static_cast<u64>(b) + m_seed + 0x632BE59BD9B4E019ULL);
            x ^= x >> 30; x *= 0xBF58476D1CE4E5B9ULL;
            x ^= x >> 27; x *= 0x94D049BB133111EBULL;
            x ^= x >> 31;
            return x;
        }

        template<bool UV, bool UE, EdgeRatingFunction R>
        void match_templated(const graph_t &g, const p_manager_t &p_manager, Mapping &mapping, weight_t lmax, u64 threads) {
            HEIPROMAP_PROFILE_SCOPE("coarsening", "LocalMaxMatching", "match");
            const vertex_t n = g.n;
            mapping.initialize(n);
            mate.assign(n, NONE);
            cand.assign(n, NONE);
            rate.resize(g.m);

            {
                HEIPROMAP_PROFILE_SCOPE("coarsening", "LocalMaxMatching", "ratings");
                #pragma omp parallel for num_threads(threads) schedule(dynamic, 1024)
                for (vertex_t u = 0; u < n; ++u) {
                    const weight_t uw = UV ? 1 : g.v_weight(u);
                    const partition_t uid = p_manager[u];
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const vertex_t v = g.edges_v[j];
                        f32 r = -1.0f;
                        if (v != u && p_manager[v] == uid) {
                            const weight_t vw = UV ? 1 : g.v_weight(v);
                            if (uw + vw <= lmax) r = compute_edge_rating<UV, UE, R>(g, u, v, uw, vw, UE ? 1 : g.edge_w(j));
                        }
                        rate[j] = r;
                    }
                }
            }

            active.resize(n);
            for (vertex_t u = 0; u < n; ++u) active[u] = u;

            HEIPROMAP_PROFILE_SCOPE("coarsening", "LocalMaxMatching", "rounds");
            while (!active.empty()) {
                const size_t na = active.size();
                // 1. every active vertex points to its best unmatched neighbour
                #pragma omp parallel for num_threads(threads) schedule(dynamic, 1024)
                for (size_t i = 0; i < na; ++i) {
                    const vertex_t u = active[i];
                    vertex_t best_v = NONE;
                    f32 best_r = 0.0f;
                    u64 best_h = 0;
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const f32 r = rate[j];
                        if (r <= 0.0f || r < best_r) continue;
                        const vertex_t v = g.edges_v[j];
                        if (mate[v] != NONE) continue;
                        const u64 h = pair_hash(u, v);
                        if (best_v == NONE || r > best_r || h > best_h) { best_v = v; best_r = r; best_h = h; }
                    }
                    cand[u] = best_v;
                }
                // 2. mutual pointers are locally dominant edges: match them
                #pragma omp parallel for num_threads(threads) schedule(dynamic, 1024)
                for (size_t i = 0; i < na; ++i) {
                    const vertex_t u = active[i];
                    const vertex_t v = cand[u];
                    if (v != NONE && v > u && cand[v] == u) { mate[u] = v; mate[v] = u; }
                }
                // 3. keep the unmatched vertices that still have a candidate
                next_active.clear();
                for (size_t i = 0; i < na; ++i) {
                    const vertex_t u = active[i];
                    if (mate[u] == NONE && cand[u] != NONE) next_active.push_back(u);
                }
                active.swap(next_active);
            }

            HEIPROMAP_PROFILE_SCOPE("coarsening", "LocalMaxMatching", "finalize");
            if (m_midpoint) {
                // coarse vertex = pair {u, v} (or a single vertex), ordered by the midpoint u + v (2u for a single vertex)
                std::vector<vertex_t> slot(2 * static_cast<size_t>(n) + 1, 0);
                vertex_t n_coarse = 0;
                for (vertex_t u = 0; u < n; ++u) {
                    const vertex_t v = mate[u];
                    if (v == NONE) { ++slot[2 * u + 1]; ++n_coarse; }
                    else if (u < v) { ++slot[u + v + 1]; ++n_coarse; }
                }
                for (size_t i = 1; i < slot.size(); ++i) slot[i] += slot[i - 1];
                for (vertex_t u = 0; u < n; ++u) {
                    const vertex_t v = mate[u];
                    if (v == NONE) { mapping.set(u, slot[2 * u]++); }
                    else if (u < v) { const vertex_t id = slot[u + v]++; mapping.set(u, id); mapping.set(v, id); }
                }
                mapping.set_coarse_n(n_coarse);
                return;
            }
            Matching matching;
            matching.initialize(n);
            for (vertex_t u = 0; u < n; ++u) {
                const vertex_t v = mate[u];
                if (v != NONE && v > u) matching.add(u, v);
            }
            matching.set_translation();
            mapping.set_coarse_n(matching.get_n_coarse_nodes());
            for (vertex_t u = 0; u < matching.get_n(); ++u) mapping.set(u, matching.get_n(u));
        }
    };
}

#endif // HEIPROMAP_LOCAL_MAX_MATCHING_H
