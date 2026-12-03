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

#ifndef HEIPROMAP_SUITOR_MATCHING_H
#define HEIPROMAP_SUITOR_MATCHING_H

#include <algorithm>
#include <cmath>
#include <vector>
#include <cstdint>
#include <omp.h>

#include "../definitions.h"
#include "../datastructures/csr_graph.h"
#include "../datastructures/partition_manager.h"
#include "../utility/matching.h"
#include "../utility/mapping.h"
#include "../utility/profiler.h"
#include "edge_rating.h"
#include "heavy_edge_matching.h"
#include "two_hop_matching.h"

namespace HeiProMap {
    // Suitor algorithm (Manne, Halappanavar: "New effective multithreaded matching algorithms", IPDPS 2014) in the
    // formulation of b-Suitor (Khan et al., SISC 2016; code: github.com/hu-macsy/bMatching, BSD-3): every vertex
    // proposes to its best neighbour that would accept; a displaced suitor proposes again. The adjacency of a vertex
    // is only partially sorted (best STEP entries) and extended on demand, and a resume pointer per vertex makes a
    // re-proposal continue where the last one stopped. Edges are ordered by (rating, neighbour id); one spin lock per
    // vertex. 1/2-approximation of the maximum weight matching.
    class SuitorMatching {
        struct Entry {
            f32 r;   // rating, <= 0: edge not matchable
            u32 off; // position of the neighbour inside the adjacency of the vertex
        };
        static constexpr vertex_t NONE = static_cast<vertex_t>(-1);
        static constexpr size_t STEP = 3;

        std::vector<Entry> ent;       // one entry per directed edge, partially sorted per vertex
        std::vector<size_t> pos;      // next entry to propose to
        std::vector<size_t> sorted_end; // end of the sorted prefix
        std::vector<vertex_t> suitor;
        TwoHopMatching m_two_hop;
        std::vector<f32> ws;
        std::vector<u8> locks;

    public:
        void match(const graph_t &g, const p_manager_t &p_manager, Mapping &mapping,
                   const HeavyEdgeMatchingConfiguration &config, weight_t lmax, u64 threads, u64 = 0) {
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
        static void lock(u8 &l) { while (__sync_lock_test_and_set(&l, 1) == 1) { /* spin */ } }
        static void unlock(u8 &l) { __sync_lock_release(&l); }
        static bool greater(f32 r1, vertex_t id1, f32 r2, vertex_t id2) { return r1 > r2 || (r1 == r2 && id1 > id2); }

        static size_t base_off(const graph_t &g, const vertex_t u) { return g.neighborhoods[u]; }

        // moves the best STEP entries of [from, to) to the front (sorted, best first)
        void select_prefix(const graph_t &g, const vertex_t u, const size_t from, const size_t to) {
            const size_t base = g.neighborhoods[u];
            auto better = [&](const Entry &a, const Entry &b) {
                if (a.r != b.r) return a.r > b.r;
                return g.edges_v[base + a.off] > g.edges_v[base + b.off];
            };
            // geometric growth: the sorted prefix doubles with every extension, so a vertex that is displaced often
            // pays O(degree) in total instead of O(degree^2 / STEP)
            const size_t consumed = from - base_off(g, u);
            const size_t cnt = std::min(std::max(STEP, consumed), to - from);
            if (to - from > cnt) std::nth_element(ent.begin() + from, ent.begin() + from + cnt - 1, ent.begin() + to, better);
            std::sort(ent.begin() + from, ent.begin() + from + cnt, better);
            sorted_end[u] = from + cnt;
        }

        template<bool UV, bool UE, EdgeRatingFunction R>
        void match_templated(const graph_t &g, const p_manager_t &p_manager, Mapping &mapping, weight_t lmax, u64 threads) {
            HEIPROMAP_PROFILE_SCOPE("coarsening", "SuitorMatching", "match");
            const vertex_t n = g.n;
            mapping.initialize(n);
            suitor.assign(n, NONE);
            ws.assign(n, -1.0f);
            locks.assign(n, 0);
            pos.resize(n);
            sorted_end.resize(n);
            ent.resize(g.m);

            {
                HEIPROMAP_PROFILE_SCOPE("coarsening", "SuitorMatching", "prepare");
                #pragma omp parallel for num_threads(threads) schedule(dynamic, 1024)
                for (vertex_t u = 0; u < n; ++u) {
                    const size_t b = g.neighborhoods[u], e = g.neighborhoods[u + 1];
                    const weight_t uw = UV ? 1 : g.v_weight(u);
                    const partition_t uid = p_manager[u];
                    for (size_t j = b; j < e; ++j) {
                        const vertex_t v = g.edges_v[j];
                        f32 r = -1.0f;
                        if (v != u && p_manager[v] == uid) {
                            const weight_t vw = UV ? 1 : g.v_weight(v);
                            if (uw + vw <= lmax) r = compute_edge_rating<UV, UE, R>(g, u, v, uw, vw, UE ? 1 : g.edge_w(j));
                        }
                        ent[j] = Entry{r, static_cast<u32>(j - b)};
                    }
                    pos[u] = b;
                    if (e > b) select_prefix(g, u, b, e); else sorted_end[u] = b;
                }
            }

            {
                HEIPROMAP_PROFILE_SCOPE("coarsening", "SuitorMatching", "propose");
                #pragma omp parallel for num_threads(threads) schedule(guided, 256)
                for (vertex_t s = 0; s < n; ++s) {
                    vertex_t current = s;
                    while (current != NONE) {
                        const size_t base = g.neighborhoods[current];
                        const size_t end = g.neighborhoods[current + 1];
                        vertex_t partner = NONE;
                        f32 best = 0.0f;
                        while (pos[current] < end) {
                            if (pos[current] == sorted_end[current]) {
                                // prefix used up: sort the next STEP entries of the remainder
                                select_prefix(g, current, pos[current], end);
                            }
                            const Entry &e = ent[pos[current]];
                            if (e.r <= 0.0f) { pos[current] = end; break; } // best remaining entry is not matchable
                            ++pos[current];
                            const vertex_t v = g.edges_v[base + e.off];
                            if (!greater(e.r, current, ws[v], suitor[v])) continue; // rejected once, rejected for good
                            partner = v;
                            best = e.r;
                            break;
                        }
                        if (partner == NONE) break;

                        lock(locks[partner]);
                        if (greater(best, current, ws[partner], suitor[partner])) {
                            const vertex_t displaced = suitor[partner];
                            suitor[partner] = current;
                            ws[partner] = best;
                            unlock(locks[partner]);
                            current = displaced; // NONE: done; otherwise the displaced suitor proposes again
                        } else {
                            unlock(locks[partner]); // lost the race: next entry
                        }
                    }
                }
            }

            HEIPROMAP_PROFILE_SCOPE("coarsening", "SuitorMatching", "finalize");
            std::vector<vertex_t> mate(n, NONE);
            for (vertex_t u = 0; u < n; ++u) {
                const vertex_t v = suitor[u];
                if (v != NONE && v > u && suitor[v] == u) { mate[u] = v; mate[v] = u; }
            }
            m_two_hop.match(g, p_manager, mate, lmax, threads);
            Matching matching;
            matching.initialize(n);
            for (vertex_t u = 0; u < n; ++u) if (mate[u] != NONE && mate[u] > u) matching.add(u, mate[u]);
            matching.set_translation();
            mapping.set_coarse_n(matching.get_n_coarse_nodes());
            for (vertex_t u = 0; u < matching.get_n(); ++u) mapping.set(u, matching.get_n(u));
        }
    };
}

#endif // HEIPROMAP_SUITOR_MATCHING_H
