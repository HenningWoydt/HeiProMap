#ifndef HEIPROMAP_FIRST_FIT_MATCHING_H
#define HEIPROMAP_FIRST_FIT_MATCHING_H

#include <algorithm>
#include <vector>
#include "../definitions.h"
#include "../datastructures/csr_graph.h"
#include "../datastructures/partition_manager.h"
#include "../utility/matching.h"
#include "../utility/mapping.h"
#include "two_hop_matching.h"

namespace HeiProMap {
    // Sequential first-fit: in id order, every free vertex is matched with its first free neighbour (same block,
    // combined weight <= lmax). Cheap, and (for mesh-like graphs) merges many parallel edges on contraction.
    class FirstFitMatching {
        static constexpr vertex_t NONE = static_cast<vertex_t>(-1);
        static constexpr vertex_t CHUNK = 1u << 12; // vertices handed to a thread at a time (in id order)
        std::vector<vertex_t> mate;
        std::vector<u8> taken;
        TwoHopMatching m_two_hop;

        static bool claim(u8 &f) { return __atomic_exchange_n(&f, static_cast<u8>(1), __ATOMIC_ACQ_REL) == 0; }

    public:
        // Parallel first-fit: the vertices are processed in id order (chunks of CHUNK ids go to the threads in order).
        // A vertex claims itself, then claims its first free acceptable neighbour (any neighbour, atomic flag per vertex).
        // With one thread this is exactly the sequential first-fit matching.
        void match(const graph_t &g, const p_manager_t &p_manager, Mapping &mapping, weight_t lmax, u64 threads) {
            const vertex_t n = g.n;
            mate.assign(n, NONE);
            taken.assign(n, 0);
            const vertex_t n_chunks = (n + CHUNK - 1) / CHUNK;

            #pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
            for (vertex_t c = 0; c < n_chunks; ++c) {
                const vertex_t lo = c * CHUNK, hi = std::min<vertex_t>(n, lo + CHUNK);
                for (vertex_t u = lo; u < hi; ++u) {
                    if (__atomic_load_n(&taken[u], __ATOMIC_ACQUIRE) || !claim(taken[u])) continue;
                    const weight_t uw = g.v_weight(u);
                    const partition_t uid = p_manager[u];
                    for (size_t j = g.neighborhoods[u]; j < g.neighborhoods[u + 1]; ++j) {
                        const vertex_t v = g.edges_v[j];
                        if (v <= u || p_manager[v] != uid || uw + g.v_weight(v) > lmax) continue;
                        if (__atomic_load_n(&taken[v], __ATOMIC_ACQUIRE) || !claim(taken[v])) continue;
                        mate[u] = v; mate[v] = u;
                        break;
                    }
                }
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
#endif
