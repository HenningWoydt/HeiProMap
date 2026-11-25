#ifndef HEIPROMAP_NEG_CYCLE_REFINEMENT_H
#define HEIPROMAP_NEG_CYCLE_REFINEMENT_H

#include <algorithm>
#include <functional>
#include <queue>
#include <unordered_map>
#include <vector>

#include "../definitions.h"
#include "../datastructures/csr_graph.h"
#include "../datastructures/partition_manager.h"

namespace HeiProMap {
    /**
     * Negative cycle refinement of a k-partition with respect to the QAP objective (sum over edges of weight * distance
     * of the blocks of its endpoints), following the cycle refinement of KaFFPa (KaBaPE).
     *
     * For every pair of adjacent blocks (a, b) a localized FM-style search moves up to `steps` vertices from a to b
     * (best gain first, the search starts at the cheapest boundary vertex, neighbours of moved vertices follow) and records
     * the exact cost change after every number d of moved vertices; the moves are then undone. The arc a -> b (d) of the
     * block graph is "move the first d vertices of the search". A directed cycle of arcs is an improving multi-block
     * move if its total cost is negative, it is balanced, and the exact change (the moved vertices may be adjacent) is
     * negative. Negative cycles are found by Bellman-Ford (cycles of the predecessor graph). A cycle that violates the
     * balance gets the arc that overloads a block removed; the cycles applied in a round are block disjoint.
     */
    class NegativeCycleRefinement {
    public:
        /// returns the number of applied cycles; lmax 0 = use the block bounds of the partition manager; mover applies a move
        /// to the partition manager (and e.g. the boundary), default: move_serial
        static u64 run(const CSRGraph &g, PartitionManager &pm, const std::vector<partition_t> &hierarchy,
                       const std::vector<weight_t> &distance, const weight_t lmax, const u64 rounds,
                       const u64 max_len, const u64 steps,
                       const std::function<void(vertex_t, weight_t, partition_t, partition_t)> &mover = nullptr) {
            const size_t L = hierarchy.size();
            std::vector<partition_t> stride(L + 1);
            stride[0] = 1;
            for (size_t j = 0; j < L; ++j) { stride[j + 1] = stride[j] * hierarchy[j]; }
            const partition_t k = stride[L];
            std::vector<std::vector<partition_t> > grp(L, std::vector<partition_t>(k));
            for (size_t l = 0; l < L; ++l) { for (partition_t x = 0; x < k; ++x) { grp[l][x] = x / stride[l + 1]; } }
            auto dist = [&](const partition_t x, const partition_t y) -> s64 {
                if (x == y) { return 0; }
                for (size_t l = 0; l < L; ++l) { if (grp[l][x] == grp[l][y]) { return (s64) distance[l]; } }
                return (s64) distance[L - 1];
            };
            std::vector<partition_t> part(g.n);
            for (vertex_t u = 0; u < g.n; ++u) { part[u] = pm[u]; }
            std::vector<weight_t> bw(k, 0);
            for (vertex_t u = 0; u < g.n; ++u) { bw[part[u]] += g.v_weight(u); }

            // cost change if u moved to block b given the current partition
            auto move_cost = [&](const vertex_t u, const partition_t b) -> s64 {
                const partition_t a = part[u];
                s64 c = 0;
                for (size_t e = g.neighborhoods[u]; e < g.neighborhoods[u + 1]; ++e) {
                    const partition_t pv = part[g.edges_v[e]];
                    c += (s64) g.edge_w(e) * (dist(b, pv) - dist(a, pv));
                }
                return c;
            };

            struct Cand { s64 cost; vertex_t u; };
            // arc a -> b: the first `d` vertices of search `sid`
            struct Arc { partition_t from, to; s64 cost; u32 sid; u32 d; weight_t w; };
            struct Search { std::vector<vertex_t> verts; };
            u64 applied = 0;
            std::vector<partition_t> nbr_blocks;
            for (u64 round = 0; round < rounds; ++round) {
                // start vertex of every ordered block pair: the cheapest single move
                std::unordered_map<u64, Cand> best;
                for (vertex_t u = 0; u < g.n; ++u) {
                    const partition_t a = part[u];
                    nbr_blocks.clear();
                    for (size_t e = g.neighborhoods[u]; e < g.neighborhoods[u + 1]; ++e) {
                        const partition_t b = part[g.edges_v[e]];
                        if (b != a && std::find(nbr_blocks.begin(), nbr_blocks.end(), b) == nbr_blocks.end()) { nbr_blocks.push_back(b); }
                    }
                    for (const partition_t b: nbr_blocks) {
                        const s64 c = move_cost(u, b);
                        auto it = best.find((u64) a * k + b);
                        if (it == best.end()) { best.emplace((u64) a * k + b, Cand{c, u}); }
                        else if (c < it->second.cost) { it->second = Cand{c, u}; }
                    }
                }
                std::vector<std::pair<u64, Cand> > starts(best.begin(), best.end());
                std::sort(starts.begin(), starts.end(), [](const auto &x, const auto &y) { return x.first < y.first; });

                // localized searches
                std::vector<Search> searches;
                std::vector<Arc> arcs;
                std::vector<char> in_search(g.n, 0);
                std::vector<vertex_t> touched;
                for (const auto &st: starts) {
                    const partition_t a = (partition_t) (st.first / k), b = (partition_t) (st.first % k);
                    using Item = std::pair<s64, vertex_t>; // (cost, vertex), min first
                    std::priority_queue<Item, std::vector<Item>, std::greater<Item> > pq;
                    pq.push({st.second.cost, st.second.u});
                    std::vector<vertex_t> moved;
                    s64 cum = 0;
                    weight_t cw = 0;
                    std::vector<std::pair<s64, weight_t> > hist; // after d moves
                    touched.clear();
                    while (!pq.empty() && moved.size() < steps) {
                        const Item it = pq.top();
                        pq.pop();
                        const vertex_t u = it.second;
                        if (part[u] != a) { continue; }
                        const s64 c = move_cost(u, b);
                        if (c != it.first) { pq.push({c, u}); continue; } // stale
                        cum += c;
                        cw += g.v_weight(u);
                        part[u] = b;
                        moved.push_back(u);
                        hist.emplace_back(cum, cw);
                        for (size_t e = g.neighborhoods[u]; e < g.neighborhoods[u + 1]; ++e) {
                            const vertex_t v = g.edges_v[e];
                            if (part[v] == a) { pq.push({move_cost(v, b), v}); }
                        }
                    }
                    for (size_t i = moved.size(); i-- > 0;) { part[moved[i]] = a; } // undo
                    if (moved.empty()) { continue; }
                    const u32 sid = (u32) searches.size();
                    searches.push_back({moved});
                    for (size_t d = 0; d < hist.size(); ++d) { arcs.push_back({a, b, hist[d].first, sid, (u32) (d + 1), hist[d].second}); }
                }
                if (arcs.empty()) { break; }
                std::sort(arcs.begin(), arcs.end(), [](const Arc &x, const Arc &y) {
                    return x.from != y.from ? x.from < y.from : (x.to != y.to ? x.to < y.to : x.d < y.d);
                });

                std::vector<char> dirty(k, 0);
                std::vector<char> banned(arcs.size(), 0);
                bool any_applied = false;
                for (int attempt = 0; attempt < 4; ++attempt) {
                    // Bellman-Ford from a virtual source (all distances 0), max_len passes, over the usable arcs
                    std::vector<s64> d(k, 0);
                    std::vector<int> pred_arc(k, -1);
                    std::vector<char> changed(k, 0);
                    for (u64 pass = 0; pass < max_len + 1; ++pass) {
                        std::fill(changed.begin(), changed.end(), 0);
                        bool any = false;
                        for (size_t i = 0; i < arcs.size(); ++i) {
                            const Arc &ar = arcs[i];
                            if (banned[i] || dirty[ar.from] || dirty[ar.to]) { continue; }
                            if (d[ar.from] + ar.cost < d[ar.to]) {
                                d[ar.to] = d[ar.from] + ar.cost;
                                pred_arc[ar.to] = (int) i;
                                changed[ar.to] = 1;
                                any = true;
                            }
                        }
                        if (!any) { break; }
                    }
                    // cycles of the predecessor graph (they are negative), block disjoint
                    std::vector<char> used(k, 0);
                    std::vector<std::vector<int> > cycles; // arc indices
                    for (partition_t s0 = 0; s0 < k; ++s0) {
                        if (!changed[s0]) { continue; }
                        partition_t x = s0;
                        bool ok = true;
                        for (partition_t i = 0; i < k; ++i) {
                            if (pred_arc[x] < 0) { ok = false; break; }
                            x = arcs[pred_arc[x]].from;
                        }
                        if (!ok) { continue; }
                        std::vector<int> cyc;
                        partition_t y = x;
                        bool clash = false;
                        do {
                            const int ai = pred_arc[y];
                            cyc.push_back(ai);
                            if (used[y]) { clash = true; }
                            y = arcs[ai].from;
                        } while (y != x && cyc.size() <= k);
                        if (clash || y != x) { continue; }
                        s64 total = 0;
                        for (const int ai: cyc) { total += arcs[ai].cost; }
                        if (total >= 0) { continue; }
                        for (const int ai: cyc) { used[arcs[ai].to] = 1; }
                        cycles.push_back(std::move(cyc));
                    }
                    if (cycles.empty()) { break; }

                    bool progress = false;
                    for (const auto &cyc: cycles) {
                        // balance after all moves of the cycle; an arc that overloads its target is banned
                        bool balanced = true;
                        for (const int ai: cyc) {
                            const Arc &ar = arcs[ai];
                            weight_t nw = bw[ar.to] + ar.w;
                            for (const int aj: cyc) { if (arcs[aj].from == ar.to) { nw -= arcs[aj].w; } }
                            if (nw > (lmax > 0 ? lmax : pm.get_lmax(ar.to)) && nw > bw[ar.to]) { balanced = false; banned[ai] = 1; }
                        }
                        if (!balanced) { progress = true; continue; }
                        // apply one by one, exact change
                        std::vector<std::pair<vertex_t, partition_t> > undo;
                        s64 delta = 0;
                        for (const int ai: cyc) {
                            const Arc &ar = arcs[ai];
                            for (u32 q = 0; q < ar.d; ++q) {
                                const vertex_t u = searches[ar.sid].verts[q];
                                delta += move_cost(u, ar.to);
                                undo.emplace_back(u, part[u]);
                                part[u] = ar.to;
                            }
                        }
                        for (const int ai: cyc) { dirty[arcs[ai].from] = dirty[arcs[ai].to] = 1; }
                        if (delta >= 0) {
                            for (size_t i = undo.size(); i-- > 0;) { part[undo[i].first] = undo[i].second; }
                            progress = true;
                            continue;
                        }
                        for (const auto &mv: undo) {
                            const weight_t w = g.v_weight(mv.first);
                            bw[mv.second] -= w;
                            bw[part[mv.first]] += w;
                            if (mover) { mover(mv.first, w, mv.second, part[mv.first]); }
                            else { pm.move_serial(mv.first, w, mv.second, part[mv.first]); }
                        }
                        ++applied;
                        any_applied = true;
                        progress = true;
                    }
                    if (!progress) { break; }
                }
                if (!any_applied) { break; }
            }
            return applied;
        }
    };
}

#endif // HEIPROMAP_NEG_CYCLE_REFINEMENT_H
