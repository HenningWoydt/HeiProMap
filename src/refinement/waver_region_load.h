// Engine load tracker (Waver). Not a refiner itself: it keeps, for every block, the engine cost model of the
// scheduler (messages, values sent and received, regions, local matrix entries) up to date while single vertices move, so the
// busy, smooth and corner refinements, smash and the level statistics can read the load of a block after a move. The weights
// are the fitted costs (--engine-*). A region is a group of vertices of one block with the same set of foreign neighbor blocks.

#ifndef HEIPROMAP_WAVER_REGION_LOAD_H
#define HEIPROMAP_WAVER_REGION_LOAD_H

#include <algorithm>
#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>

#include "../definitions.h"
#include "../datastructures/csr_graph.h"
#include "../datastructures/partition_manager.h"
#include "../utility/aligned_array.h"
#include "../utility/memory_pool.h"

namespace HeiProMap {
    // Per-block counts that decide the engine load of a PE, kept up to date while vertices move.
    //
    // A separator vertex of a block x (a vertex with an edge to another block) has an involved set: the foreign blocks
    // its neighbors are in. A send region of x is a maximal group of separator vertices of x with the same involved set,
    // and it is shipped to every block of that set as one message region. So the load of a block depends on
    //   - its neighbor blocks (one coalesced message to and from each),
    //   - its send regions (SR),
    //   - the regions of other blocks that it receives (RR: regions whose involved set contains it),
    //   - the values it sends (SV: its separator vertices) and receives (RV: separator vertices of other blocks with an
    //     edge to it).
    // The cost per unit of each is set by the Weights (the defaults are read off the cost model of the scheduler).
    //
    // For every vertex the number of its edges into each block is kept, from which the involved set follows. Moving a
    // vertex changes its own set and the sets of its neighbors, so only these are re-registered.
    class WaverRegionLoad {
        using graph_t = CSRGraph;
        using p_manager_t = PartitionManager;

    public:
        struct ConnItem {
            partition_t first;
            uint32_t second;
        };

        struct InlineConn {
            uint8_t count;
            ConnItem items[8];
        };

        class ConnView {
            const InlineConn &m_inline;
            const std::unordered_map<vertex_t, std::vector<ConnItem> > &m_overflow;
            vertex_t m_v;

        public:
            ConnView(const InlineConn &inl,
                     const std::unordered_map<vertex_t, std::vector<ConnItem> > &overflow,
                     const vertex_t v)
                : m_inline(inl), m_overflow(overflow), m_v(v) {}

            size_t size() const {
                if (__builtin_expect(m_inline.count != 255, 1)) {
                    return m_inline.count;
                }
                auto it = m_overflow.find(m_v);
                return it != m_overflow.end() ? it->second.size() : 0;
            }

            const ConnItem *begin() const {
                if (__builtin_expect(m_inline.count != 255, 1)) {
                    return m_inline.items;
                }
                auto it = m_overflow.find(m_v);
                return it != m_overflow.end() ? it->second.data() : nullptr;
            }

            const ConnItem *end() const {
                if (__builtin_expect(m_inline.count != 255, 1)) {
                    return m_inline.items + m_inline.count;
                }
                auto it = m_overflow.find(m_v);
                return it != m_overflow.end() ? it->second.data() + it->second.size() : nullptr;
            }

            const ConnItem &operator[](size_t i) const {
                if (__builtin_expect(m_inline.count != 255, 1)) {
                    return m_inline.items[i];
                }
                return m_overflow.at(m_v)[i];
            }
        };

        // The engine cost model of the scheduler's timed model, fitted to costs.json: a message costs the sender
        // send_message and the receiver receive_message, every value in it send_value / receive_value on the engine
        // that sends / receives it (a value sent to two PEs is in two messages), and every local nonzero local_nnz.
        // The terms that do not depend on the mapping (startup, rows) are left out. The region terms are 0: they
        // are not part of the fitted model (they can be set to count the regions of the messages).
        struct Weights {
            f64 message = 655.0;        // per neighbor block: send (383) and receive (272) of one coalesced message
            f64 send_region = 0.0;      // per send region
            f64 receive_region = 0.0;   // per region received
            f64 send_value = 5.1;       // per value sent (once per receiving PE)
            f64 receive_value = 15.3;   // per value received
            f64 local_nnz = 4.5;        // per matrix entry whose row and column are on the PE
        };

        void initialize(const graph_t &t_g, const p_manager_t &t_pm, const partition_t t_k, const Weights &t_w,
                        MemoryPool *pool = nullptr, const size_t capacity = 0) {
            g = &t_g;
            k = t_k;
            w = t_w;
            track_regions = w.send_region != 0.0 || w.receive_region != 0.0;
            part.set_pool(pool);
            const size_t alloc_n = capacity > g->n ? capacity : g->n;
            part.initialize(alloc_n);
            #pragma omp parallel for schedule(static)
            for (vertex_t u = 0; u < g->n; ++u) { part[u] = t_pm[u]; }
            internal.assign(k, 0);
            sr.assign(k, 0);
            rr.assign(k, 0);
            sv.assign(k, 0);
            rv.assign(k, 0);
            if (track_regions) {
                regions.assign(k, {});
                zobrist.resize(k);
                u64 s = 0x9E3779B97F4A7C15ULL;
                for (partition_t b = 0; b < k; ++b) {
                    s += 0x9E3779B97F4A7C15ULL;
                    u64 z = s;
                    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
                    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
                    zobrist[b] = z ^ (z >> 31);
                }
            }
            stamp.assign(k, 0);
            epoch = 1;
            dirty.clear();
            conn.set_pool(pool);
            conn.initialize(alloc_n);
            std::memset(conn.begin(), 0, g->n * sizeof(InlineConn));
            conn_overflow.clear();
            #pragma omp parallel for schedule(dynamic, 1024)
            for (vertex_t u = 0; u < g->n; ++u) {
                InlineConn &inl = conn[u];
                for (size_t j = g->neighborhoods[u]; j < g->neighborhoods[u + 1]; ++j) {
                    const partition_t block = part[g->edges_v[j]];
                    bool found = false;
                    for (uint8_t i = 0; i < inl.count; ++i) {
                        if (inl.items[i].first == block) {
                            inl.items[i].second += 1;
                            found = true;
                            break;
                        }
                    }
                    if (!found) {
                        if (inl.count < 8) {
                            inl.items[inl.count++] = {block, 1};
                        } else {
                            #pragma omp critical(conn_overflow_init)
                            {
                                auto &vec = conn_overflow[u];
                                if (vec.empty()) {
                                    vec.reserve(16);
                                    for (size_t i = 0; i < 8; ++i) { vec.push_back(inl.items[i]); }
                                }
                                bool found_of = false;
                                for (auto &item : vec) {
                                    if (item.first == block) {
                                        item.second += 1;
                                        found_of = true;
                                        break;
                                    }
                                }
                                if (!found_of) {
                                    vec.push_back({block, 1});
                                }
                                inl.count = 255;
                            }
                        }
                    }
                }
            }
            if (!track_regions) {
                #pragma omp parallel for schedule(static) if(g->n >= 16384)
                for (vertex_t u = 0; u < g->n; ++u) {
                    const partition_t b = part[u];
                    int64_t foreign = 0;
                    int64_t loc = 0;
                    for (const auto &[block, count]: connections(u)) {
                        if (block == b) {
                            loc += static_cast<int64_t>(count);
                        } else {
                            ++foreign;
                            #pragma omp atomic
                            rv[block] += 1;
                        }
                    }
                    if (loc > 0) {
                        #pragma omp atomic
                        internal[b] += loc;
                    }
                    if (foreign > 0) {
                        #pragma omp atomic
                        sv[b] += foreign;
                    }
                }
            } else {
                for (vertex_t u = 0; u < g->n; ++u) {
                    for (size_t j = g->neighborhoods[u]; j < g->neighborhoods[u + 1]; ++j) {
                        if (part[g->edges_v[j]] == part[u]) { ++internal[part[u]]; }
                    }
                }
                for (vertex_t u = 0; u < g->n; ++u) { reg(u, +1); }
            }
            dirty.clear();
            ++epoch;
        }

        ConnView connections(const vertex_t v) const {
            return ConnView(conn[v], conn_overflow, v);
        }

        // The load of block x, given the number of its neighbor blocks.
        f64 load(const partition_t x, const size_t degree) const {
            return w.local_nnz * static_cast<f64>(internal[x]) + w.message * static_cast<f64>(degree) + w.send_region * static_cast<f64>(sr[x]) +
                   w.receive_region * static_cast<f64>(rr[x]) + w.send_value * static_cast<f64>(sv[x]) +
                   w.receive_value * static_cast<f64>(rv[x]);
        }

        // Moves vertex u from block `from` to block `to`.
        void move(const vertex_t u, const partition_t from, const partition_t to) {
            const size_t begin = g->neighborhoods[u], end = g->neighborhoods[u + 1];
            // the entries between u and the vertices of `from` stop being local, those with the vertices of `to` start
            // to be (an edge is two entries)
            for (const auto &[block, count]: connections(u)) {
                if (block == from) { internal[from] -= 2 * static_cast<int64_t>(count); }
                if (block == to) { internal[to] += 2 * static_cast<int64_t>(count); }
            }
            touch(from);
            touch(to);
            reg(u, -1);
            for (size_t j = begin; j < end; ++j) { reg(g->edges_v[j], -1); }
            for (size_t j = begin; j < end; ++j) {
                const vertex_t v = g->edges_v[j];
                add_edge(v, from, -1);
                add_edge(v, to, +1);
            }
            part[u] = to;
            reg(u, +1);
            for (size_t j = begin; j < end; ++j) { reg(g->edges_v[j], +1); }
        }

        int64_t send_regions(const partition_t x) const { return sr[x]; }
        int64_t receive_regions(const partition_t x) const { return rr[x]; }
        int64_t send_values(const partition_t x) const { return sv[x]; }
        int64_t receive_values(const partition_t x) const { return rv[x]; }

        // The blocks whose counters changed since the last clear_dirty().
        const std::vector<partition_t> &dirty_blocks() const { return dirty; }

        void clear_dirty() {
            dirty.clear();
            ++epoch;
        }

        bool has_region_tracking() const { return track_regions; }
        const Weights &weights() const { return w; }

        uint32_t edges_to(const vertex_t v, const partition_t block) const {
            if (__builtin_expect(conn[v].count != 255, 1)) {
                const auto &inl = conn[v];
                for (uint8_t i = 0; i < inl.count; ++i) {
                    if (inl.items[i].first == block) return inl.items[i].second;
                }
                return 0;
            }
            auto it = conn_overflow.find(v);
            if (it != conn_overflow.end()) {
                for (const auto &p : it->second) {
                    if (p.first == block) return p.second;
                }
            }
            return 0;
        }

        // Analytical delta load computation for moving vertex u from `from` to `to`.
        // Returns the exact change in sum_x load(x, 0) without any mutations to the data structure.
        f64 speculative_delta_load(const vertex_t u, const partition_t from, const partition_t to,
                                  const int64_t to_from, const int64_t to_to) const {
            if (track_regions) {
                // Fallback if region tracking is enabled
                return 0.0;
            }
            // 1. Internal NNZ delta
            const f64 delta_internal = w.local_nnz * static_cast<f64>(2 * (to_to - to_from));

            // 2. Change in u's foreign block count
            int64_t delta_foreign = (to_from > 0 ? 1 : 0) - (to_to > 0 ? 1 : 0);

            // 3. Change in neighbors' foreign block count
            const size_t begin = g->neighborhoods[u], end = g->neighborhoods[u + 1];
            for (size_t j = begin; j < end; ++j) {
                const vertex_t v = g->edges_v[j];
                const partition_t c = part[v];
                if (c == from) {
                    if (edges_to(v, to) == 0) ++delta_foreign;
                } else if (c == to) {
                    if (edges_to(v, from) == 1) --delta_foreign;
                } else {
                    if (edges_to(v, to) == 0) ++delta_foreign;
                    if (edges_to(v, from) == 1) --delta_foreign;
                }
            }

            const f64 delta_values = (w.send_value + w.receive_value) * static_cast<f64>(delta_foreign);
            return delta_internal + delta_values;
        }

    private:
        const graph_t *g = nullptr;
        partition_t k = 0;
        Weights w;
        AlignedArray<partition_t> part;
        AlignedArray<InlineConn> conn; // vertex -> inline list of (block, number of edges)
        std::unordered_map<vertex_t, std::vector<ConnItem> > conn_overflow; // overflow for vertices with > 8 foreign blocks
        struct Region {
            uint32_t count = 0;
        };
        std::vector<std::unordered_map<u64, Region> > regions; // block -> involved set (hash) -> separator vertices
        std::vector<int64_t> internal, sr, rr, sv, rv; // internal: local matrix entries of the block
        std::vector<u64> zobrist;
        std::vector<u32> stamp;
        u32 epoch = 1;
        bool track_regions = false; // the regions are only counted when the model weighs them (the fitted one does not)
        std::vector<partition_t> dirty;

        void touch(const partition_t x) {
            if (stamp[x] != epoch) {
                stamp[x] = epoch;
                dirty.push_back(x);
            }
        }

        void add_edge(const vertex_t v, const partition_t block, const int delta) {
            InlineConn &inl = conn[v];
            if (__builtin_expect(inl.count != 255, 1)) {
                for (uint8_t i = 0; i < inl.count; ++i) {
                    if (inl.items[i].first == block) {
                        inl.items[i].second = static_cast<uint32_t>(static_cast<int64_t>(inl.items[i].second) + delta);
                        if (inl.items[i].second == 0) {
                            inl.items[i] = inl.items[inl.count - 1];
                            --inl.count;
                        }
                        return;
                    }
                }
                if (__builtin_expect(inl.count < 8, 1)) {
                    inl.items[inl.count++] = {block, static_cast<uint32_t>(delta)};
                    return;
                }
                // Spill to overflow: was 8 items, now adding 9th
                auto &vec = conn_overflow[v];
                vec.reserve(16);
                for (size_t i = 0; i < 8; ++i) { vec.push_back(inl.items[i]); }
                vec.push_back({block, static_cast<uint32_t>(delta)});
                inl.count = 255;
                return;
            }

            // Already in overflow
            auto &vec = conn_overflow[v];
            for (size_t i = 0; i < vec.size(); ++i) {
                if (vec[i].first == block) {
                    vec[i].second = static_cast<uint32_t>(static_cast<int64_t>(vec[i].second) + delta);
                    if (vec[i].second == 0) {
                        vec[i] = vec.back();
                        vec.pop_back();
                        if (vec.size() <= 8) {
                            for (size_t j = 0; j < vec.size(); ++j) { inl.items[j] = vec[j]; }
                            inl.count = static_cast<uint8_t>(vec.size());
                            conn_overflow.erase(v);
                        }
                    }
                    return;
                }
            }
            vec.push_back({block, static_cast<uint32_t>(delta)});
        }

        // Registers (+1) or unregisters (-1) vertex v in the counters of its block and the blocks of its involved set.
        void reg(const vertex_t v, const int sign) {
            const partition_t b = part[v];
            size_t foreign = 0;
            if (!track_regions) {
                for (const auto &[block, count]: connections(v)) {
                    if (block != b) { ++foreign; }
                }
                if (foreign == 0) { return; }
                touch(b);
                sv[b] += sign * static_cast<int64_t>(foreign);
                for (const auto &[block, count]: connections(v)) {
                    if (block == b) { continue; }
                    touch(block);
                    rv[block] += sign;
                }
                return;
            }

            u64 key = 0;
            for (const auto &[block, count]: connections(v)) {
                if (block != b) {
                    key ^= zobrist[block];
                    ++foreign;
                }
            }
            if (foreign == 0) { return; }
            auto &map = regions[b];
            Region &r = map[key];
            const bool region_changes = sign > 0 ? r.count == 0 : r.count == 1;
            if (sign > 0) {
                ++r.count;
            } else {
                --r.count;
            }
            if (r.count == 0) { map.erase(key); }
            touch(b);
            sv[b] += sign * static_cast<int64_t>(foreign); // the value is in one message per receiving PE
            if (region_changes) { sr[b] += sign; }
            for (const auto &[block, count]: connections(v)) {
                if (block == b) { continue; }
                touch(block);
                rv[block] += sign;
                if (region_changes) { rr[block] += sign; }
            }
        }
    };
} // namespace HeiProMap

#endif //HEIPROMAP_WAVER_REGION_LOAD_H
