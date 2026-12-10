// Engine load tracker (Waver). Not a refiner itself: it keeps, for every block, the engine cost model of the
// scheduler (messages, values sent and received, regions, local matrix entries) up to date while single vertices move, so the
// busy, smooth and corner refinements, smash and the level statistics can read the load of a block after a move. The weights
// are the fitted costs (--engine-*). A region is a group of vertices of one block with the same set of foreign neighbor blocks.

#ifndef HEIPROMAP_WAVER_REGION_LOAD_H
#define HEIPROMAP_WAVER_REGION_LOAD_H

#include <algorithm>
#include <cstdint>
#ifdef _OPENMP
#include <omp.h>
#endif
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
        static constexpr uint8_t INLINE_CAP = 4;

        struct ConnItem {
            partition_t first;
            uint32_t second;
        };

        // Struct-of-arrays layout removes ConnItem padding and fits within a single 64-byte cache line
        // while keeping partition_t 64-bit (56 bytes vs 136 bytes previously).
        struct InlineConn {
            partition_t blocks[INLINE_CAP];
            uint32_t counts[INLINE_CAP];
            uint8_t count;
        };

        class ConnView {
            const InlineConn &m_inline;
            const std::vector<ConnItem> *m_ov_vec;

        public:
            struct Iterator {
                const InlineConn *inl;
                const ConnItem *ov;
                size_t idx;

                ConnItem operator*() const {
                    return inl ? ConnItem{inl->blocks[idx], inl->counts[idx]} : ov[idx];
                }

                Iterator &operator++() {
                    ++idx;
                    return *this;
                }

                bool operator!=(const Iterator &other) const { return idx != other.idx; }
            };

            ConnView(const InlineConn &inl,
                     const std::vector<std::vector<ConnItem> > &overflow)
                : m_inline(inl),
                  m_ov_vec(__builtin_expect(m_inline.count != 255, 1)
                               ? nullptr
                               : &overflow[static_cast<size_t>(m_inline.blocks[0])]) {}

            size_t size() const {
                if (__builtin_expect(m_inline.count != 255, 1)) {
                    return m_inline.count;
                }
                return m_ov_vec ? m_ov_vec->size() : 0;
            }

            Iterator begin() const {
                if (__builtin_expect(m_inline.count != 255, 1)) {
                    return Iterator{&m_inline, nullptr, 0};
                }
                return Iterator{nullptr, m_ov_vec ? m_ov_vec->data() : nullptr, 0};
            }

            Iterator end() const {
                if (__builtin_expect(m_inline.count != 255, 1)) {
                    return Iterator{&m_inline, nullptr, m_inline.count};
                }
                return Iterator{nullptr, m_ov_vec ? m_ov_vec->data() : nullptr, m_ov_vec ? m_ov_vec->size() : 0};
            }

            ConnItem operator[](size_t i) const {
                if (__builtin_expect(m_inline.count != 255, 1)) {
                    return ConnItem{m_inline.blocks[i], m_inline.counts[i]};
                }
                return (*m_ov_vec)[i];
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
            int n_threads = 1;
#ifdef _OPENMP
            n_threads = std::max(1, omp_get_max_threads());
#endif
            part.set_pool(pool);
            const size_t alloc_n = capacity > g->n ? capacity : g->n;
            part.initialize(alloc_n);
            #pragma omp parallel for schedule(static) num_threads(n_threads)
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
            conn_overflow.clear();
            conn_overflow_free.clear();
            std::vector<std::vector<std::pair<vertex_t, std::vector<ConnItem>>>> thread_ov(n_threads);
            #pragma omp parallel num_threads(n_threads)
            {
                int tid = 0;
#ifdef _OPENMP
                tid = omp_get_thread_num();
#endif
                auto &local_ov = thread_ov[tid];
                partition_t run_b = NO_ID;
                int64_t run_loc = 0;
                int64_t run_sv = 0;
                auto flush_run = [&]() {
                    if (run_b != NO_ID) {
                        if (run_loc > 0) {
                            #pragma omp atomic
                            internal[run_b] += run_loc;
                        }
                        if (run_sv > 0) {
                            #pragma omp atomic
                            sv[run_b] += run_sv;
                        }
                        run_loc = 0;
                        run_sv = 0;
                    }
                };
                #pragma omp for schedule(static)
                for (vertex_t u = 0; u < g->n; ++u) {
                    const partition_t b = part[u];
                    InlineConn &inl = conn[u];
                    inl.blocks[0] = b;
                    inl.counts[0] = 0;
                    inl.count = 1;
                    uint32_t self_cnt = 0;
                    std::vector<ConnItem> *ov_vec = nullptr;
                    const size_t begin = g->neighborhoods[u];
                    const size_t end = g->neighborhoods[u + 1];
                    for (size_t j = begin; j < end; ++j) {
                        const partition_t block = part[g->edges_v[j]];
                        if (__builtin_expect(block == b, 1)) {
                            ++self_cnt;
                            continue;
                        }
                        if (__builtin_expect(ov_vec == nullptr, 1)) {
                            bool found = false;
                            for (uint8_t i = 1; i < inl.count; ++i) {
                                if (inl.blocks[i] == block) {
                                    inl.counts[i] += 1;
                                    found = true;
                                    break;
                                }
                            }
                            if (!found) {
                                if (inl.count < INLINE_CAP) {
                                    inl.blocks[inl.count] = block;
                                    inl.counts[inl.count] = 1;
                                    ++inl.count;
                                } else {
                                    local_ov.emplace_back(u, std::vector<ConnItem>());
                                    ov_vec = &local_ov.back().second;
                                    ov_vec->reserve(INLINE_CAP * 2);
                                    for (uint8_t i = 0; i < INLINE_CAP; ++i) {
                                        ov_vec->push_back({inl.blocks[i], inl.counts[i]});
                                    }
                                    ov_vec->push_back({block, 1});
                                    inl.count = 255;
                                }
                            }
                        } else {
                            bool found_of = false;
                            for (size_t i = 1; i < ov_vec->size(); ++i) {
                                if ((*ov_vec)[i].first == block) {
                                    (*ov_vec)[i].second += 1;
                                    found_of = true;
                                    break;
                                }
                            }
                            if (!found_of) {
                                ov_vec->push_back({block, 1});
                            }
                        }
                    }
                    if (__builtin_expect(ov_vec == nullptr, 1)) {
                        if (self_cnt > 0) {
                            inl.counts[0] = self_cnt;
                        } else {
                            // No self-edges: remove pre-seeded slot 0
                            --inl.count;
                            if (inl.count > 0) {
                                inl.blocks[0] = inl.blocks[inl.count];
                                inl.counts[0] = inl.counts[inl.count];
                            }
                        }
                        if (!track_regions) {
                            const int64_t foreign = static_cast<int64_t>(inl.count) - (self_cnt > 0 ? 1 : 0);
                            if (foreign > 0) {
                                const uint8_t start_i = (self_cnt > 0) ? 1 : 0;
                                for (uint8_t i = start_i; i < inl.count; ++i) {
                                    #pragma omp atomic
                                    rv[inl.blocks[i]] += 1;
                                }
                            }
                            if (b != run_b) {
                                flush_run();
                                run_b = b;
                            }
                            run_loc += static_cast<int64_t>(self_cnt);
                            run_sv += foreign;
                        }
                    } else {
                        if (self_cnt > 0) {
                            (*ov_vec)[0].second = self_cnt;
                        } else {
                            (*ov_vec)[0] = ov_vec->back();
                            ov_vec->pop_back();
                        }
                        if (!track_regions) {
                            const int64_t foreign = static_cast<int64_t>(ov_vec->size()) - (self_cnt > 0 ? 1 : 0);
                            const size_t start_i = (self_cnt > 0) ? 1 : 0;
                            for (size_t i = start_i; i < ov_vec->size(); ++i) {
                                #pragma omp atomic
                                rv[(*ov_vec)[i].first] += 1;
                            }
                            if (b != run_b) {
                                flush_run();
                                run_b = b;
                            }
                            run_loc += static_cast<int64_t>(self_cnt);
                            run_sv += foreign;
                        }
                    }
                }
                if (!track_regions) { flush_run(); }
            }
            size_t total_ov = 0;
            for (const auto &lv : thread_ov) { total_ov += lv.size(); }
            if (total_ov > 0) {
                conn_overflow.reserve(total_ov);
                for (auto &lv : thread_ov) {
                    for (auto &kv : lv) {
                        const size_t idx = conn_overflow.size();
                        conn[kv.first].blocks[0] = static_cast<partition_t>(idx);
                        conn_overflow.push_back(std::move(kv.second));
                    }
                }
            }
            if (track_regions) {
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
            return ConnView(conn[v], conn_overflow);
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
            const auto &inl = conn[v];
            if (__builtin_expect(inl.count != 255, 1)) {
                for (uint8_t i = 0; i < inl.count; ++i) {
                    if (inl.blocks[i] == block) return inl.counts[i];
                }
                return 0;
            }
            for (const auto &p : conn_overflow[static_cast<size_t>(inl.blocks[0])]) {
                if (p.first == block) return p.second;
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
        std::vector<std::vector<ConnItem> > conn_overflow; // O(1) indexed overflow for vertices with > INLINE_CAP blocks
        std::vector<size_t> conn_overflow_free; // recycled overflow indices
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
                    if (inl.blocks[i] == block) {
                        inl.counts[i] = static_cast<uint32_t>(static_cast<int64_t>(inl.counts[i]) + delta);
                        if (inl.counts[i] == 0) {
                            inl.blocks[i] = inl.blocks[inl.count - 1];
                            inl.counts[i] = inl.counts[inl.count - 1];
                            --inl.count;
                        }
                        return;
                    }
                }
                if (__builtin_expect(inl.count < INLINE_CAP, 1)) {
                    inl.blocks[inl.count] = block;
                    inl.counts[inl.count] = static_cast<uint32_t>(delta);
                    ++inl.count;
                    return;
                }
                // Spill to overflow: was INLINE_CAP items, now adding next
                size_t ov_idx;
                if (!conn_overflow_free.empty()) {
                    ov_idx = conn_overflow_free.back();
                    conn_overflow_free.pop_back();
                } else {
                    ov_idx = conn_overflow.size();
                    conn_overflow.emplace_back();
                }
                auto &vec = conn_overflow[ov_idx];
                vec.clear();
                if (vec.capacity() < INLINE_CAP * 2) { vec.reserve(INLINE_CAP * 2); }
                for (uint8_t i = 0; i < INLINE_CAP; ++i) { vec.push_back({inl.blocks[i], inl.counts[i]}); }
                vec.push_back({block, static_cast<uint32_t>(delta)});
                inl.blocks[0] = static_cast<partition_t>(ov_idx);
                inl.count = 255;
                return;
            }

            // Already in overflow
            const size_t ov_idx = static_cast<size_t>(inl.blocks[0]);
            auto &vec = conn_overflow[ov_idx];
            for (size_t i = 0; i < vec.size(); ++i) {
                if (vec[i].first == block) {
                    vec[i].second = static_cast<uint32_t>(static_cast<int64_t>(vec[i].second) + delta);
                    if (vec[i].second == 0) {
                        vec[i] = vec.back();
                        vec.pop_back();
                        if (vec.size() <= INLINE_CAP) {
                            for (size_t j = 0; j < vec.size(); ++j) {
                                inl.blocks[j] = vec[j].first;
                                inl.counts[j] = vec[j].second;
                            }
                            inl.count = static_cast<uint8_t>(vec.size());
                            vec.clear();
                            conn_overflow_free.push_back(ov_idx);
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
